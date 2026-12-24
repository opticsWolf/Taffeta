//! Validation, validity checks, optimization demo, and release benchmarks for
//! M1c (trace once, re-weight without retracing — scalar and polarized).

#![allow(clippy::expect_used, clippy::unwrap_used)]

use std::sync::Arc;
use std::time::Instant;

use taffeta_coatings::{LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_color::Observer;
use taffeta_core::coating::IdealCoating;
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, Branch, BranchKind, Context, Interaction, ThinLens};
use taffeta_core::material::Constant;
use taffeta_core::polarization::{JonesVector, Stokes};
use taffeta_core::sampling::{DiscreteSpacing, LineShape, SampleAllocation, SpectralLine, SpectralSource};
use taffeta_core::{Aperture, Coating, Frame, Material, Surface, Vec3};
use taffeta_materials::presets;
use taffeta_waveguide::beam::eyebox::cell_map;
use taffeta_waveguide::{
    BeamConfig, BeamLaunch, BeamTracer, CascadeBuilder, CoatingDesign, ColourReportConfig, Edge, EdgeWalls,
    FacetArrayBuilder, FacetRow, GuidedBeam, IncouplingPrism, MergePolicy, MirrorSpec, Pentaprism, PentaprismFace,
    PolarizedReweightTable, PrismBuilder, PrismSection, RoofPrism, RoofPrismBuilder, RoofedFace, ScalarDesign,
    ScalarReweightTable, Scene, SceneSurface, SourcePolarization, WallBehaviour, out_coupling_facet, roof_pentaprism,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

const LAMBDA_NM: f64 = 532.0;

fn air() -> Arc<dyn Material> {
    Arc::new(Constant::real("air", 1.0))
}

fn n_glass(n: f64) -> Arc<dyn Material> {
    Arc::new(Constant::real("glass", n))
}

/// Builds a reflective facet-array scene with custom per-facet coatings.
struct FacetScene {
    scene: Scene,
    eye: usize,
    facet_ids: Vec<usize>,
    slab_top_id: usize,
    input_dir: Vec3,
    half_width: f64,
    extent_x: (f64, f64),
    extent_y: (f64, f64),
}

fn build_facet_scene(
    coatings: Vec<Arc<dyn Coating>>,
    half_width: f64,
    first_x: f64,
) -> core::result::Result<FacetScene, Box<dyn std::error::Error>> {
    const N_PLATE: f64 = 1.75;
    const N_PRISM: f64 = 1.70;
    const MOMENTUM: f64 = 1.40;
    const THICK: f64 = 1.5;
    const HALF_H: f64 = 8.0;
    const PITCH: f64 = 1.2;
    const EYE_RELIEF: f64 = 8.0;

    let facets = coatings.len();
    let glass = n_glass(N_PLATE);
    let prism = n_glass(N_PRISM);
    let sin_guided = MOMENTUM / N_PLATE;
    let facet = out_coupling_facet(sin_guided)?;

    let row = FacetRow::new(
        Vec3::new(first_x, 0.0, THICK / 2.0),
        Vec3::x(),
        PITCH,
        facets,
        facet.normal,
        HALF_H,
        coatings,
    )?;
    let mut array = FacetArrayBuilder::new(glass, air(), THICK)?
        .size(half_width, HALF_H)?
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
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, THICK + EYE_RELIEF))?)
                .with_aperture(Aperture::rectangular(half_width, HALF_H)),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );
    let input_dir = array.input_direction.ok_or("missing input direction")?;
    #[allow(clippy::cast_precision_loss)]
    let span = PITCH * (facets.saturating_sub(1)) as f64;
    Ok(FacetScene {
        scene: array.scene,
        eye,
        facet_ids: array.facets,
        slab_top_id: array.top,
        input_dir,
        half_width,
        extent_x: (first_x, first_x + span),
        extent_y: (-HALF_H, HALF_H),
    })
}

fn facet_launch(fix: &FacetScene) -> core::result::Result<BeamLaunch, Box<dyn std::error::Error>> {
    let x = -fix.half_width;
    let backoff = fix.input_dir * 0.5;
    let polygon = vec![
        Vec3::new(x, -1.0, 0.30) - backoff,
        Vec3::new(x, 1.0, 0.30) - backoff,
        Vec3::new(x, 1.0, 1.20) - backoff,
        Vec3::new(x, -1.0, 1.20) - backoff,
    ];
    Ok(BeamLaunch::new(polygon, fix.input_dir, LAMBDA_NM, 1.0)?)
}

fn coating_registry() -> Arc<MaterialRegistry> {
    let sio2: Arc<dyn Material> = Arc::new(Constant::real("SiO2", 1.46));
    let tio2: Arc<dyn Material> = Arc::new(Constant::real("TiO2", 2.35));
    let mgf2: Arc<dyn Material> = Arc::new(Constant::real("MgF2", 1.38));
    let plate: Arc<dyn Material> = Arc::new(Constant::real("plate", 1.75));
    Arc::new(MaterialRegistry::new().with(sio2).with(tio2).with(mgf2).with(plate))
}

fn make_sio2_coatings(registry: &Arc<MaterialRegistry>, thicknesses_nm: &[f64]) -> Vec<Arc<dyn Coating>> {
    thicknesses_nm
        .iter()
        .map(|&d| {
            Arc::new(NavetteCoating::new(
                LayerStack::new(vec![LayerSpec::new("SiO2", d)]),
                Arc::clone(registry),
            )) as Arc<dyn Coating>
        })
        .collect()
}

fn make_bilayer_coatings(registry: &Arc<MaterialRegistry>, pairs_nm: &[(f64, f64)]) -> Vec<Arc<dyn Coating>> {
    pairs_nm
        .iter()
        .map(|&(d1, d2)| {
            Arc::new(NavetteCoating::new(
                LayerStack::new(vec![LayerSpec::new("SiO2", d1), LayerSpec::new("TiO2", d2)]),
                Arc::clone(registry),
            )) as Arc<dyn Coating>
        })
        .collect()
}

/// Builds a 40-mirror cascade with custom per-mirror coatings and a side
/// detector catching the reflected beams.
struct CascadeScene {
    scene: Scene,
    eye: usize,
    mirror_ids: Vec<usize>,
    slab_bottom_id: usize,
    slab_top_id: usize,
    extent_x: (f64, f64),
    extent_y: (f64, f64),
}

fn build_cascade_scene(
    coatings: Vec<Arc<dyn Coating>>,
    slab_material: Arc<dyn Material>,
) -> core::result::Result<CascadeScene, Box<dyn std::error::Error>> {
    let mirrors = coatings.len();
    #[allow(clippy::cast_precision_loss)]
    let thickness = 4.0 * mirrors as f64 + 10.0;
    let mut builder = CascadeBuilder::new(slab_material, air(), thickness)?
        .size(20.0, 5.0)?
        .coat_faces(Arc::new(IdealCoating::splitter(0.0)))
        .walls(EdgeWalls::open());
    for (k, c) in coatings.into_iter().enumerate() {
        #[allow(clippy::cast_precision_loss)]
        let z = 2.0 + 4.0 * k as f64;
        builder = builder.mirror(MirrorSpec::new(Vec3::new(0.0, 0.0, z), 2.0, 4.0, (0.0, 45.0, 0.0), c)?);
    }
    let mut cascade = builder.build()?;
    let eye = cascade.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::from_tilts_deg(
                    Vec3::new(-30.0, 0.0, thickness / 2.0),
                    0.0,
                    90.0,
                    0.0,
                )?)
                .with_aperture(Aperture::rectangular(thickness / 2.0 + 10.0, 5.0)),
            air(),
            air(),
        )
        .detector()
        .named("side_eye"),
    );
    Ok(CascadeScene {
        scene: cascade.scene,
        eye,
        mirror_ids: cascade.mirrors,
        slab_bottom_id: cascade.bottom,
        slab_top_id: cascade.top,
        extent_x: (-thickness / 2.0, thickness / 2.0),
        extent_y: (-4.0, 4.0),
    })
}

fn cascade_launch() -> core::result::Result<BeamLaunch, Box<dyn std::error::Error>> {
    Ok(BeamLaunch::new(
        vec![
            Vec3::new(-0.8, -0.8, -1.0),
            Vec3::new(0.8, -0.8, -1.0),
            Vec3::new(0.8, 0.8, -1.0),
            Vec3::new(-0.8, 0.8, -1.0),
        ],
        Vec3::z(),
        LAMBDA_NM,
        1.0,
    )?)
}

/// Computes exact per-cell Stokes map from a polarized `BeamResult`.
fn beam_stokes_cell_map(
    beams: &[taffeta_waveguide::DetectorBeam],
    extent_x: (f64, f64),
    extent_y: (f64, f64),
    nx: usize,
    ny: usize,
) -> Vec<Stokes> {
    let mut out = vec![Stokes::default(); nx * ny];
    for b in beams {
        let Some(st) = b.stokes else {
            continue;
        };
        if b.power <= 0.0 {
            continue;
        }
        // Use `cell_map` on a unit-power copy of `b` to get exact overlap fractions per cell.
        let mut unit = b.clone();
        unit.power = 1.0;
        let fracs = cell_map(std::slice::from_ref(&unit), extent_x, extent_y, nx, ny);
        for (acc, &f) in out.iter_mut().zip(&fracs) {
            if f > 0.0 {
                acc.s0 += st.s0 * f;
                acc.s1 += st.s1 * f;
                acc.s2 += st.s2 * f;
                acc.s3 += st.s3 * f;
            }
        }
    }
    out
}

/// Reference full polarized M1 retrace returning per-cell Stokes for any
/// `SourcePolarization`.
#[allow(clippy::too_many_arguments)]
fn full_retrace_stokes(
    scene: &Scene,
    eye: usize,
    launch: &BeamLaunch,
    source: SourcePolarization,
    cutoff: f64,
    max_depth: u32,
    extent_x: (f64, f64),
    extent_y: (f64, f64),
    nx: usize,
    ny: usize,
) -> core::result::Result<Vec<Stokes>, Box<dyn std::error::Error>> {
    let cfg = BeamConfig::default()
        .with_eyebox(eye)
        .with_merge(MergePolicy::None)
        .with_piece_cutoff(false)
        .with_energy_cutoff(cutoff)
        .with_max_depth(max_depth)
        .with_polarized(true);
    let tracer = BeamTracer::new(scene, &cfg)?;

    let trace_jv = |jv: JonesVector| -> core::result::Result<Vec<Stokes>, Box<dyn std::error::Error>> {
        let l = launch.clone().with_jones(jv);
        let res = tracer.trace_field(&l)?;
        Ok(beam_stokes_cell_map(&res.detector_beams, extent_x, extent_y, nx, ny))
    };

    match source {
        SourcePolarization::Jones(jv) => trace_jv(jv),
        SourcePolarization::Unpolarized => {
            let s = trace_jv(JonesVector::linear_horizontal())?;
            let p = trace_jv(JonesVector::linear_vertical())?;
            Ok(s.iter()
                .zip(&p)
                .map(|(a, b)| Stokes {
                    s0: 0.5 * (a.s0 + b.s0),
                    s1: 0.5 * (a.s1 + b.s1),
                    s2: 0.5 * (a.s2 + b.s2),
                    s3: 0.5 * (a.s3 + b.s3),
                })
                .collect())
        }
        SourcePolarization::Stokes(_) => Err("full_retrace_stokes helper expects Jones or Unpolarized".into()),
    }
}

fn assert_stokes_maps_close(got: &[Stokes], expected: &[Stokes], rel_tol: f64, label: &str) {
    assert_eq!(got.len(), expected.len(), "{label}: cell count mismatch");
    let max_s0 = expected.iter().map(|s| s.s0).fold(0.0_f64, f64::max);
    assert!(max_s0 > 0.0, "{label}: expected map is empty");
    let mut worst_rel = 0.0_f64;
    for (i, (g, e)) in got.iter().zip(expected).enumerate() {
        let scale = e.s0.abs().max(max_s0 * 1e-12).max(1e-30);
        let diffs = [
            (g.s0 - e.s0).abs(),
            (g.s1 - e.s1).abs(),
            (g.s2 - e.s2).abs(),
            (g.s3 - e.s3).abs(),
        ];
        let max_d = diffs.into_iter().fold(0.0_f64, f64::max);
        let rel = max_d / scale;
        worst_rel = worst_rel.max(rel);
        assert!(
            rel <= rel_tol,
            "{label} cell {i}: got {g:?} vs expected {e:?} (rel {rel:.3e} > {rel_tol:.1e})"
        );
    }
    assert!(worst_rel <= rel_tol);
}

// ============================================================================
// 1. Scalar re-weighting exactness (1e-12 relative)
// ============================================================================

/// Include the ghost paths that reach the plate faces at a second angle.
const FACET_SCALAR_DEPTH: u32 = 14;

#[test]
fn scalar_reweight_matches_full_retrace_to_1e_12_on_cascade_and_facets() -> TestResult {
    // --- A. 40-mirror cascade ---
    let base_r: Vec<f64> = (0..40).map(|_| 0.08).collect();
    let base_coatings: Vec<Arc<dyn Coating>> = base_r
        .iter()
        .map(|&r| Arc::new(IdealCoating::splitter(r)) as Arc<dyn Coating>)
        .collect();
    let c_base = build_cascade_scene(base_coatings, n_glass(1.5))?;
    let launch = cascade_launch()?;
    let cfg = BeamConfig::default()
        .with_eyebox(c_base.eye)
        .with_merge(MergePolicy::Signature)
        .with_energy_cutoff(1e-12);
    let tracer = BeamTracer::new(&c_base.scene, &cfg)?;
    let table = tracer.trace_scalar_reweight(&launch, c_base.extent_x, c_base.extent_y, 40, 2)?;
    assert!(table.stats().unique_monomials > 0);

    // New graded reflectances (equal-output ramp).
    let new_r: Vec<f64> = (0..40)
        .map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let denom = (40 - k) as f64;
            (1.0 / denom).min(0.6)
        })
        .collect();
    let mut design = ScalarDesign::new();
    for (k, (&mid, &r)) in c_base.mirror_ids.iter().zip(&new_r).enumerate() {
        design.set(mid, None, BranchKind::Reflected, r);
        if k + 1 < c_base.mirror_ids.len() {
            design.set(mid, None, BranchKind::Refracted, 1.0 - r);
        }
    }
    let eval = table.evaluate(&design)?;

    let new_coatings: Vec<Arc<dyn Coating>> = new_r
        .iter()
        .map(|&r| Arc::new(IdealCoating::splitter(r)) as Arc<dyn Coating>)
        .collect();
    let c_new = build_cascade_scene(new_coatings, n_glass(1.5))?;
    let retrace_cfg = BeamConfig::default()
        .with_eyebox(c_new.eye)
        .with_merge(MergePolicy::None)
        .with_energy_cutoff(1e-12);
    let retrace = BeamTracer::new(&c_new.scene, &retrace_cfg)?.trace_field(&launch)?;
    let ref_map = cell_map(&retrace.detector_beams, c_new.extent_x, c_new.extent_y, 40, 2);

    assert!(
        ((eval.delivered - retrace.delivered) / retrace.delivered).abs() < 1e-12,
        "cascade delivered: {} vs {}",
        eval.delivered,
        retrace.delivered
    );
    for (i, (&g, &e)) in eval.cell_map.iter().zip(&ref_map).enumerate() {
        let scale = e.abs().max(1e-15);
        assert!((g - e).abs() / scale < 1e-12, "cascade cell {i}: {g} vs {e}");
    }

    // --- B. 8-facet array with IdealCoating splitters ---
    let base_f_r = [0.05; 8];
    let f_base = build_facet_scene(
        base_f_r
            .iter()
            .map(|&r| Arc::new(IdealCoating::splitter(r)) as Arc<dyn Coating>)
            .collect(),
        10.0,
        -2.0,
    )?;
    let f_launch = facet_launch(&f_base)?;
    let f_cfg = BeamConfig::default()
        .with_eyebox(f_base.eye)
        .with_merge(MergePolicy::Signature)
        .with_max_depth(FACET_SCALAR_DEPTH)
        .with_energy_cutoff(0.0);
    let f_table = BeamTracer::new(&f_base.scene, &f_cfg)?.trace_scalar_reweight(
        &f_launch,
        f_base.extent_x,
        f_base.extent_y,
        16,
        2,
    )?;

    let new_f_r = [0.03, 0.04, 0.055, 0.07, 0.09, 0.11, 0.14, 0.18];
    let mut f_design = ScalarDesign::new();
    for (&fid, &r) in f_base.facet_ids.iter().zip(&new_f_r) {
        for (kind, w) in [(BranchKind::Reflected, r), (BranchKind::Refracted, 1.0 - r)] {
            if f_table
                .events()
                .iter()
                .any(|e| e.surface == fid && e.region.is_none() && e.kind == kind)
            {
                f_design.set(fid, None, kind, w);
            }
        }
    }
    let f_eval = f_table.evaluate(&f_design)?;

    let f_new = build_facet_scene(
        new_f_r
            .iter()
            .map(|&r| Arc::new(IdealCoating::splitter(r)) as Arc<dyn Coating>)
            .collect(),
        10.0,
        -2.0,
    )?;
    let f_retrace = BeamTracer::new(
        &f_new.scene,
        &BeamConfig::default()
            .with_eyebox(f_new.eye)
            .with_merge(MergePolicy::None)
            .with_max_depth(FACET_SCALAR_DEPTH)
            .with_energy_cutoff(0.0),
    )?
    .trace_field(&f_launch)?;
    let f_ref_map = cell_map(&f_retrace.detector_beams, f_new.extent_x, f_new.extent_y, 16, 2);

    assert!(
        ((f_eval.delivered - f_retrace.delivered) / f_retrace.delivered).abs() < 1e-12,
        "facet delivered: {} vs {}",
        f_eval.delivered,
        f_retrace.delivered
    );
    for (i, (&g, &e)) in f_eval.cell_map.iter().zip(&f_ref_map).enumerate() {
        let scale = e.abs().max(1e-15);
        assert!((g - e).abs() / scale < 1e-12, "facet cell {i}: {g} vs {e}");
    }
    Ok(())
}

#[test]
fn eight_facet_scalar_and_spectral_reweight_match_the_depth_sweep() -> TestResult {
    let f = build_facet_scene(
        (0..8)
            .map(|_| Arc::new(IdealCoating::splitter(0.05)) as Arc<dyn Coating>)
            .collect(),
        10.0,
        -2.0,
    )?;
    let launch = facet_launch(&f)?;
    let samples = [(460.0, 0.3), (LAMBDA_NM, 0.5), (625.0, 0.2)];
    let observer = Observer::Cie1931_2deg;
    for (depth, expected_beams) in (10..=FACET_SCALAR_DEPTH).zip([2, 3, 7, 13, 22]) {
        let cfg = BeamConfig::default()
            .with_eyebox(f.eye)
            .with_merge(MergePolicy::None)
            .with_max_depth(depth)
            .with_energy_cutoff(0.0);
        let tracer = BeamTracer::new(&f.scene, &cfg)?;
        let reference = tracer.trace_field(&launch)?;
        assert_eq!(reference.detector_beams.len(), expected_beams, "depth {depth}");
        let ref_map = cell_map(&reference.detector_beams, f.extent_x, f.extent_y, 16, 2);
        for merge in [MergePolicy::None, MergePolicy::Signature] {
            let table = BeamTracer::new(&f.scene, &cfg.clone().with_merge(merge))?
                .trace_scalar_reweight(&launch, f.extent_x, f.extent_y, 16, 2)?;
            let result = table.evaluate(&ScalarDesign::new())?;
            assert!((result.delivered - reference.delivered).abs() <= 1e-12 * reference.delivered);
            let max_error = result
                .cell_map
                .iter()
                .zip(&ref_map)
                .map(|(g, e)| (g - e).abs())
                .fold(0.0, f64::max);
            println!(
                "depth {depth}, {merge:?}: {} beams, scalar {:.15} vs {:.15}, max cell error {max_error:.2e}",
                reference.detector_beams.len(),
                result.delivered,
                reference.delivered
            );
            for (&g, &e) in result.cell_map.iter().zip(&ref_map) {
                assert!(
                    (g - e).abs() <= 1e-12 * e.abs().max(1e-15),
                    "depth {depth}, {merge:?}: {g} vs {e}"
                );
            }
        }

        let spectral = tracer.trace_polarized_reweight_spectral(&launch, &samples, f.extent_x, f.extent_y, 16, 2)?;
        assert!(!spectral.traced_per_wavelength());
        let result = spectral.evaluate(
            &CoatingDesign::new(),
            SourcePolarization::linear_s(),
            observer,
            &ColourReportConfig::default(),
        )?;
        let reference = BeamTracer::new(&f.scene, &cfg.with_polarized(true))?.trace_spectral_xyz(
            &launch.clone().with_jones(JonesVector::linear_horizontal()),
            &samples,
            observer,
        )?;
        let delivered: f64 = reference.per_wavelength.iter().map(|(_, w, r)| w * r.delivered).sum();
        assert!((result.delivered - delivered).abs() <= 1e-12 * delivered);
        let ref_map = reference.xyz_map(f.extent_x, f.extent_y, 16, 2, observer)?;
        let mut max_error: f64 = 0.0;
        for (got, expected) in result.xyz_map.xyz.iter().zip(&ref_map.xyz) {
            for (&g, &e) in got.iter().zip(expected) {
                max_error = max_error.max((g - e).abs());
                assert!(
                    (g - e).abs() <= 1e-12 * e.abs().max(1e-15),
                    "spectral depth {depth}: {g} vs {e}"
                );
            }
        }
        println!(
            "depth {depth}: spectral {:.15} vs {delivered:.15}, max XYZ cell error {max_error:.2e}",
            result.delivered
        );
    }
    Ok(())
}

#[test]
fn scalar_reweight_refuses_a_conflicting_delivered_query() -> TestResult {
    #[derive(Debug)]
    struct TwoWeights;

    impl Interaction for TwoWeights {
        fn interact(&self, ctx: &Context<'_>, out: &mut Vec<Branch>) {
            out.push(Branch::new(ctx.direction, 0.25, BranchKind::Transmitted));
            out.push(Branch::new(ctx.direction, 0.75, BranchKind::Transmitted));
        }

        fn paraxial_power(&self, _: f64, _: f64, _: f64, _: f64) -> f64 {
            0.0
        }
    }

    let mut scene = Scene::new();
    let split =
        Surface::new(Arc::new(Conic::plane()), Arc::new(TwoWeights)).with_aperture(Aperture::rectangular(2.0, 2.0));
    let split = scene.push(SceneSurface::new(split, air(), air()));
    let eye = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 1.0))?)
        .with_aperture(Aperture::rectangular(2.0, 2.0));
    let eye = scene.push(SceneSurface::new(eye, air(), air()).detector());
    let launch = BeamLaunch::new(
        vec![
            Vec3::new(-1.0, -1.0, -1.0),
            Vec3::new(1.0, -1.0, -1.0),
            Vec3::new(1.0, 1.0, -1.0),
            Vec3::new(-1.0, 1.0, -1.0),
        ],
        Vec3::z(),
        LAMBDA_NM,
        1.0,
    )?;
    let cfg = BeamConfig::default()
        .with_eyebox(eye)
        .with_merge(MergePolicy::Signature);
    let trace = BeamTracer::new(&scene, &cfg)?.trace_field(&launch)?;
    assert!((trace.delivered - 1.0).abs() < 1e-15);
    let error = ScalarReweightTable::from_beam_result(&trace, (-2.0, 2.0), (-2.0, 2.0), 1, 1)
        .expect_err("the same delivered query has distinct weights")
        .to_string();
    assert!(error.contains("conflicting scalar weights"), "{error}");
    assert!(
        error.contains(&format!(
            "EventKey {{ surface: {split}, region: None, kind: Transmitted }}"
        )),
        "{error}"
    );
    Ok(())
}

// ============================================================================
// 2. Polarized re-weighting exactness (1e-12 relative on Stokes per cell)
//    Facet array & 40-mirror cascade × 6 polarizations × 3 coating designs
// ============================================================================

#[test]
fn polarized_reweight_matches_full_retrace_to_1e_12_on_facet_array_and_cascade() -> TestResult {
    let reg = coating_registry();
    let states = [
        ("linear_s", SourcePolarization::linear_s()),
        ("linear_p", SourcePolarization::linear_p()),
        ("linear_45", SourcePolarization::linear_45()),
        ("linear_135", SourcePolarization::linear_135()),
        ("circular_r", SourcePolarization::circular_right()),
        ("unpolarized", SourcePolarization::unpolarized()),
    ];

    // --- A. 8-facet array, 3 distinct coating designs ---
    let n_facets = 8;
    let base_thicks: Vec<f64> = (0..n_facets).map(|k| 20.0 + 4.0 * k as f64).collect();
    let f_base = build_facet_scene(make_sio2_coatings(&reg, &base_thicks), 10.0, -2.0)?;
    let f_launch = facet_launch(&f_base)?;
    let f_cfg = BeamConfig::default()
        .with_eyebox(f_base.eye)
        .with_max_depth(14)
        .with_energy_cutoff(0.0);
    let f_table = BeamTracer::new(&f_base.scene, &f_cfg)?.trace_polarized_reweight(
        &f_launch,
        f_base.extent_x,
        f_base.extent_y,
        16,
        2,
    )?;

    let design_sets: [(&str, Vec<Arc<dyn Coating>>); 3] = [
        (
            "graded_sio2_steep",
            make_sio2_coatings(&reg, &[15.0, 22.0, 29.0, 36.0, 44.0, 52.0, 62.0, 75.0]),
        ),
        (
            "bilayer_sio2_tio2",
            make_bilayer_coatings(
                &reg,
                &[
                    (18.0, 10.0),
                    (22.0, 12.0),
                    (26.0, 14.0),
                    (30.0, 16.0),
                    (34.0, 18.0),
                    (38.0, 20.0),
                    (42.0, 22.0),
                    (46.0, 24.0),
                ],
            ),
        ),
        (
            "mgf2_graded",
            (0..n_facets)
                .map(|k| {
                    #[allow(clippy::cast_precision_loss)]
                    let d = 25.0 + 6.0 * k as f64;
                    Arc::new(NavetteCoating::new(
                        LayerStack::new(vec![LayerSpec::new("MgF2", d)]),
                        Arc::clone(&reg),
                    )) as Arc<dyn Coating>
                })
                .collect(),
        ),
    ];

    for (d_name, coats) in &design_sets {
        let mut design = CoatingDesign::new();
        for (&fid, c) in f_base.facet_ids.iter().zip(coats) {
            design.set(fid, None, Arc::clone(c));
        }
        let f_retrace_scene = build_facet_scene(coats.clone(), 10.0, -2.0)?;

        for &(s_name, sp) in &states {
            let got = f_table.evaluate(&design, sp, LAMBDA_NM)?;
            let expected = full_retrace_stokes(
                &f_retrace_scene.scene,
                f_retrace_scene.eye,
                &f_launch,
                sp,
                0.0,
                14,
                f_retrace_scene.extent_x,
                f_retrace_scene.extent_y,
                16,
                2,
            )?;
            assert_stokes_maps_close(&got.stokes_map, &expected, 1e-12, &format!("facet/{d_name}/{s_name}"));

            // Also verify Mueller and no-prefix-cache agree to 1e-12 on the first design.
            if *d_name == "graded_sio2_steep" && (s_name == "linear_45" || s_name == "unpolarized") {
                let mueller = f_table.evaluate_mueller(&design, sp, LAMBDA_NM)?;
                assert_stokes_maps_close(
                    &mueller.stokes_map,
                    &expected,
                    1e-12,
                    &format!("facet/mueller/{s_name}"),
                );
                let uncached = f_table.evaluate_without_prefix_cache(&design, sp, LAMBDA_NM)?;
                assert_stokes_maps_close(
                    &uncached.stokes_map,
                    &expected,
                    1e-12,
                    &format!("facet/uncached/{s_name}"),
                );
            }
        }
    }

    // Partially polarized state: 0.6 linear_45 + 0.4 unpolarized.
    {
        let mut design = CoatingDesign::new();
        for (&fid, c) in f_base.facet_ids.iter().zip(&design_sets[0].1) {
            design.set(fid, None, Arc::clone(c));
        }
        let partial = SourcePolarization::partially_polarized(0.6, JonesVector::linear_45())?;
        let got = f_table.evaluate(&design, partial, LAMBDA_NM)?;
        let pure = f_table.evaluate(&design, SourcePolarization::linear_45(), LAMBDA_NM)?;
        let unpol = f_table.evaluate(&design, SourcePolarization::unpolarized(), LAMBDA_NM)?;
        let expected: Vec<Stokes> = pure
            .stokes_map
            .iter()
            .zip(&unpol.stokes_map)
            .map(|(a, b)| Stokes {
                s0: 0.6 * a.s0 + 0.4 * b.s0,
                s1: 0.6 * a.s1 + 0.4 * b.s1,
                s2: 0.6 * a.s2 + 0.4 * b.s2,
                s3: 0.6 * a.s3 + 0.4 * b.s3,
            })
            .collect();
        assert_stokes_maps_close(&got.stokes_map, &expected, 1e-12, "facet/partially_polarized");
    }

    // --- B. 40-mirror cascade, 3 distinct coating designs ---
    let base_c_coats: Vec<Arc<dyn Coating>> = (0..40)
        .map(|_| {
            Arc::new(NavetteCoating::new(
                LayerStack::new(vec![LayerSpec::new("TiO2", 18.0)]),
                Arc::clone(&reg),
            )) as Arc<dyn Coating>
        })
        .collect();
    let c_base = build_cascade_scene(base_c_coats, n_glass(1.5))?;
    let c_launch = cascade_launch()?;
    let c_cfg = BeamConfig::default()
        .with_eyebox(c_base.eye)
        .with_max_depth(64)
        .with_energy_cutoff(0.0);
    let c_table = BeamTracer::new(&c_base.scene, &c_cfg)?.trace_polarized_reweight(
        &c_launch,
        c_base.extent_x,
        c_base.extent_y,
        40,
        2,
    )?;

    let c_designs: [(&str, Vec<Arc<dyn Coating>>); 3] = [
        (
            "tio2_ramp",
            (0..40)
                .map(|k| {
                    #[allow(clippy::cast_precision_loss)]
                    let d = 10.0 + 0.8 * k as f64;
                    Arc::new(NavetteCoating::new(
                        LayerStack::new(vec![LayerSpec::new("TiO2", d)]),
                        Arc::clone(&reg),
                    )) as Arc<dyn Coating>
                })
                .collect(),
        ),
        (
            "bilayer_ramp",
            (0..40)
                .map(|k| {
                    #[allow(clippy::cast_precision_loss)]
                    let d1 = 15.0 + 0.5 * k as f64;
                    #[allow(clippy::cast_precision_loss)]
                    let d2 = 12.0 + 0.4 * k as f64;
                    Arc::new(NavetteCoating::new(
                        LayerStack::new(vec![LayerSpec::new("SiO2", d1), LayerSpec::new("TiO2", d2)]),
                        Arc::clone(&reg),
                    )) as Arc<dyn Coating>
                })
                .collect(),
        ),
        (
            "ideal_graded",
            (0..40)
                .map(|k| {
                    #[allow(clippy::cast_precision_loss)]
                    let r = 0.03 + 0.005 * k as f64;
                    Arc::new(IdealCoating::splitter(r)) as Arc<dyn Coating>
                })
                .collect(),
        ),
    ];

    for (d_name, coats) in &c_designs {
        let mut design = CoatingDesign::new();
        for (&mid, c) in c_base.mirror_ids.iter().zip(coats) {
            design.set(mid, None, Arc::clone(c));
        }
        let c_retrace_scene = build_cascade_scene(coats.clone(), n_glass(1.5))?;
        for &(s_name, sp) in &states {
            let got = c_table.evaluate(&design, sp, LAMBDA_NM)?;
            let expected = full_retrace_stokes(
                &c_retrace_scene.scene,
                c_retrace_scene.eye,
                &c_launch,
                sp,
                0.0,
                64,
                c_retrace_scene.extent_x,
                c_retrace_scene.extent_y,
                40,
                2,
            )?;
            assert_stokes_maps_close(
                &got.stokes_map,
                &expected,
                1e-12,
                &format!("cascade40/{d_name}/{s_name}"),
            );
        }
    }

    Ok(())
}

// ============================================================================
// 3. Spectral re-weighting (non-dispersive & dispersive) + 1/4/8-thread bit-exact
// ============================================================================

#[test]
fn spectral_reweight_non_dispersive_and_dispersive_and_thread_determinism() -> TestResult {
    let reg = coating_registry();
    let source = SpectralSource::new(vec![
        SpectralLine::new(460.0, 1.0, LineShape::Gaussian { fwhm_nm: 20.0 })?,
        SpectralLine::new(532.0, 1.0, LineShape::Gaussian { fwhm_nm: 25.0 })?,
        SpectralLine::new(625.0, 1.0, LineShape::Gaussian { fwhm_nm: 20.0 })?,
    ])?;
    let samples = source.discrete_samples(DiscreteSpacing::EqualPower, SampleAllocation::Total(16))?;

    // --- A. Non-dispersive 8-facet array: traces geometry ONCE ---
    let base_thicks: Vec<f64> = (0..8).map(|k| 25.0 + 3.0 * k as f64).collect();
    let f_base = build_facet_scene(make_sio2_coatings(&reg, &base_thicks), 10.0, -2.0)?;
    let f_launch = facet_launch(&f_base)?;
    let cfg = BeamConfig::default()
        .with_eyebox(f_base.eye)
        .with_max_depth(14)
        .with_energy_cutoff(0.0);
    let spec_table = BeamTracer::new(&f_base.scene, &cfg)?.trace_polarized_reweight_spectral(
        &f_launch,
        &samples,
        f_base.extent_x,
        f_base.extent_y,
        16,
        2,
    )?;
    assert!(
        !spec_table.traced_per_wavelength(),
        "non-dispersive facet array must trace geometry once"
    );

    let new_thicks: Vec<f64> = (0..8).map(|k| 20.0 + 5.0 * k as f64).collect();
    let new_coats = make_sio2_coatings(&reg, &new_thicks);
    let mut design = CoatingDesign::new();
    for (&fid, c) in f_base.facet_ids.iter().zip(&new_coats) {
        design.set(fid, None, Arc::clone(c));
    }

    let ccfg = ColourReportConfig::default();
    let res = spec_table.evaluate(&design, SourcePolarization::linear_s(), Observer::Cie1931_2deg, &ccfg)?;
    assert!(!res.traced_per_wavelength);
    assert!(res.delivered > 0.0);
    assert!(res.max_delta_uv_prime.is_finite());
    assert!(res.max_chroma_delta_e2000.is_finite());

    // Independent polarized spectral retrace via `BeamTracer::trace_spectral_xyz`.
    let f_new = build_facet_scene(new_coats, 10.0, -2.0)?;
    let ref_cfg = BeamConfig::default()
        .with_eyebox(f_new.eye)
        .with_merge(MergePolicy::None)
        .with_max_depth(14)
        .with_energy_cutoff(0.0)
        .with_polarized(true);
    let ref_launch = f_launch.clone().with_jones(JonesVector::linear_horizontal());
    let ref_spec =
        BeamTracer::new(&f_new.scene, &ref_cfg)?.trace_spectral_xyz(&ref_launch, &samples, Observer::Cie1931_2deg)?;
    let ref_xyz = ref_spec.xyz_map(f_new.extent_x, f_new.extent_y, 16, 2, Observer::Cie1931_2deg)?;

    for (i, (g, e)) in res.xyz_map.xyz.iter().zip(&ref_xyz.xyz).enumerate() {
        for ch in 0..3 {
            let scale = e[ch].abs().max(1e-15);
            assert!(
                (g[ch] - e[ch]).abs() / scale < 1e-11,
                "spectral XYZ cell {i} ch {ch}: {} vs {}",
                g[ch],
                e[ch]
            );
        }
    }

    // Bit-identical determinism across 1, 4, and 8 threads.
    let run_with_threads = |threads: usize| -> core::result::Result<Vec<u64>, Box<dyn std::error::Error>> {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build()?;
        let r = pool
            .install(|| spec_table.evaluate(&design, SourcePolarization::linear_s(), Observer::Cie1931_2deg, &ccfg))?;
        let mut bits = Vec::new();
        for c in &r.xyz_map.xyz {
            bits.push(c[0].to_bits());
            bits.push(c[1].to_bits());
            bits.push(c[2].to_bits());
        }
        for &p in &r.power_map {
            bits.push(p.to_bits());
        }
        bits.push(r.max_chroma_delta_e2000.to_bits());
        bits.push(r.max_delta_uv_prime.to_bits());
        Ok(bits)
    };
    let b1 = run_with_threads(1)?;
    let b4 = run_with_threads(4)?;
    let b8 = run_with_threads(8)?;
    assert_eq!(b1, b4, "1-thread vs 4-thread must be bit-identical");
    assert_eq!(b1, b8, "1-thread vs 8-thread must be bit-identical");

    // --- B. Dispersive N-BK7 cascade: traces once per wavelength ---
    let nbk7: Arc<dyn Material> = presets::presets().get("N-BK7").ok_or("missing N-BK7 preset")?;
    let c_coats: Vec<Arc<dyn Coating>> = (0..6)
        .map(|_| {
            Arc::new(NavetteCoating::new(
                LayerStack::new(vec![LayerSpec::new("TiO2", 25.0)]),
                Arc::clone(&reg),
            )) as Arc<dyn Coating>
        })
        .collect();
    let disp_scene = build_cascade_scene(c_coats, nbk7)?;
    let c_launch = cascade_launch()?;
    let disp_cfg = BeamConfig::default()
        .with_eyebox(disp_scene.eye)
        .with_energy_cutoff(1e-12);
    let disp_samples = &samples[..4];
    let disp_table = BeamTracer::new(&disp_scene.scene, &disp_cfg)?.trace_polarized_reweight_spectral(
        &c_launch,
        disp_samples,
        disp_scene.extent_x,
        disp_scene.extent_y,
        12,
        2,
    )?;
    assert!(
        disp_table.traced_per_wavelength(),
        "dispersive N-BK7 cascade must trace once per wavelength"
    );
    let disp_res = disp_table.evaluate(
        &CoatingDesign::new(),
        SourcePolarization::linear_p(),
        Observer::Cie1931_2deg,
        &ccfg,
    )?;
    assert!(disp_res.traced_per_wavelength);
    assert!(disp_res.delivered > 0.0);

    Ok(())
}

// ============================================================================
// 4. Validity checks: geometry changes & TIR -> partial transmission
// ============================================================================

#[test]
fn validity_checks_refuse_geometry_changes_and_tir_to_transmission() -> TestResult {
    let reg = coating_registry();
    let f_base = build_facet_scene(make_sio2_coatings(&reg, &[25.0, 30.0, 35.0, 40.0]), 8.0, -1.0)?;
    let f_launch = facet_launch(&f_base)?;
    let cfg = BeamConfig::default()
        .with_eyebox(f_base.eye)
        .with_max_depth(14)
        .with_energy_cutoff(0.0);
    let table = BeamTracer::new(&f_base.scene, &cfg)?.trace_polarized_reweight(
        &f_launch,
        f_base.extent_x,
        f_base.extent_y,
        8,
        2,
    )?;

    // 1. Refuse coating on a detector (non-interface) surface.
    let bad_det = CoatingDesign::new().with_coating(f_base.eye, None, Arc::new(IdealCoating::splitter(0.5)));
    let err_det = table
        .evaluate(&bad_det, SourcePolarization::linear_s(), LAMBDA_NM)
        .expect_err("coating on detector surface must be refused");
    assert!(
        err_det.to_string().contains("non-interface"),
        "unexpected error: {err_det}"
    );

    // 2. Refuse out-of-range surface id.
    let bad_id = CoatingDesign::new().with_coating(999, None, Arc::new(IdealCoating::splitter(0.5)));
    assert!(
        table
            .evaluate(&bad_id, SourcePolarization::linear_s(), LAMBDA_NM)
            .is_err()
    );

    // 3. Detect & refuse a coating that turns TIR on the slab face into partial
    //    transmission (IdealCoating::splitter(0.5) has T = 0.5 even above critical angle).
    let tir_breaker =
        CoatingDesign::new().with_coating(f_base.slab_top_id, None, Arc::new(IdealCoating::splitter(0.5)));
    let err_tir = table
        .evaluate(&tir_breaker, SourcePolarization::linear_s(), LAMBDA_NM)
        .expect_err("coating turning TIR into partial transmission must be flagged");
    assert!(
        err_tir.to_string().contains("TIR"),
        "error should flag TIR -> partial transmission, got: {err_tir}"
    );

    // 4. `CoatingDesign::from_scene_diff` refuses a scene that changes a surface
    //    into a direction-changing ThinLens.
    let mut modified_scene = Scene::new();
    for (i, ss) in f_base.scene.surfaces().iter().enumerate() {
        if i == f_base.facet_ids[0] {
            let mut s = ss.surface.clone();
            s.interaction = Arc::new(ThinLens { focal_length_mm: 50.0 });
            modified_scene.push(SceneSurface::new(s, Arc::clone(&ss.front), Arc::clone(&ss.back)));
        } else {
            modified_scene.push(ss.clone());
        }
    }
    let err_geom = CoatingDesign::from_scene_diff(&f_base.scene, &modified_scene, LAMBDA_NM)
        .expect_err("turning a surface into a ThinLens must be refused");
    assert!(
        err_geom.to_string().contains("geometry") || err_geom.to_string().contains("thin-lens"),
        "unexpected error: {err_geom}"
    );

    // 5. Symmetric topology check on cascade slab faces (base R = 0):
    //    adding reflection where no reflected branch was traced must error in
    //    both polarized and scalar modes.
    let c_coats: Vec<Arc<dyn Coating>> = (0..6)
        .map(|_| Arc::new(IdealCoating::splitter(0.15)) as Arc<dyn Coating>)
        .collect();
    let c_base = build_cascade_scene(c_coats, n_glass(1.5))?;
    let c_launch = cascade_launch()?;

    // 5a. Polarized: adding R = 0.1 on slab bottom (base IdealCoating::splitter(0.0)).
    let c_ptable = BeamTracer::new(
        &c_base.scene,
        &BeamConfig::default().with_eyebox(c_base.eye).with_energy_cutoff(0.0),
    )?
    .trace_polarized_reweight(&c_launch, c_base.extent_x, c_base.extent_y, 12, 2)?;
    let add_refl =
        CoatingDesign::new().with_coating(c_base.slab_bottom_id, None, Arc::new(IdealCoating::splitter(0.1)));
    let err_refl = c_ptable
        .evaluate(&add_refl, SourcePolarization::linear_s(), LAMBDA_NM)
        .expect_err("adding reflection to an R=0 cascade slab face must be refused");
    assert!(
        err_refl.to_string().contains("reflection"),
        "error should flag untraced reflection, got: {err_refl}"
    );

    // 5b. Scalar: assigning non-zero weight to an event key absent from the table
    //     (the cascade slab bottom Reflected branch, or an untraced diffraction order).
    let c_stable = BeamTracer::new(
        &c_base.scene,
        &BeamConfig::default()
            .with_eyebox(c_base.eye)
            .with_merge(MergePolicy::Signature)
            .with_energy_cutoff(0.0),
    )?
    .trace_scalar_reweight(&c_launch, c_base.extent_x, c_base.extent_y, 12, 2)?;
    let mut bad_scalar_refl = ScalarDesign::new();
    bad_scalar_refl.set(c_base.slab_bottom_id, None, BranchKind::Reflected, 0.1);
    let err_s_refl = c_stable
        .evaluate(&bad_scalar_refl)
        .expect_err("non-zero scalar weight on R=0 slab face must be refused");
    assert!(
        err_s_refl.to_string().contains("untraced event"),
        "unexpected scalar error: {err_s_refl}"
    );
    let mut bad_scalar_diff = ScalarDesign::new();
    bad_scalar_diff.set(
        c_base.slab_top_id,
        None,
        BranchKind::Diffracted {
            order: 1,
            side: taffeta_core::snell::Side::Transmit,
        },
        0.2,
    );
    assert!(
        c_stable.evaluate(&bad_scalar_diff).is_err(),
        "non-zero weight on untraced diffraction order must be refused"
    );

    Ok(())
}

// ============================================================================
// 4b. Culled-tail accounting bound on the 40-facet array (1e-4 and 1e-6)
// ============================================================================

#[test]
fn culled_tail_bound_covers_retrace_difference_on_40_facet_array() -> TestResult {
    let reg = coating_registry();
    let n_facets = 40;
    let base_thicks: Vec<f64> = (0..n_facets)
        .map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let t = k as f64 / (n_facets - 1) as f64;
            20.0 + 30.0 * t
        })
        .collect();
    let f_base = build_facet_scene(make_sio2_coatings(&reg, &base_thicks), 32.0, -20.0)?;
    let f_launch = facet_launch(&f_base)?;

    // Candidate designs including ghost-amplifying thicker films.
    let candidates: [(&str, Vec<f64>); 3] = [
        ("base", base_thicks.clone()),
        (
            "steep_ramp",
            (0..n_facets)
                .map(|k| {
                    #[allow(clippy::cast_precision_loss)]
                    let t = k as f64 / (n_facets - 1) as f64;
                    15.0 + 55.0 * t
                })
                .collect(),
        ),
        ("thick_uniform_65nm", vec![65.0; n_facets]),
    ];

    // Depth-limited cutoff-0 reference on the 40-facet array (max_depth = 14).
    let ref_depth = 14_u32;
    let mut ref_delivered: Vec<f64> = Vec::with_capacity(candidates.len());
    for (_, thicks) in &candidates {
        let coats = make_sio2_coatings(&reg, thicks);
        let f_ref = build_facet_scene(coats, 32.0, -20.0)?;
        let res = BeamTracer::new(
            &f_ref.scene,
            &BeamConfig::default()
                .with_eyebox(f_ref.eye)
                .with_merge(MergePolicy::None)
                .with_max_depth(ref_depth)
                .with_energy_cutoff(0.0)
                .with_polarized(true),
        )?
        .trace_field(&f_launch.clone().with_jones(JonesVector::linear_horizontal()))?;
        ref_delivered.push(res.delivered);
    }

    for &cutoff in &[1e-4_f64, 1e-6_f64] {
        let table = BeamTracer::new(
            &f_base.scene,
            &BeamConfig::default()
                .with_eyebox(f_base.eye)
                .with_max_depth(ref_depth)
                .with_energy_cutoff(cutoff),
        )?
        .trace_polarized_reweight(&f_launch, f_base.extent_x, f_base.extent_y, 40, 2)?;
        assert!(table.stats().cut_leaves > 0, "expected cut leaves at cutoff {cutoff}");

        for ((name, thicks), &ref_deliv) in candidates.iter().zip(&ref_delivered) {
            let mut design = CoatingDesign::new();
            for (&fid, c) in f_base.facet_ids.iter().zip(make_sio2_coatings(&reg, thicks)) {
                design.set(fid, None, c);
            }
            let eval = table.evaluate(&design, SourcePolarization::linear_s(), LAMBDA_NM)?;
            let actual_diff = (eval.delivered - ref_deliv).abs();
            assert!(
                eval.culled_power_bound + 1e-13 >= actual_diff,
                "40-facet cutoff={cutoff} {name}: culled_power_bound {:.3e} < actual |reweight - retrace| {:.3e}",
                eval.culled_power_bound,
                actual_diff
            );
        }
    }

    Ok(())
}

// ============================================================================
// 4c. Polarized exactness on the 40-facet array (all 6 states × 3 designs)
// ============================================================================

#[test]
fn polarized_reweight_exactness_on_40_facet_array_all_six_states_and_three_designs() -> TestResult {
    let reg = coating_registry();
    let n_facets = 40;
    let base_thicks: Vec<f64> = (0..n_facets)
        .map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let t = k as f64 / (n_facets - 1) as f64;
            20.0 + 30.0 * t
        })
        .collect();
    let f_base = build_facet_scene(make_sio2_coatings(&reg, &base_thicks), 32.0, -20.0)?;
    let f_launch = facet_launch(&f_base)?;

    let states = [
        ("linear_s", SourcePolarization::linear_s()),
        ("linear_p", SourcePolarization::linear_p()),
        ("linear_45", SourcePolarization::linear_45()),
        ("linear_135", SourcePolarization::linear_135()),
        ("circular_r", SourcePolarization::circular_right()),
        ("unpolarized", SourcePolarization::unpolarized()),
    ];

    let designs: [(&str, Vec<Arc<dyn Coating>>); 3] = [
        (
            "sio2_steep",
            make_sio2_coatings(
                &reg,
                &(0..n_facets)
                    .map(|k| {
                        #[allow(clippy::cast_precision_loss)]
                        let t = k as f64 / (n_facets - 1) as f64;
                        16.0 + 44.0 * t
                    })
                    .collect::<Vec<_>>(),
            ),
        ),
        (
            "bilayer_sio2_tio2",
            make_bilayer_coatings(
                &reg,
                &(0..n_facets)
                    .map(|k| {
                        #[allow(clippy::cast_precision_loss)]
                        let t = k as f64 / (n_facets - 1) as f64;
                        (18.0 + 22.0 * t, 8.0 + 12.0 * t)
                    })
                    .collect::<Vec<_>>(),
            ),
        ),
        (
            "mgf2_graded",
            (0..n_facets)
                .map(|k| {
                    #[allow(clippy::cast_precision_loss)]
                    let t = k as f64 / (n_facets - 1) as f64;
                    Arc::new(NavetteCoating::new(
                        LayerStack::new(vec![LayerSpec::new("MgF2", 22.0 + 34.0 * t)]),
                        Arc::clone(&reg),
                    )) as Arc<dyn Coating>
                })
                .collect(),
        ),
    ];

    // Part A: depth-limited cutoff-0 on the 40-facet array -> exact to 1e-12 on
    // every cell for all 6 polarization states × 3 coating designs.
    let depth_limit = 14_u32;
    let table_exact = BeamTracer::new(
        &f_base.scene,
        &BeamConfig::default()
            .with_eyebox(f_base.eye)
            .with_max_depth(depth_limit)
            .with_energy_cutoff(0.0),
    )?
    .trace_polarized_reweight(&f_launch, f_base.extent_x, f_base.extent_y, 40, 2)?;

    for (d_name, coats) in &designs {
        let mut design = CoatingDesign::new();
        for (&fid, c) in f_base.facet_ids.iter().zip(coats) {
            design.set(fid, None, Arc::clone(c));
        }
        let f_ref = build_facet_scene(coats.clone(), 32.0, -20.0)?;
        for &(s_name, sp) in &states {
            let got = table_exact.evaluate(&design, sp, LAMBDA_NM)?;
            let expected = full_retrace_stokes(
                &f_ref.scene,
                f_ref.eye,
                &f_launch,
                sp,
                0.0,
                depth_limit,
                f_ref.extent_x,
                f_ref.extent_y,
                40,
                2,
            )?;
            assert_stokes_maps_close(
                &got.stokes_map,
                &expected,
                1e-12,
                &format!("40facet_exact/{d_name}/{s_name}"),
            );
        }
    }

    // Part B: full-depth (max_depth = 64) 40-facet array at cutoff = 1e-6 ->
    // verify culled_power_bound covers |reweight - retrace(1e-6)| for all 3
    // designs × 6 states.
    let table_full = BeamTracer::new(
        &f_base.scene,
        &BeamConfig::default()
            .with_eyebox(f_base.eye)
            .with_max_depth(64)
            .with_energy_cutoff(1e-6),
    )?
    .trace_polarized_reweight(&f_launch, f_base.extent_x, f_base.extent_y, 40, 2)?;

    for (d_name, coats) in &designs {
        let mut design = CoatingDesign::new();
        for (&fid, c) in f_base.facet_ids.iter().zip(coats) {
            design.set(fid, None, Arc::clone(c));
        }
        let f_ref = build_facet_scene(coats.clone(), 32.0, -20.0)?;
        for &(s_name, sp) in &states {
            let got = table_full.evaluate(&design, sp, LAMBDA_NM)?;
            let expected = full_retrace_stokes(
                &f_ref.scene,
                f_ref.eye,
                &f_launch,
                sp,
                1e-6,
                64,
                f_ref.extent_x,
                f_ref.extent_y,
                40,
                2,
            )?;
            let ref_deliv: f64 = expected.iter().map(|s| s.s0).sum();
            let got_deliv: f64 = got.stokes_map.iter().map(|s| s.s0).sum();
            let diff = (got_deliv - ref_deliv).abs();
            // The bound from table_full covers paths cut in table_full; retrace
            // at 1e-6 may also cut paths slightly differently, so both are well
            // within `2 * culled_power_bound + 1e-4` (and tiny compared to delivered).
            assert!(
                diff <= got.culled_power_bound + 1e-5,
                "40facet_full/{d_name}/{s_name}: |diff|={diff:.3e}, bound={:.3e}",
                got.culled_power_bound
            );
        }
    }

    Ok(())
}

// ============================================================================
// 4d. A pentaprism's mirror faces answer with their own weight, never with the
//     interface's Fresnel window pair, and a design may not invent a coating
//     on them
// ============================================================================

/// Face size of the pentaprism fixtures, mm.
const PENTA_FACE_MM: f64 = 25.0;
/// Extrusion length of the pentaprism fixtures, mm.
const PENTA_LENGTH_MM: f64 = 20.0;
/// The index the fixtures' glass is held at: N-BK7 at the d line, real.
const PENTA_N: f64 = 1.5168;
/// Both fixtures' eyebox: a 32 mm square in the detector's own axes.
const PENTA_EXTENT: (f64, f64) = (-16.0, 16.0);
/// Grid cells per side.
const PENTA_CELLS: usize = 8;
/// Depth limit of the reference trace (and of the table's own trace).
const PENTA_MAX_DEPTH: u32 = 10;

/// Which of the two pentaprisms a fixture builds.
#[derive(Clone, Copy)]
enum PentaprismKind {
    /// `PrismBuilder::pentaprism`: *both* reflectors are `WallBehaviour::Mirror`,
    /// so a beam meets two ideal mirrors at 22.5°.
    Mirrored,
    /// The roof pentaprism's part: `reflecting_b` is mirrored and the roof pair is
    /// polished, so a beam meets one ideal mirror and two total internal
    /// reflections.
    Roofed,
}

impl PentaprismKind {
    /// The name a failure message uses for this part.
    const fn label(self) -> &'static str {
        match self {
            Self::Mirrored => "mirrored_pentaprism",
            Self::Roofed => "roof_pentaprism",
        }
    }
}

/// A pentaprism whose two reflectors are the built part's, with the entrance and
/// the exit face optionally coated — the only two faces a design here touches.
fn mirrored_pentaprism(
    entrance: Option<Arc<dyn Coating>>,
    exit: Option<Arc<dyn Coating>>,
) -> core::result::Result<Pentaprism, Box<dyn std::error::Error>> {
    let mut builder = PrismBuilder::pentaprism(n_glass(PENTA_N), air(), PENTA_FACE_MM)?.length_mm(PENTA_LENGTH_MM)?;
    if let Some(coating) = entrance {
        builder = builder.face(PentaprismFace::Entrance.index(), WallBehaviour::coated(coating))?;
    }
    if let Some(coating) = exit {
        builder = builder.face(PentaprismFace::Exit.index(), WallBehaviour::coated(coating))?;
    }
    Ok(Pentaprism::from_prism(builder.build()?)?)
}

/// [`roof_pentaprism`]'s part, built here so that the entrance and the exit face can
/// be coated: the roof pair stays polished (it total-internal-reflects at 49.21°) and
/// the remaining reflector stays mirrored (22.5° cannot reflect).
fn roof_pentaprism_with(
    entrance: Option<Arc<dyn Coating>>,
    exit: Option<Arc<dyn Coating>>,
) -> core::result::Result<RoofPrism, Box<dyn std::error::Error>> {
    let section = PrismSection::pentaprism(PENTA_FACE_MM)?;
    let mut builder = RoofPrismBuilder::new(n_glass(PENTA_N), air(), section)
        .roof(PentaprismFace::ReflectingA.index(), 90.0)?
        .length_mm(PENTA_LENGTH_MM)?
        .face(PentaprismFace::ReflectingB.index(), WallBehaviour::Mirror)?
        .role(PentaprismFace::Entrance.index(), RoofedFace::Entrance)?
        .role(PentaprismFace::Exit.index(), RoofedFace::Exit)?
        .role(PentaprismFace::ReflectingB.index(), RoofedFace::Reflecting)?
        .role(PentaprismFace::Truncation.index(), RoofedFace::Truncation)?
        .named("roof_pentaprism");
    if let Some(coating) = entrance {
        builder = builder.face(PentaprismFace::Entrance.index(), WallBehaviour::coated(coating))?;
    }
    if let Some(coating) = exit {
        builder = builder.face(PentaprismFace::Exit.index(), WallBehaviour::coated(coating))?;
    }
    Ok(builder.build()?)
}

/// A `Scene` copied surface by surface, so a fixture can hand its prism's scene out
/// by value: a `Scene` owns its search structure and is not `Clone`.
fn copy_scene(scene: &Scene) -> Scene {
    let mut out = Scene::new();
    for surface in scene.surfaces() {
        out.push(surface.clone());
    }
    out
}

/// The launch: a 4 mm × 4 mm beam 8 mm in front of the entrance face (`y = 0`,
/// `x ∈ [0, 25]`), travelling `+y` so that it enters perpendicular to it.
fn pentaprism_launch() -> core::result::Result<BeamLaunch, Box<dyn std::error::Error>> {
    let polygon = vec![
        Vec3::new(10.5, -8.0, -2.0),
        Vec3::new(14.5, -8.0, -2.0),
        Vec3::new(14.5, -8.0, 2.0),
        Vec3::new(10.5, -8.0, 2.0),
    ];
    Ok(BeamLaunch::new(polygon, Vec3::y(), LAMBDA_NM, 1.0)?)
}

/// A detector 15 mm past the exit face, facing back along the beam.
///
/// The deviation is a rotation of 90° about `z` — the line the two reflector planes
/// meet on — so a beam that enters the face at `y = 0` travelling `+y` leaves the
/// face at `x = 0` at `y = 12.5` travelling `−x`: the exit face's own centre,
/// carried there by that rotation. The detector stands 15 mm beyond it, wide enough
/// for both of the roof's orders.
fn pentaprism_detector(scene: &mut Scene) -> usize {
    scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(taffeta_core::interaction::Absorbing))
                .with_frame(Frame::looking_along(Vec3::new(-15.0, 12.5, 0.0), Vec3::x()).expect("a detector frame"))
                .with_aperture(Aperture::circular(40.0)),
            air(),
            air(),
        )
        .detector()
        .named("detector"),
    )
}

/// One pentaprism, ready to trace: its scene with a detector on it, the two faces a
/// design may coat, and the mirror faces it must refuse.
struct PentaprismFixture {
    scene: Scene,
    eye: usize,
    entrance: usize,
    exit: usize,
    mirrors: Vec<usize>,
}

impl PentaprismFixture {
    /// Builds the fixture of `kind`, coating the entrance and the exit face when
    /// asked. The ids are the *scene's*, which stop being the section's edge indices
    /// once a roof has split one face in two — hence the roles.
    fn build(
        kind: PentaprismKind,
        entrance: Option<Arc<dyn Coating>>,
        exit: Option<Arc<dyn Coating>>,
    ) -> core::result::Result<Self, Box<dyn std::error::Error>> {
        let (scene, entrance, exit, mirrors) = match kind {
            PentaprismKind::Mirrored => {
                let prism = mirrored_pentaprism(entrance, exit)?;
                (
                    copy_scene(prism.scene()),
                    prism.surface(PentaprismFace::Entrance),
                    prism.surface(PentaprismFace::Exit),
                    vec![
                        prism.surface(PentaprismFace::ReflectingA),
                        prism.surface(PentaprismFace::ReflectingB),
                    ],
                )
            }
            PentaprismKind::Roofed => {
                let prism = roof_pentaprism_with(entrance, exit)?;
                let surface = |role| prism.surface(role).expect("the roof pentaprism has this role");
                (
                    copy_scene(prism.scene()),
                    surface(RoofedFace::Entrance),
                    surface(RoofedFace::Exit),
                    vec![surface(RoofedFace::Reflecting)],
                )
            }
        };
        let mut scene = scene;
        let eye = pentaprism_detector(&mut scene);
        Ok(Self {
            scene,
            eye,
            entrance,
            exit,
            mirrors,
        })
    }

    /// A polarized re-weight table on this fixture, in the configuration the
    /// reference retrace uses.
    fn table(&self, launch: &BeamLaunch) -> core::result::Result<PolarizedReweightTable, Box<dyn std::error::Error>> {
        let cfg = BeamConfig::default()
            .with_eyebox(self.eye)
            .with_max_depth(PENTA_MAX_DEPTH)
            .with_energy_cutoff(0.0);
        Ok(BeamTracer::new(&self.scene, &cfg)?.trace_polarized_reweight(
            launch,
            PENTA_EXTENT,
            PENTA_EXTENT,
            PENTA_CELLS,
            PENTA_CELLS,
        )?)
    }

    /// The reference: a full polarized retrace of this fixture for `source`.
    fn retrace(
        &self,
        launch: &BeamLaunch,
        source: SourcePolarization,
    ) -> core::result::Result<Vec<Stokes>, Box<dyn std::error::Error>> {
        full_retrace_stokes(
            &self.scene,
            self.eye,
            launch,
            source,
            0.0,
            PENTA_MAX_DEPTH,
            PENTA_EXTENT,
            PENTA_EXTENT,
            PENTA_CELLS,
            PENTA_CELLS,
        )
    }
}

/// The worst relative difference between two maps, in the metric
/// [`assert_stokes_maps_close`] uses.
fn worst_relative_difference(got: &[Stokes], expected: &[Stokes]) -> f64 {
    let max_s0 = expected.iter().map(|s| s.s0).fold(0.0_f64, f64::max);
    got.iter().zip(expected).fold(0.0_f64, |worst, (g, e)| {
        let scale = e.s0.abs().max(max_s0 * 1e-12).max(1e-30);
        let biggest = [
            (g.s0 - e.s0).abs(),
            (g.s1 - e.s1).abs(),
            (g.s2 - e.s2).abs(),
            (g.s3 - e.s3).abs(),
        ]
        .into_iter()
        .fold(0.0_f64, f64::max);
        worst.max(biggest / scale)
    })
}

#[test]
fn a_pentaprisms_mirror_faces_keep_their_weight_under_a_coating_design() -> TestResult {
    // `WallBehaviour::Mirror` is an *ideal* reflector: `Reflective` asks no medium
    // and reads no stack, so its branch is weight 1 at every angle and the
    // interface's Fresnel pair at the hit is a *window's* — the reflection of a
    // glass-air face, 2 % of the power at 22.5°. The polarization layer now answers
    // an uncoated `Reflect` branch with its own weight, and this table has to
    // follow: while it did not, a design that varies only the entrance and exit
    // coatings silently multiplied the mirror's own reflection by a window's.
    //
    // Five states, both parts, one design. The design is the scene's own design
    // variable — a stack on a face that has one — so the reference is a *full
    // retrace* of the same part with those two faces coated.
    let reg = coating_registry();
    let entrance: Arc<dyn Coating> = Arc::new(NavetteCoating::new(
        LayerStack::new(vec![LayerSpec::new("TiO2", 40.0)]),
        Arc::clone(&reg),
    ));
    let exit: Arc<dyn Coating> = Arc::new(NavetteCoating::new(
        LayerStack::new(vec![LayerSpec::new("MgF2", 95.0), LayerSpec::new("TiO2", 20.0)]),
        Arc::clone(&reg),
    ));
    let states = [
        ("s", SourcePolarization::linear_s()),
        ("p", SourcePolarization::linear_p()),
        ("linear_45", SourcePolarization::linear_45()),
        ("circular_right", SourcePolarization::circular_right()),
        ("unpolarized", SourcePolarization::unpolarized()),
    ];
    let launch = pentaprism_launch()?;

    // The fixture is the shipped part, not a look-alike: same roles, same faces.
    let shipped = roof_pentaprism(PENTA_FACE_MM)?;
    let rebuilt = roof_pentaprism_with(None, None)?;
    assert_eq!(rebuilt.roles(), shipped.roles(), "the roof fixture's roles");
    assert_eq!(rebuilt.solid().len(), shipped.solid().len(), "the roof fixture's faces");

    for kind in [PentaprismKind::Mirrored, PentaprismKind::Roofed] {
        let label = kind.label();
        let base = PentaprismFixture::build(kind, None, None)?;
        let table = base.table(&launch)?;
        let mut design = CoatingDesign::new();
        design.set(base.entrance, None, Arc::clone(&entrance));
        design.set(base.exit, None, Arc::clone(&exit));
        let coated = PentaprismFixture::build(kind, Some(Arc::clone(&entrance)), Some(Arc::clone(&exit)))?;

        let mut worst = 0.0_f64;
        for &(name, source) in &states {
            let got = table.evaluate(&design, source, LAMBDA_NM)?;
            let want = coated.retrace(&launch, source)?;
            assert_stokes_maps_close(&got.stokes_map, &want, 1e-12, &format!("{label}/{name}"));
            worst = worst.max(worst_relative_difference(&got.stokes_map, &want));
            // The beam really does go where this fixture says it goes.
            let delivered: f64 = want.iter().map(|s| s.s0).sum();
            assert!(delivered > 0.2, "{label}/{name}: only {delivered} of 1 delivered");
            if name == "s" {
                // The design has to *change* the answer, or this test could pass
                // against a table that ignores it.
                let uncoated = base.retrace(&launch, source)?;
                assert!(
                    worst_relative_difference(&want, &uncoated) > 1e-3,
                    "{label}: the entrance/exit coatings changed nothing, so the design is empty"
                );
            }
        }
        assert!(worst <= 1e-12, "{label}: worst relative difference {worst:e}");
        eprintln!("{label}: five states match a full polarized retrace, worst relative {worst:e}");
    }

    Ok(())
}

#[test]
fn a_coating_design_cannot_target_a_pentaprisms_mirror_faces() -> TestResult {
    // The mirror faces are the one interface a design cannot address: an ideal
    // reflector's `R = 1` is its interaction's, so the table refuses to vary
    // its coating. An explicit coated reflector is a distinct interaction
    // that has a coating to replace.
    let reg = coating_registry();
    let coating: Arc<dyn Coating> = Arc::new(NavetteCoating::new(
        LayerStack::new(vec![LayerSpec::new("TiO2", 40.0)]),
        Arc::clone(&reg),
    ));
    let launch = pentaprism_launch()?;

    for kind in [PentaprismKind::Mirrored, PentaprismKind::Roofed] {
        let label = kind.label();
        let fixture = PentaprismFixture::build(kind, None, None)?;
        let table = fixture.table(&launch)?;
        assert!(!fixture.mirrors.is_empty(), "{label}: no mirror face to refuse");
        for &mirror in &fixture.mirrors {
            let mut design = CoatingDesign::new();
            design.set(mirror, None, Arc::clone(&coating));
            let error = table
                .evaluate(&design, SourcePolarization::linear_s(), LAMBDA_NM)
                .expect_err("a design on an ideal mirror is refused");
            let message = error.to_string();
            assert!(
                message.contains("uncoated ideal mirror"),
                "{label}: surface {mirror}'s refusal reads {message}"
            );
        }
        // The same coating on the two faces that *are* coating slots is accepted.
        let mut design = CoatingDesign::new();
        design.set(fixture.entrance, None, Arc::clone(&coating));
        design.set(fixture.exit, None, Arc::clone(&coating));
        table
            .evaluate(&design, SourcePolarization::linear_s(), LAMBDA_NM)
            .expect("the entrance and the exit face are coating slots");
        eprintln!(
            "{label}: {} mirror face(s) refused, the entrance and exit accepted",
            fixture.mirrors.len()
        );
    }

    Ok(())
}

// ============================================================================
// 5. Optimization demo: coordinate search over per-facet SiO2 thicknesses
//    for a linearly s-polarized source, verified by independent full retrace
// ============================================================================

#[test]
fn coordinate_search_improves_polarized_eyebox_uniformity_and_matches_retrace() -> TestResult {
    let reg = coating_registry();
    let n_facets = 10;
    // Start from uniform 30 nm SiO2 across all facets (decays exponentially along x).
    let init_thicks = vec![30.0_f64; n_facets];
    let f_base = build_facet_scene(make_sio2_coatings(&reg, &init_thicks), 10.0, -3.0)?;
    let f_launch = facet_launch(&f_base)?;
    let cfg = BeamConfig::default()
        .with_eyebox(f_base.eye)
        .with_max_depth(14)
        .with_energy_cutoff(0.0);
    let table: PolarizedReweightTable = BeamTracer::new(&f_base.scene, &cfg)?.trace_polarized_reweight(
        &f_launch,
        f_base.extent_x,
        f_base.extent_y,
        10,
        1,
    )?;

    let eval_thicks = |thicks: &[f64]| -> Result<(f64, f64), Box<dyn std::error::Error>> {
        let mut design = CoatingDesign::new();
        for (&fid, &d) in f_base.facet_ids.iter().zip(thicks) {
            let c: Arc<dyn Coating> = Arc::new(NavetteCoating::new(
                LayerStack::new(vec![LayerSpec::new("SiO2", d)]),
                Arc::clone(&reg),
            ));
            design.set(fid, None, c);
        }
        let r = table.evaluate(&design, SourcePolarization::linear_s(), LAMBDA_NM)?;
        Ok((r.uniformity.min_over_max, r.efficiency))
    };

    let (init_u, init_eff) = eval_thicks(&init_thicks)?;

    // Coordinate search with shrinking step sizes [15, 7, 3, 1.5, 0.5] nm,
    // maximising min/max uniformity subject to efficiency >= 0.8 * init_eff.
    let mut best = init_thicks.clone();
    let mut best_u = init_u;
    let eff_floor = 0.8 * init_eff;
    for &step in &[15.0_f64, 7.0, 3.0, 1.5, 0.5] {
        for k in 0..n_facets {
            let cur = best[k];
            for &delta in &[-step, step] {
                let cand_d = (cur + delta).clamp(10.0, 120.0);
                if (cand_d - cur).abs() < 1e-9 {
                    continue;
                }
                let mut trial = best.clone();
                trial[k] = cand_d;
                let (u, eff) = eval_thicks(&trial)?;
                if eff >= eff_floor && u > best_u {
                    best = trial;
                    best_u = u;
                }
            }
        }
    }

    assert!(
        best_u > init_u * 1.5,
        "coordinate search should substantially improve uniformity: init {init_u:.4} -> opt {best_u:.4}"
    );

    // Confirm the final optimized design with an independent full polarized M1 retrace.
    let opt_coats = make_sio2_coatings(&reg, &best);
    let mut opt_design = CoatingDesign::new();
    for (&fid, c) in f_base.facet_ids.iter().zip(&opt_coats) {
        opt_design.set(fid, None, Arc::clone(c));
    }
    let opt_eval = table.evaluate(&opt_design, SourcePolarization::linear_s(), LAMBDA_NM)?;
    let opt_scene = build_facet_scene(opt_coats, 10.0, -3.0)?;
    let ref_stokes = full_retrace_stokes(
        &opt_scene.scene,
        opt_scene.eye,
        &f_launch,
        SourcePolarization::linear_s(),
        0.0,
        14,
        opt_scene.extent_x,
        opt_scene.extent_y,
        10,
        1,
    )?;
    assert_stokes_maps_close(&opt_eval.stokes_map, &ref_stokes, 1e-10, "opt_demo_final_retrace");

    Ok(())
}

// ============================================================================
// 6. Release-mode speed benchmarks (#[ignore])
// ============================================================================

#[test]
#[ignore = "release-mode M1c speed and prefix-dedup / Mueller comparison benchmark"]
fn m1c_speed_and_ablation_benchmarks() -> TestResult {
    let reg = coating_registry();
    let n_facets = 40;
    let base_thicks: Vec<f64> = (0..n_facets)
        .map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let t = k as f64 / (n_facets - 1) as f64;
            20.0 + 30.0 * t
        })
        .collect();

    // 40-facet array (same geometry as M1/M1b benchmarks: half_width=32, first_x=-20, cutoff=1e-4).
    let f_base = build_facet_scene(make_sio2_coatings(&reg, &base_thicks), 32.0, -20.0)?;
    let f_launch = facet_launch(&f_base)?;

    // --- A. Scalar re-weight speed on 40-facet array ---
    let s_cfg = BeamConfig::default()
        .with_eyebox(f_base.eye)
        .with_merge(MergePolicy::Signature)
        .with_energy_cutoff(1e-4);
    let t_s_build = Instant::now();
    let s_table = BeamTracer::new(&f_base.scene, &s_cfg)?.trace_scalar_reweight(
        &f_launch,
        f_base.extent_x,
        f_base.extent_y,
        40,
        4,
    )?;
    let s_build_ms = t_s_build.elapsed().as_secs_f64() * 1e3;

    let mut s_design = ScalarDesign::new();
    for &ev in s_table.events() {
        let w = match ev.kind {
            BranchKind::Reflected => 0.05,
            BranchKind::Refracted => 0.95,
            _ => 1.0,
        };
        s_design.set(ev.surface, ev.region, ev.kind, w);
    }

    fn measure_15(
        inner: usize,
        mut f: impl FnMut() -> TestResult,
    ) -> Result<(f64, f64, f64), Box<dyn std::error::Error>> {
        // Warmup
        f()?;
        let mut samples_ms = Vec::with_capacity(15);
        for _ in 0..15 {
            let t0 = Instant::now();
            for _ in 0..inner {
                f()?;
            }
            #[allow(clippy::cast_precision_loss)]
            samples_ms.push(t0.elapsed().as_secs_f64() * 1e3 / inner as f64);
        }
        samples_ms.sort_by(f64::total_cmp);
        Ok((samples_ms[7], samples_ms[0], samples_ms[14]))
    }

    let mut sink = 0.0_f64;
    let (s_med, s_min, s_max) = measure_15(200, || {
        sink += s_table.evaluate(&s_design)?.delivered;
        Ok(())
    })?;
    let s_stats = s_table.stats();
    println!(
        "M1C_SCALAR_40FACET build_ms={s_build_ms:.2} median_ms={s_med:.4} range=[{s_min:.4}..{s_max:.4}] raw_beams={} unique_monomials={} events={} cell_entries={}",
        s_stats.raw_detector_beams, s_stats.unique_monomials, s_stats.unique_events, s_stats.total_cell_entries
    );

    // --- B. Polarized re-weight speed on 40-facet array (1e-4) ---
    let p_cfg = BeamConfig::default().with_eyebox(f_base.eye).with_energy_cutoff(1e-4);
    let t_p_build = Instant::now();
    let p_table = BeamTracer::new(&f_base.scene, &p_cfg)?.trace_polarized_reweight(
        &f_launch,
        f_base.extent_x,
        f_base.extent_y,
        40,
        4,
    )?;
    let p_build_ms = t_p_build.elapsed().as_secs_f64() * 1e3;

    let new_thicks: Vec<f64> = (0..n_facets)
        .map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let t = k as f64 / (n_facets - 1) as f64;
            18.0 + 36.0 * t
        })
        .collect();
    let mut p_design = CoatingDesign::new();
    for (&fid, c) in f_base.facet_ids.iter().zip(make_sio2_coatings(&reg, &new_thicks)) {
        p_design.set(fid, None, c);
    }

    let (pj_med, pj_min, pj_max) = measure_15(50, || {
        sink += p_table
            .evaluate(&p_design, SourcePolarization::linear_s(), LAMBDA_NM)?
            .delivered;
        Ok(())
    })?;
    let (pu_med, pu_min, pu_max) = measure_15(50, || {
        sink += p_table
            .evaluate(&p_design, SourcePolarization::unpolarized(), LAMBDA_NM)?
            .delivered;
        Ok(())
    })?;
    let (pm_med, pm_min, pm_max) = measure_15(20, || {
        sink += p_table
            .evaluate_mueller(&p_design, SourcePolarization::unpolarized(), LAMBDA_NM)?
            .delivered;
        Ok(())
    })?;
    let (pn_med, pn_min, pn_max) = measure_15(20, || {
        sink += p_table
            .evaluate_without_prefix_cache(&p_design, SourcePolarization::linear_s(), LAMBDA_NM)?
            .delivered;
        Ok(())
    })?;

    let p_stats = p_table.stats();
    println!(
        "M1C_POLARIZED_40FACET_1E4 build_ms={p_build_ms:.2} jones={pj_med:.4}[{pj_min:.4}..{pj_max:.4}] unpol={pu_med:.4}[{pu_min:.4}..{pu_max:.4}] mueller={pm_med:.4}[{pm_min:.4}..{pm_max:.4}] nocache={pn_med:.4}[{pn_min:.4}..{pn_max:.4}] dedup_speedup={:.2}x mueller_ratio={:.2}x raw_beams={} total_events={} tree_nodes={} leaves={} cut_leaves={} queries={}",
        pn_med / pj_med,
        pm_med / pu_med,
        p_stats.raw_detector_beams,
        p_stats.total_path_events,
        p_stats.tree_nodes,
        p_stats.unique_leaves,
        p_stats.cut_leaves,
        p_stats.unique_queries,
    );

    // --- B2. Polarized re-weight speed on 40-facet array (1e-6) ---
    let p6_cfg = BeamConfig::default().with_eyebox(f_base.eye).with_energy_cutoff(1e-6);
    let t_p6_build = Instant::now();
    let p6_table = BeamTracer::new(&f_base.scene, &p6_cfg)?.trace_polarized_reweight(
        &f_launch,
        f_base.extent_x,
        f_base.extent_y,
        40,
        4,
    )?;
    let p6_build_ms = t_p6_build.elapsed().as_secs_f64() * 1e3;

    let (p6j_med, p6j_min, p6j_max) = measure_15(20, || {
        sink += p6_table
            .evaluate(&p_design, SourcePolarization::linear_s(), LAMBDA_NM)?
            .delivered;
        Ok(())
    })?;
    let (p6u_med, p6u_min, p6u_max) = measure_15(20, || {
        sink += p6_table
            .evaluate(&p_design, SourcePolarization::unpolarized(), LAMBDA_NM)?
            .delivered;
        Ok(())
    })?;
    let (p6m_med, p6m_min, p6m_max) = measure_15(10, || {
        sink += p6_table
            .evaluate_mueller(&p_design, SourcePolarization::unpolarized(), LAMBDA_NM)?
            .delivered;
        Ok(())
    })?;
    let (p6n_med, p6n_min, p6n_max) = measure_15(10, || {
        sink += p6_table
            .evaluate_without_prefix_cache(&p_design, SourcePolarization::linear_s(), LAMBDA_NM)?
            .delivered;
        Ok(())
    })?;

    let p6_stats = p6_table.stats();
    println!(
        "M1C_POLARIZED_40FACET_1E6 build_ms={p6_build_ms:.2} jones={p6j_med:.4}[{p6j_min:.4}..{p6j_max:.4}] unpol={p6u_med:.4}[{p6u_min:.4}..{p6u_max:.4}] mueller={p6m_med:.4}[{p6m_min:.4}..{p6m_max:.4}] nocache={p6n_med:.4}[{p6n_min:.4}..{p6n_max:.4}] dedup_speedup={:.2}x mueller_ratio={:.2}x raw_beams={} total_events={} tree_nodes={} leaves={} cut_leaves={} queries={}",
        p6n_med / p6j_med,
        p6m_med / p6u_med,
        p6_stats.raw_detector_beams,
        p6_stats.total_path_events,
        p6_stats.tree_nodes,
        p6_stats.unique_leaves,
        p6_stats.cut_leaves,
        p6_stats.unique_queries,
    );

    // --- C. Spectral polarized re-weight (16 and 64 EqualPower wavelengths) ---
    let spec_src = SpectralSource::new(vec![
        SpectralLine::new(460.0, 1.0, LineShape::Gaussian { fwhm_nm: 20.0 })?,
        SpectralLine::new(532.0, 1.0, LineShape::Gaussian { fwhm_nm: 25.0 })?,
        SpectralLine::new(625.0, 1.0, LineShape::Gaussian { fwhm_nm: 20.0 })?,
    ])?;
    let ccfg = ColourReportConfig::default();
    for &n_wl in &[16_usize, 64_usize] {
        let samples = spec_src.discrete_samples(DiscreteSpacing::EqualPower, SampleAllocation::Total(n_wl))?;
        let (sp_med, sp_min, sp_max) = measure_15(5, || {
            sink += p_table
                .evaluate_spectral(
                    &p_design,
                    SourcePolarization::linear_s(),
                    &samples,
                    Observer::Cie1931_2deg,
                    &ccfg,
                )?
                .delivered;
            Ok(())
        })?;
        println!(
            "M1C_SPECTRAL_40FACET n_wl={n_wl} median_ms={sp_med:.4} range=[{sp_min:.4}..{sp_max:.4}] sink={sink:.3}"
        );
    }

    Ok(())
}

#[test]
#[ignore = "release A/B benchmark; run one sample per process"]
fn reweight_incidence_perf() -> TestResult {
    let reg = coating_registry();
    let cascade = build_cascade_scene(
        (0..40)
            .map(|_| Arc::new(IdealCoating::splitter(0.08)) as Arc<dyn Coating>)
            .collect(),
        n_glass(1.5),
    )?;
    let eight = build_facet_scene(
        (0..8)
            .map(|_| Arc::new(IdealCoating::splitter(0.05)) as Arc<dyn Coating>)
            .collect(),
        10.0,
        -2.0,
    )?;
    let forty = build_facet_scene(
        make_sio2_coatings(
            &reg,
            &(0..40).map(|k| 20.0 + 30.0 * f64::from(k) / 39.0).collect::<Vec<_>>(),
        ),
        32.0,
        -20.0,
    )?;
    let wavelengths = [(460.0, 0.3), (LAMBDA_NM, 0.5), (625.0, 0.2)];
    let colour = ColourReportConfig::default();
    let mut coating = CoatingDesign::new();
    for &id in &forty.facet_ids {
        coating.set(id, None, Arc::new(IdealCoating::splitter(0.12)));
    }
    let fixtures = [
        (
            "cascade",
            &cascade.scene,
            cascade.eye,
            cascade.extent_x,
            cascade.extent_y,
            cascade_launch()?,
            &cascade.mirror_ids,
        ),
        (
            "facet8",
            &eight.scene,
            eight.eye,
            eight.extent_x,
            eight.extent_y,
            facet_launch(&eight)?,
            &eight.facet_ids,
        ),
        (
            "facet40",
            &forty.scene,
            forty.eye,
            forty.extent_x,
            forty.extent_y,
            facet_launch(&forty)?,
            &forty.facet_ids,
        ),
    ];
    for (name, scene, eye, x, y, launch, ids) in fixtures {
        let design_for = |table: &taffeta_waveguide::ScalarReweightTable| {
            let mut design = ScalarDesign::new();
            for &event in table.events() {
                if ids.contains(&event.surface) {
                    let weight = match event.kind {
                        BranchKind::Reflected => 0.12,
                        BranchKind::Refracted => 0.88,
                        _ => continue,
                    };
                    design = design.with_weight(event, weight);
                }
            }
            design
        };
        let coating = if name == "facet40" {
            &coating
        } else {
            &CoatingDesign::new()
        };
        for merge in [MergePolicy::None, MergePolicy::Signature] {
            let prefix = format!("{name}.{merge:?}");
            let cfg = BeamConfig::default()
                .with_eyebox(eye)
                .with_merge(merge)
                .with_max_depth(14)
                .with_energy_cutoff(0.0);
            let tracer = BeamTracer::new(scene, &cfg)?;
            let build = || tracer.trace_scalar_reweight(&launch, x, y, 40, 4);
            let scalar_trace = || tracer.trace_field(&launch);
            let table = build()?;
            let beams = scalar_trace()?;
            let scalar = design_for(&table);
            let scalar_build = perf_sample(build, 32)?;
            let scalar_eval = perf_sample(|| table.evaluate(&scalar), 2048)?;
            let trace = perf_sample(scalar_trace, 32)?;
            let pack = perf_sample(
                || taffeta_waveguide::ScalarReweightTable::from_beam_result(&beams, x, y, 40, 4),
                256,
            )?;
            let stats = table.stats();
            println!(
                "PERF {prefix}.scalar {scalar_build:.4} {scalar_eval:.4} {} {} {trace:.4} {pack:.4}",
                stats.total_cell_entries,
                std::mem::size_of_val(&table)
            );
            let scalar_spectral_build = || {
                wavelengths
                    .map(|(wavelength, _)| {
                        let mut monochromatic = launch.clone();
                        monochromatic.wavelength_nm = wavelength;
                        tracer.trace_scalar_reweight(&monochromatic, x, y, 40, 4)
                    })
                    .into_iter()
                    .collect::<Result<Vec<_>, _>>()
            };
            let scalar_spectral = scalar_spectral_build()?;
            let build_us = perf_sample(scalar_spectral_build, 32)?;
            let designs: Vec<_> = scalar_spectral.iter().map(design_for).collect();
            let eval_us = perf_sample(
                || {
                    scalar_spectral.iter().zip(wavelengths).zip(&designs).try_fold(
                        0.0,
                        |sum, ((table, (_, weight)), design)| {
                            table.evaluate(design).map(|result| sum + weight * result.delivered)
                        },
                    )
                },
                512,
            )?;
            let entries: usize = scalar_spectral
                .iter()
                .map(|table| table.stats().total_cell_entries)
                .sum();
            println!(
                "PERF {prefix}.scalar_spectral {build_us:.4} {eval_us:.4} {entries} {}",
                std::mem::size_of_val(scalar_spectral.as_slice())
            );
            let polar_build = || tracer.trace_polarized_reweight(&launch, x, y, 40, 4);
            let polar = polar_build()?;
            let polar_eval = || polar.evaluate(coating, SourcePolarization::linear_s(), LAMBDA_NM);
            let build_us = perf_sample(polar_build, 32)?;
            let eval_us = perf_sample(polar_eval, 512)?;
            println!(
                "PERF {prefix}.polar {build_us:.4} {eval_us:.4} {} {}",
                polar.stats().total_cell_entries,
                std::mem::size_of_val(&polar)
            );
            let spectral_build = || tracer.trace_polarized_reweight_spectral(&launch, &wavelengths, x, y, 40, 4);
            let spectral = spectral_build()?;
            assert!(!spectral.traced_per_wavelength());
            let spectral_eval =
                || spectral.evaluate(coating, SourcePolarization::linear_s(), Observer::Cie1931_2deg, &colour);
            let build_us = perf_sample(spectral_build, 32)?;
            let eval_us = perf_sample(spectral_eval, 128)?;
            println!(
                "PERF {prefix}.spectral {build_us:.4} {eval_us:.4} {} {}",
                polar.stats().total_cell_entries,
                std::mem::size_of_val(&spectral)
                    + std::mem::size_of_val(&polar)
                    + std::mem::size_of_val(spectral.samples())
            );
        }
    }
    incidence_perf_trace(&forty)?;
    Ok(())
}

fn perf_sample<T, E>(mut run: impl FnMut() -> Result<T, E>, repeats: u32) -> Result<f64, E> {
    std::hint::black_box(run()?);
    let start = Instant::now();
    for _ in 0..repeats {
        std::hint::black_box(run()?);
    }
    Ok(start.elapsed().as_secs_f64() * 1e6 / f64::from(repeats))
}

/// Deposit rows only, so a sample takes seconds rather than the whole harness.
#[test]
#[ignore = "release A/B benchmark; run one sample per process"]
fn stokes_deposit_perf() -> TestResult {
    let coatings = make_sio2_coatings(
        &coating_registry(),
        &(0..40).map(|k| 20.0 + 30.0 * f64::from(k) / 39.0).collect::<Vec<_>>(),
    );
    let forty = build_facet_scene(coatings, 32.0, -20.0)?;
    polygon_deposit_perf(&forty)?;
    point_deposit_perf(&forty)
}

/// Bit-exact incident directions, in first-seen order.
fn distinct_directions(directions: impl Iterator<Item = Vec3>) -> usize {
    let mut seen: Vec<[u64; 3]> = Vec::new();
    for d in directions {
        let key = [d.x.to_bits(), d.y.to_bits(), d.z.to_bits()];
        if !seen.contains(&key) {
            seen.push(key);
        }
    }
    seen.len()
}

fn polygon_deposit_perf(fixture: &FacetScene) -> TestResult {
    use taffeta_waveguide::{CoherenceDetector, CoherenceMode};

    let launch = facet_launch(fixture)?.with_jones(JonesVector::linear_horizontal());
    let cfg = BeamConfig::default()
        .with_eyebox(fixture.eye)
        .with_merge(MergePolicy::None)
        .with_max_depth(14)
        .with_energy_cutoff(0.0)
        .with_polarized(true);
    let trace = BeamTracer::new(&fixture.scene, &cfg)?.trace_field_with_phase(&launch)?;
    let mut detector = CoherenceDetector::new(
        fixture.eye,
        40,
        4,
        fixture.extent_x,
        fixture.extent_y,
        CoherenceMode::Incoherent,
    )?;
    let deposit = perf_sample(|| detector.accumulate(&fixture.scene, &trace, 0, 0), 2048)?;
    let beams = &trace.result().detector_beams;
    let energy = perf_sample(
        || Ok::<_, taffeta_waveguide::Error>(cell_map(beams, fixture.extent_x, fixture.extent_y, 40, 4)),
        2048,
    )?;
    println!(
        "PERF facet40.polygon {deposit:.4} energy_only {energy:.4} beams {} directions {}",
        beams.len(),
        distinct_directions(trace.detector_beams().map(|(_, phase)| phase.incident_direction()))
    );
    Ok(())
}

fn incidence_perf_trace(fixture: &FacetScene) -> TestResult {
    let launch = facet_launch(fixture)?.with_jones(JonesVector::linear_horizontal());
    let cfg = BeamConfig::default()
        .with_eyebox(fixture.eye)
        .with_merge(MergePolicy::None)
        .with_max_depth(14)
        .with_energy_cutoff(0.0);
    for polarized in [false, true] {
        let cfg = cfg.clone().with_polarized(polarized);
        let tracer = BeamTracer::new(&fixture.scene, &cfg)?;
        let time = perf_sample(|| tracer.trace_field(&launch), 64)?;
        println!("PERF facet40.beam.{polarized} {time:.4}");
    }
    polygon_deposit_perf(fixture)?;
    point_deposit_perf(fixture)
}

fn point_deposit_perf(fixture: &FacetScene) -> TestResult {
    use taffeta_core::Ray;
    use taffeta_waveguide::{Eyebox, TraceConfig, Tracer};

    let point_cfg = TraceConfig::deterministic().with_max_depth(60).with_energy_cutoff(1e-6);
    let tracer = Tracer::new(&fixture.scene, &point_cfg);
    let ray = Ray::new(
        Vec3::new(-fixture.half_width, 0.0, 0.75) - fixture.input_dir * 0.5,
        fixture.input_dir,
        LAMBDA_NM,
        1.0,
    )?;
    let state = JonesVector::linear_horizontal();
    let scalar_trace = || tracer.trace_one(&ray, 23);
    let polarized_trace = || tracer.trace_one_polarized(&ray, &state, 23);
    let scalar = scalar_trace()?;
    let polarized = polarized_trace()?.trace;
    for (stokes, result) in [(false, &scalar), (true, &polarized)] {
        assert!(!result.detector_hits.is_empty());
        let eye = Eyebox::new(fixture.eye, 40, 4, fixture.extent_x, fixture.extent_y, 1, 1)?;
        let mut eye = if stokes { eye.with_stokes() } else { eye };
        let deposit = perf_sample(|| eye.accumulate(&fixture.scene, result, 0, 0), 1024)?;
        let trace = if stokes {
            perf_sample(polarized_trace, 64)?
        } else {
            perf_sample(scalar_trace, 64)?
        };
        println!(
            "PERF facet40.point.{stokes} {trace:.4} {deposit:.4} {} directions {}",
            result.detector_hits.len(),
            distinct_directions(result.detector_hits.iter().map(|hit| hit.direction))
        );
    }
    Ok(())
}
