//! Sub-bin deposition of eyebox hits: cloud-in-cell spreading.
//!
//! A hit normally lands in the one cell that contains it, which is exact for a
//! dense map and under-resolves a sparse one: a cell either holds a whole ray
//! or nothing. Spreading the hit over the cells whose corners surround it, by
//! its position within its cell, keeps the total weight and flattens the noise.
//! These tests pin both halves of that statement: the weight is conserved, and
//! a sparse uniform source really does come out flatter.

mod support;

use core::result::Result as CoreResult;

use std::sync::Arc;

use taffeta_core::geometry::Conic;
use taffeta_core::interaction::Absorbing;
use taffeta_core::material::Constant;
use taffeta_core::{Aperture, Frame, Material, Ray, Surface, Vec3};
use taffeta_waveguide::{
    Eyebox, PupilGrid, SceneSurface, SourceGrid, SubBin, TraceConfig, TraceResult, Tracer, Uniformity,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// Detector plane at z = 10 mm.
const DETECTOR_Z: f64 = 10.0;
/// Half extent of the test eyebox, mm.
const HALF: f64 = 2.0;
/// Cells per axis.
const BINS: usize = 4;

fn air() -> Arc<dyn Material> {
    Arc::new(Constant::real("air", 1.0))
}

/// A scene with one absorbing detector plane.
fn detector_scene() -> CoreResult<(taffeta_waveguide::Scene, usize), taffeta_waveguide::Error> {
    let mut scene = taffeta_waveguide::Scene::new();
    let detector = scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, DETECTOR_Z))?)
                .with_aperture(Aperture::rectangular(50.0, 50.0)),
            air(),
            air(),
        )
        .detector()
        .named("detector"),
    );
    Ok((scene, detector))
}

/// Traces one on-axis ray launched at `(x, y)`.
fn trace_at(scene: &taffeta_waveguide::Scene, x: f64, y: f64) -> CoreResult<TraceResult, taffeta_waveguide::Error> {
    let ray = Ray::new(Vec3::new(x, y, 0.0), Vec3::z(), 532.0, 1.0)?;
    Tracer::new(scene, &TraceConfig::deterministic()).trace_one(&ray, 1)
}

/// An eyebox over ±2 mm in 4 cells, with the given deposition.
fn eyebox(detector: usize, mode: SubBin) -> CoreResult<Eyebox, taffeta_waveguide::Error> {
    Ok(Eyebox::new(detector, BINS, BINS, (-HALF, HALF), (-HALF, HALF), 1, 1)?.with_sub_bin(mode))
}

/// A 5 × 5 grid of unit rays on the cell corners of the ±2 mm eyebox — the
/// worst case for a nearest-cell deposition, because every hit sits on the
/// boundary of four cells.
fn corner_grid(
    scene: &taffeta_waveguide::Scene,
    mode: SubBin,
    detector: usize,
) -> CoreResult<Eyebox, Box<dyn std::error::Error>> {
    let mut accumulator = eyebox(detector, mode)?;
    for ix in -2..=2 {
        for iy in -2..=2 {
            #[allow(clippy::cast_precision_loss)]
            let (x, y) = (f64::from(ix), f64::from(iy));
            let traced = trace_at(scene, x, y)?;
            accumulator.accumulate(scene, &traced, 0, 0)?;
        }
    }
    Ok(accumulator)
}

#[test]
fn spreading_conserves_the_whole_weight_of_a_sparse_source() -> TestResult {
    let (scene, detector) = detector_scene()?;
    let nearest = corner_grid(&scene, SubBin::Nearest, detector)?;
    let spread = corner_grid(&scene, SubBin::CloudInCell, detector)?;

    let total = |eyebox: &Eyebox| -> f64 { eyebox.map(0, 0).map(|m| m.iter().sum()).unwrap_or(f64::NAN) };
    let expected = 25.0;
    assert!(
        (total(&nearest) - expected).abs() < 1e-12,
        "nearest {}",
        total(&nearest)
    );
    assert!((total(&spread) - expected).abs() < 1e-12, "spread {}", total(&spread));
    // Same delivered energy and same efficiency: only the distribution moves.
    assert!((spread.delivered(0, 0)? - nearest.delivered(0, 0)?).abs() < 1e-12);
    assert!((spread.efficiency(0, 0)? - 1.0).abs() < 1e-12);
    assert!(spread.outside().abs() < 1e-12);
    Ok(())
}

#[test]
fn spreading_flattens_a_sparse_uniform_source() -> TestResult {
    let (scene, detector) = detector_scene()?;
    let nearest = corner_grid(&scene, SubBin::Nearest, detector)?;
    let spread = corner_grid(&scene, SubBin::CloudInCell, detector)?;

    // The same uniform source, twice: nearest-cell deposition puts 1, 1, 1 or 4
    // rays in a cell, cloud-in-cell gives every cell a share.
    let point_map = nearest.map(0, 0)?;
    let spread_map = spread.map(0, 0)?;
    assert_eq!(point_map.len(), BINS * BINS);
    assert_eq!(spread_map.len(), BINS * BINS);
    let point_min = point_map.iter().copied().fold(f64::INFINITY, f64::min);
    let point_max = point_map.iter().copied().fold(0.0_f64, f64::max);
    let spread_min = spread_map.iter().copied().fold(f64::INFINITY, f64::min);
    let spread_max = spread_map.iter().copied().fold(0.0_f64, f64::max);
    assert!(
        spread_min / spread_max > 1.2 * (point_min / point_max),
        "spread {} against nearest {}: {spread_map:?} / {point_map:?}",
        spread_min / spread_max,
        point_min / point_max
    );
    let flat = Uniformity::of(spread_map, BINS, BINS);
    let pointed = Uniformity::of(point_map, BINS, BINS);
    assert!(
        flat.min_over_max > pointed.min_over_max + 0.1,
        "uniformity {} against {}",
        flat.min_over_max,
        pointed.min_over_max
    );
    assert_eq!(flat.occupied, BINS * BINS);
    Ok(())
}

#[test]
fn spreading_does_not_move_the_delivered_energy_of_a_real_waveguide() -> TestResult {
    // A 9 × 9 pupil on the 1-D expansion fixture: the delivered series and the
    // efficiency are properties of the optics, not of the deposition.
    let (plate, detector) = support::expansion_plate(support::table(vec![(-1, 0.3)]))?;
    let grid = SourceGrid::new(Vec3::new(support::IN_X, 0.0, -5.0), Vec3::z(), vec![support::LAMBDA_NM])?
        .with_pupil(PupilGrid::square(0.3, 0.3, 3, 3)?)?;
    let rays = grid.rays()?;
    let results = Tracer::new(&plate.scene, &TraceConfig::deterministic())
        .trace(&rays.iter().map(|r| r.ray).collect::<Vec<_>>())?;

    let mut nearest = Eyebox::new(detector, 20, 5, (0.0, 14.0), (-3.0, 3.0), 1, 1)?;
    let mut spread = Eyebox::new(detector, 20, 5, (0.0, 14.0), (-3.0, 3.0), 1, 1)?.with_sub_bin_spreading();
    nearest.accumulate_batch(&plate.scene, &rays, &results)?;
    spread.accumulate_batch(&plate.scene, &rays, &results)?;

    assert!((nearest.efficiency(0, 0)? - spread.efficiency(0, 0)?).abs() < 1e-15);
    assert!((nearest.outside() - spread.outside()).abs() < 1e-12);
    let point_total: f64 = nearest.map(0, 0)?.iter().sum();
    let spread_total: f64 = spread.map(0, 0)?.iter().sum();
    assert!((point_total - spread_total).abs() < 1e-12);
    // The pupil spreads the four out-coupled beams over more cells than the
    // beams themselves occupy, and spreading touches at least as many; the
    // point of the test is that none of that changes what was delivered.
    assert!(spread.uniformity(0, 0)?.occupied >= nearest.uniformity(0, 0)?.occupied);
    Ok(())
}
