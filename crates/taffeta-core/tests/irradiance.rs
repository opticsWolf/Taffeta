//! Synthetic (optics-free) tests for `taffeta_core::irradiance`.

use std::f64::consts::{PI, TAU};

use taffeta_core::irradiance::{Binning, Estimator, MapGrid, RaySample, RayTubes, SubBin, TubeMesh};
use taffeta_core::{Result, Vec2};

/// Generates source points for a rectangular grid over `[-half, half]²`,
/// matching `PupilPattern::Rectangular` (row-major, `j` outer, `i` inner).
fn rect_points(nx: usize, ny: usize, half: f64) -> Vec<Vec2> {
    let mut pts = Vec::with_capacity(nx * ny);
    for j in 0..ny {
        let y = -half + 2.0 * half * j as f64 / (ny - 1) as f64;
        for i in 0..nx {
            let x = -half + 2.0 * half * i as f64 / (nx - 1) as f64;
            pts.push(Vec2::new(x, y));
        }
    }
    pts
}

/// Generates source points for a hexapolar grid of radius `radius`, matching
/// `PupilPattern::Hexapolar`.
fn hex_points(rings: usize, radius: f64) -> Vec<Vec2> {
    let mut pts = Vec::with_capacity(1 + 3 * rings * (rings + 1));
    pts.push(Vec2::zeros());
    for r in 1..=rings {
        let rad = radius * r as f64 / rings as f64;
        let count = 6 * r;
        let offset = if r % 2 == 0 { PI / count as f64 } else { 0.0 };
        for k in 0..count {
            let angle = offset + TAU * k as f64 / count as f64;
            pts.push(Vec2::new(rad * angle.cos(), rad * angle.sin()));
        }
    }
    pts
}

/// Builds uniform-irradiance samples (`I_src` in energy/mm²) mapped by `map_hit`.
fn uniform_samples(
    source_pts: &[Vec2],
    mesh: &TubeMesh,
    i_src: f64,
    map_hit: impl Fn(Vec2) -> Option<Vec2>,
) -> Vec<RaySample> {
    let a_src = mesh.source_areas(source_pts);
    source_pts
        .iter()
        .zip(a_src)
        .map(|(&src, area)| RaySample {
            source: src,
            hit: map_hit(src),
            energy: i_src * area,
            sheet: 0,
        })
        .collect()
}

#[test]
fn hexapolar_mesh_tiles_outer_polygon_without_gaps_or_flips() {
    for rings in 1..=8 {
        let pts = hex_points(rings, 2.0);
        let mesh = TubeMesh::hexapolar(rings);
        assert_eq!(mesh.n_vertices(), pts.len());
        assert_eq!(mesh.triangles().len(), 6 * rings * rings);

        let mut total_area = 0.0;
        for &[a, b, c] in mesh.triangles() {
            let pa = pts[a as usize];
            let pb = pts[b as usize];
            let pc = pts[c as usize];
            let s = 0.5 * ((pb.x - pa.x) * (pc.y - pa.y) - (pb.y - pa.y) * (pc.x - pa.x));
            assert!(s > 0.0, "rings={rings}: triangle [{a},{b},{c}] is not CCW: {s}");
            total_area += s;
        }
        let n_outer = (6 * rings) as f64;
        let expected_area = 0.5 * n_outer * 4.0 * (TAU / n_outer).sin();
        assert!(
            (total_area - expected_area).abs() < 1e-12 * expected_area,
            "rings={rings}: got {total_area}, expected {expected_area}"
        );
    }
}

#[test]
fn identity_and_uniform_scaling_rectangular_and_hexapolar() -> Result<()> {
    let i_src = 3.5;
    let est: &dyn Estimator = &RayTubes::new();

    // 1. Rectangular grid: identity and x -> 2x.
    let rect_pts = rect_points(11, 11, 5.0);
    let rect_mesh = TubeMesh::rectangular(11, 11);

    // Identity
    let id_samples = uniform_samples(&rect_pts, &rect_mesh, i_src, Some);
    let id_grid = MapGrid::new((-8.0, 8.0), (-8.0, 8.0), 32, 32)?;
    let id_map = est.estimate(&id_grid, &id_samples, Some(&rect_mesh))?;
    assert!(!id_map.folds.warn);
    let rel_err = (id_map.energy() - id_map.energy_report.hit_energy).abs() / id_map.energy_report.hit_energy;
    assert!(rel_err < 1e-12, "rect identity energy closure: {rel_err:.3e}");
    assert_eq!(id_map.energy_report.outside_energy, 0.0);
    assert_eq!(id_map.energy_report.unmeshed_rays, 0);

    // Scaling x -> 2x: irradiance must be i_src / 4 at every cell centre inside [-10, 10]².
    let scale_samples = uniform_samples(&rect_pts, &rect_mesh, i_src, |p| Some(p * 2.0));
    let scale_grid = MapGrid::new((-15.0, 15.0), (-15.0, 15.0), 60, 60)?;
    let scale_map = est.estimate(&scale_grid, &scale_samples, Some(&rect_mesh))?;
    assert!(!scale_map.folds.warn);
    let expected = i_src * 0.25;
    let mut checked = 0;
    for iy in 0..scale_grid.ny {
        for ix in 0..scale_grid.nx {
            let c = scale_grid.cell_center(ix, iy);
            if c.x.abs() < 10.0 && c.y.abs() < 10.0 {
                let v = scale_map.get(ix, iy).unwrap_or(f64::NAN);
                assert!(
                    (v - expected).abs() < 1e-12 * expected,
                    "rect scale cell ({ix},{iy}) at ({:.3},{:.3}): got {v}, expected {expected}",
                    c.x,
                    c.y
                );
                checked += 1;
            }
        }
    }
    assert!(checked > 100);
    let rel_err = (scale_map.energy() - scale_map.energy_report.hit_energy).abs() / scale_map.energy_report.hit_energy;
    assert!(rel_err < 1e-12, "rect 2x energy closure: {rel_err:.3e}");

    // 2. Hexapolar grid: x -> 2x.
    let hex_pts = hex_points(8, 5.0);
    let hex_mesh = TubeMesh::hexapolar(8);
    let hex_samples = uniform_samples(&hex_pts, &hex_mesh, i_src, |p| Some(p * 2.0));
    let hex_map = est.estimate(&scale_grid, &hex_samples, Some(&hex_mesh))?;
    assert!(!hex_map.folds.warn);
    let mut hex_checked = 0;
    for iy in 0..scale_grid.ny {
        for ix in 0..scale_grid.nx {
            let c = scale_grid.cell_center(ix, iy);
            if c.norm() < 9.5 {
                let v = hex_map.get(ix, iy).unwrap_or(f64::NAN);
                assert!(
                    (v - expected).abs() < 1e-12 * expected,
                    "hex scale cell ({ix},{iy}) at ({:.3},{:.3}): got {v}, expected {expected}",
                    c.x,
                    c.y
                );
                hex_checked += 1;
            }
        }
    }
    assert!(hex_checked > 100);
    let rel_err = (hex_map.energy() - hex_map.energy_report.hit_energy).abs() / hex_map.energy_report.hit_energy;
    assert!(rel_err < 1e-12, "hex 2x energy closure: {rel_err:.3e}");
    Ok(())
}

#[test]
fn bore_stays_dark_inside_and_closes_energy() -> Result<()> {
    // 1 mm spacing over [-10, 10]², bore radius 3.5 mm.
    let pts = rect_points(21, 21, 10.0);
    let mesh = TubeMesh::rectangular(21, 21);
    let bore_r = 3.5;
    let i_src = 2.0;
    let samples = uniform_samples(&pts, &mesh, i_src, |p| if p.norm() < bore_r { None } else { Some(p) });

    let grid = MapGrid::new((-12.0, 12.0), (-12.0, 12.0), 48, 48)?;
    let map = RayTubes::new().estimate(&grid, &samples, Some(&mesh))?;

    // Inside the bore beyond the 0.5 mm half-tube margin (r < 2.5 mm), every
    // cell centre must be identically zero.
    let mut dark_cells = 0;
    for iy in 0..grid.ny {
        for ix in 0..grid.nx {
            let c = grid.cell_center(ix, iy);
            if c.norm() < 2.5 {
                assert_eq!(
                    map.get(ix, iy).unwrap_or(f64::NAN),
                    0.0,
                    "bore cell ({ix},{iy}) at ({:.2},{:.2}) should be dark",
                    c.x,
                    c.y
                );
                dark_cells += 1;
            }
        }
    }
    assert!(dark_cells > 20);

    // Outside the bore (r > 5.0 and inside [-9, 9]²), irradiance equals i_src.
    for iy in 0..grid.ny {
        for ix in 0..grid.nx {
            let c = grid.cell_center(ix, iy);
            if c.norm() > 5.0 && c.x.abs() < 9.0 && c.y.abs() < 9.0 {
                assert!((map.get(ix, iy).unwrap_or(f64::NAN) - i_src).abs() < 1e-12);
            }
        }
    }

    // Energy report closes tightly (only small concave-corner mitre difference).
    let rel_err = (map.energy() - map.energy_report.hit_energy).abs() / map.energy_report.hit_energy;
    assert!(rel_err < 0.01, "bore energy closure error too large: {rel_err:.4}");
    assert_eq!(map.energy_report.unmeshed_rays, 0);
    Ok(())
}

#[test]
fn isolated_torn_ray_is_reported_as_unmeshed() -> Result<()> {
    let pts = rect_points(5, 5, 2.0);
    let mesh = TubeMesh::rectangular(5, 5);
    let a_src = mesh.source_areas(&pts);
    // Only the centre ray (index 12) hits; all neighbours miss -> all its tubes tear.
    let samples: Vec<RaySample> = pts
        .iter()
        .enumerate()
        .map(|(i, &src)| RaySample {
            source: src,
            hit: if i == 12 { Some(src) } else { None },
            energy: a_src[i],
            sheet: 0,
        })
        .collect();

    let grid = MapGrid::new((-3.0, 3.0), (-3.0, 3.0), 10, 10)?;
    let map = RayTubes::new().estimate(&grid, &samples, Some(&mesh))?;

    assert_eq!(map.energy_report.unmeshed_rays, 1);
    assert!((map.energy_report.unmeshed_energy - a_src[12]).abs() < 1e-15);
    assert!((map.energy_report.hit_energy - a_src[12]).abs() < 1e-15);
    assert_eq!(map.energy(), 0.0);
    assert!(map.values.iter().all(|&v| v == 0.0));
    Ok(())
}

#[test]
fn cubic_fold_is_detected_and_closes_energy() -> Result<()> {
    // Map (x, y) -> (x - x^3 / 48, y) over |x| <= 6 mm, |y| <= 3 mm.
    // Jacobian dx'/dx = 1 - x^2 / 16 vanishes at |x| = 4 mm (x' = ±8/3 ≈ ±2.67 mm).
    let nx = 49;
    let ny = 13;
    let mut pts = Vec::with_capacity(nx * ny);
    for j in 0..ny {
        let y = -3.0 + 6.0 * j as f64 / (ny - 1) as f64;
        for i in 0..nx {
            let x = -6.0 + 12.0 * i as f64 / (nx - 1) as f64;
            pts.push(Vec2::new(x, y));
        }
    }
    let mesh = TubeMesh::rectangular(nx, ny);
    let samples = uniform_samples(&pts, &mesh, 1.0, |p| Some(Vec2::new(p.x - p.x.powi(3) / 48.0, p.y)));

    let grid = MapGrid::new((-5.0, 5.0), (-5.0, 5.0), 50, 20)?;
    let map = RayTubes::new().estimate(&grid, &samples, Some(&mesh))?;

    assert!(map.folds.warn, "cubic fold must set folds.warn");
    assert!(map.folds.flipped_tubes > 0);
    assert!(map.folds.flipped_energy > 0.0);
    assert!(
        map.warnings.iter().any(|w| w.contains("fold") || w.contains("caustic")),
        "expected caustic warning, got {:?}",
        map.warnings
    );

    // Energy still closes closely despite the caustic.
    let rel_err = (map.energy() - map.energy_report.hit_energy).abs() / map.energy_report.hit_energy;
    assert!(rel_err < 0.02, "cubic fold energy closure: {rel_err:.4}");
    Ok(())
}

#[test]
fn whole_sheet_flip_does_not_warn() -> Result<()> {
    let pts = rect_points(9, 9, 4.0);
    let mesh = TubeMesh::rectangular(9, 9);
    let samples = uniform_samples(&pts, &mesh, 1.5, |p| Some(Vec2::new(-p.x, p.y)));

    let grid = MapGrid::new((-6.0, 6.0), (-6.0, 6.0), 24, 24)?;
    let map = RayTubes::new().estimate(&grid, &samples, Some(&mesh))?;

    assert!(!map.folds.warn, "whole-sheet flip must not warn");
    assert_eq!(map.folds.flipped_tubes, 0);
    assert_eq!(map.folds.flipped_energy, 0.0);
    let rel_err = (map.energy() - map.energy_report.hit_energy).abs() / map.energy_report.hit_energy;
    assert!(rel_err < 1e-12, "flipped sheet energy closure: {rel_err:.3e}");
    Ok(())
}

#[test]
fn two_sheets_mesh_independently_and_add_without_bridging() -> Result<()> {
    // Two disjoint 5×5 subgrids placed side-by-side in one mesh, assigned
    // sheet 1 (left) and sheet 2 (right), both mapped onto the same detector
    // square [-2, 2]² so their irradiances add.
    let left_pts = rect_points(5, 5, 2.0);
    let right_pts = rect_points(5, 5, 2.0);
    let n_half = left_pts.len();
    let mut all_pts = Vec::with_capacity(2 * n_half);
    all_pts.extend(left_pts.iter().map(|p| Vec2::new(p.x - 10.0, p.y)));
    all_pts.extend(right_pts.iter().map(|p| Vec2::new(p.x + 10.0, p.y)));

    let sub = TubeMesh::rectangular(5, 5);
    let mut tris = Vec::new();
    tris.extend_from_slice(sub.triangles());
    #[allow(clippy::cast_possible_truncation)]
    let offset = n_half as u32;
    for &[a, b, c] in sub.triangles() {
        tris.push([a + offset, b + offset, c + offset]);
    }
    // Add a bridging triangle spanning sheet 1 and sheet 2; it must NOT be drawn.
    tris.push([4, offset, offset + 5]);

    let mesh = TubeMesh::from_triangles(all_pts.len(), tris)?;
    let a_src = mesh.source_areas(&all_pts);

    let mut samples = Vec::with_capacity(all_pts.len());
    for i in 0..n_half {
        samples.push(RaySample {
            source: all_pts[i],
            hit: Some(left_pts[i]),
            energy: 2.0 * a_src[i],
            sheet: 1,
        });
    }
    for i in 0..n_half {
        samples.push(RaySample {
            source: all_pts[n_half + i],
            hit: Some(right_pts[i]),
            energy: 3.0 * a_src[n_half + i],
            sheet: 2,
        });
    }

    // Overlapping sheets add: interior irradiance = 2.0 + 3.0 = 5.0.
    let grid = MapGrid::new((-4.0, 4.0), (-4.0, 4.0), 16, 16)?;
    let map = RayTubes::new().estimate(&grid, &samples, Some(&mesh))?;
    let center_val = map.get(8, 8).unwrap_or(f64::NAN);
    assert!(
        (center_val - 5.0).abs() < 1e-12,
        "overlapping sheets should add to 5.0, got {center_val}"
    );

    // Separated sheets: put sheet 1 at x in [-12, -8] and sheet 2 at x in [8, 12];
    // the bridging triangle must NOT bridge the gap at x = 0.
    for i in 0..n_half {
        samples[i].hit = Some(all_pts[i]);
        samples[n_half + i].hit = Some(all_pts[n_half + i]);
    }
    let wide_grid = MapGrid::new((-15.0, 15.0), (-5.0, 5.0), 60, 20)?;
    let sep_map = RayTubes::new().estimate(&wide_grid, &samples, Some(&mesh))?;
    for iy in 0..wide_grid.ny {
        for ix in 0..wide_grid.nx {
            let c = wide_grid.cell_center(ix, iy);
            if c.x.abs() < 5.0 {
                assert_eq!(
                    sep_map.get(ix, iy).unwrap_or(f64::NAN),
                    0.0,
                    "bridge triangle leaked light at ({:.2},{:.2})",
                    c.x,
                    c.y
                );
            }
        }
    }
    Ok(())
}

#[test]
fn ray_tubes_requires_mesh_and_binning_ignores_it() -> Result<()> {
    let grid = MapGrid::new((-2.0, 2.0), (-2.0, 2.0), 4, 4)?;
    let samples = vec![RaySample {
        source: Vec2::zeros(),
        hit: Some(Vec2::zeros()),
        energy: 1.0,
        sheet: 0,
    }];
    assert!(RayTubes::new().estimate(&grid, &samples, None).is_err());

    let bin_map = Binning::new(SubBin::CloudInCell).estimate(&grid, &samples, None)?;
    assert!((bin_map.energy() - 1.0).abs() < 1e-15);
    assert_eq!(bin_map.energy_report.outside_energy, 0.0);
    Ok(())
}

#[test]
fn off_grid_tubes_are_booked_as_outside_energy() -> Result<()> {
    let pts = rect_points(9, 9, 4.0);
    let mesh = TubeMesh::rectangular(9, 9);
    let samples = uniform_samples(&pts, &mesh, 1.0, Some);

    // Grid only covers the positive quadrant [0, 6] × [0, 6]: 1/4 of the beam
    // is inside the grid, 3/4 is outside.
    let grid = MapGrid::new((0.0, 6.0), (0.0, 6.0), 12, 12)?;
    let map = RayTubes::new().estimate(&grid, &samples, Some(&mesh))?;

    let total = map.energy() + map.energy_report.outside_energy;
    let rel_err = (total - map.energy_report.hit_energy).abs() / map.energy_report.hit_energy;
    assert!(rel_err < 1e-12, "in + out must equal hit_energy: {rel_err:.3e}");
    assert!(
        (map.energy() / map.energy_report.hit_energy - 0.25).abs() < 1e-12,
        "expected 1/4 in-grid, got {}",
        map.energy() / map.energy_report.hit_energy
    );
    Ok(())
}
