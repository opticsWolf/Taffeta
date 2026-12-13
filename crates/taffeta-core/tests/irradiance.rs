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

#[test]
fn gaussian_beam_peak_bound_uncertainty_closure_and_convergence_slopes() -> Result<()> {
    // Analytic Gaussian: σ = 2 mm, peak I0 = 1.0 at (1 mm, 0 mm).
    let sigma = 2.0_f64;
    let peak_pos = Vec2::new(1.0, 0.0);
    let gaussian = |p: Vec2| -> f64 {
        let d = p - peak_pos;
        (-0.5 * (d.x * d.x + d.y * d.y) / (sigma * sigma)).exp()
    };

    // Detector grid with cell (50, 40) centred at exact (1.0, 0.0) mm.
    let grid = MapGrid::new((-4.05, 4.05), (-4.05, 4.05), 81, 81)?;
    let peak_ix = 50_usize;
    let peak_iy = 40_usize;
    assert!((grid.cell_center(peak_ix, peak_iy) - peak_pos).norm() < 1e-12);

    // Hexapolar source disc of radius R = 9.0 mm with rings = 12, 24, 48, 96
    // -> spacings h = 0.75, 0.375, 0.1875, 0.09375 mm (none puts a vertex on (1, 0)).
    let r_src = 9.0_f64;
    let ring_counts = [12_usize, 24, 48, 96];

    let mut hs = Vec::with_capacity(ring_counts.len());
    let mut raw_rms_errs = Vec::with_capacity(ring_counts.len());
    let mut corr_rms_errs = Vec::with_capacity(ring_counts.len());

    for &rings in &ring_counts {
        let h = r_src / rings as f64;
        let pts = hex_points(rings, r_src);
        let mesh = TubeMesh::hexapolar(rings);
        let a_src = mesh.source_areas(&pts);
        let samples: Vec<RaySample> = pts
            .iter()
            .zip(a_src)
            .map(|(&p, area)| RaySample {
                source: p,
                hit: Some(p),
                energy: gaussian(p) * area,
                sheet: 0,
            })
            .collect();

        let map = RayTubes::new()
            .with_uncertainty(true)
            .estimate(&grid, &samples, Some(&mesh))?;
        let corrected = map
            .corrected_values()
            .ok_or_else(|| taffeta_core::Error::InvalidParameter("missing corrected values".into()))?;

        let raw_peak = map.peak();
        let corr_peak = corrected.iter().copied().fold(0.0_f64, f64::max);
        let raw_peak_err = (1.0 - raw_peak).abs();
        let corr_peak_err = (1.0 - corr_peak).abs();
        let bound = (h / sigma).powi(2) / 6.0;
        let closure = 1.0 - corr_peak_err / raw_peak_err;

        // RMS map error over interior cells (r < 3.5 mm).
        let mut raw_sq = 0.0_f64;
        let mut corr_sq = 0.0_f64;
        let mut count = 0_usize;
        for iy in 0..grid.ny {
            for ix in 0..grid.nx {
                let c = grid.cell_center(ix, iy);
                if c.norm() < 3.5 {
                    let idx = iy * grid.nx + ix;
                    let exact = gaussian(c);
                    raw_sq += (map.values[idx] - exact).powi(2);
                    corr_sq += (corrected[idx] - exact).powi(2);
                    count += 1;
                }
            }
        }
        let raw_rms = (raw_sq / count as f64).sqrt();
        let corr_rms = (corr_sq / count as f64).sqrt();

        println!(
            "GAUSSIAN h={h:.5} bound={bound:.6e} peak_err={raw_peak_err:.6e} corr_peak_err={corr_peak_err:.6e} closure={:.1}% raw_rms={raw_rms:.6e} corr_rms={corr_rms:.6e}",
            100.0 * closure
        );

        assert!(
            raw_peak_err <= bound,
            "h={h}: tube peak error {raw_peak_err:.6e} exceeded (h/sigma)^2/6 = {bound:.6e}"
        );
        assert!(
            closure >= 0.70,
            "h={h}: uncertainty estimate closed only {:.1}% of peak gap (need >= 70%)",
            100.0 * closure
        );

        hs.push(h);
        raw_rms_errs.push(raw_rms);
        corr_rms_errs.push(corr_rms);
    }

    // Ordinary least-squares log-log slope of error vs h.
    let fit_slope = |xs: &[f64], ys: &[f64]| -> f64 {
        let lx: Vec<f64> = xs.iter().map(|&x| x.ln()).collect();
        let ly: Vec<f64> = ys.iter().map(|&y| y.ln()).collect();
        let n = lx.len() as f64;
        let mx = lx.iter().sum::<f64>() / n;
        let my = ly.iter().sum::<f64>() / n;
        let num: f64 = lx.iter().zip(&ly).map(|(&x, &y)| (x - mx) * (y - my)).sum();
        let den: f64 = lx.iter().map(|&x| (x - mx).powi(2)).sum();
        num / den
    };

    let raw_slope = fit_slope(&hs, &raw_rms_errs);
    let corr_slope = fit_slope(&hs, &corr_rms_errs);
    println!("GAUSSIAN_SLOPES raw={raw_slope:.3} corrected={corr_slope:.3}");

    assert!(raw_slope >= 1.8, "raw convergence slope {raw_slope:.3} < 1.8");
    assert!(corr_slope >= 2.6, "corrected convergence slope {corr_slope:.3} < 2.6");
    Ok(())
}

#[test]
fn flat_top_bore_edge_placement_dark_interior_and_binning_smear() -> Result<()> {
    // Source spacing h = 0.5 mm over [-10, 10]², circular bore of radius 3.7 mm
    // (generic radius not aligned to grid lines).
    let n_side = 41_usize;
    let half = 10.0_f64;
    let h = 2.0 * half / (n_side - 1) as f64;
    let bore_r = 3.7_f64;
    let i_src = 2.0_f64;

    let pts = rect_points(n_side, n_side, half);
    let mesh = TubeMesh::rectangular(n_side, n_side);
    let samples = uniform_samples(&pts, &mesh, i_src, |p| if p.norm() < bore_r { None } else { Some(p) });

    // Fine detector grid (odd size so y = 0 and x = 0 are exact cell centres,
    // cell width ~0.05 mm) for measuring edge placement and bore darkness.
    let fine_grid = MapGrid::new((-11.025, 11.025), (-11.025, 11.025), 441, 441)?;
    let tube_map = RayTubes::new()
        .with_uncertainty(true)
        .estimate(&fine_grid, &samples, Some(&mesh))?;

    // 1. Inside the bore beyond the half-tube margin (r < bore_r - h = 3.2 mm),
    //    every cell must be identically 0.0 (and uncertainty 0.0).
    let unc = tube_map
        .uncertainty
        .as_ref()
        .ok_or_else(|| taffeta_core::Error::InvalidParameter("missing uncertainty".into()))?;
    let mut dark_cells = 0_usize;
    for iy in 0..fine_grid.ny {
        for ix in 0..fine_grid.nx {
            let c = fine_grid.cell_center(ix, iy);
            if c.norm() < bore_r - h {
                let idx = iy * fine_grid.nx + ix;
                assert_eq!(tube_map.values[idx], 0.0, "bore cell ({ix},{iy}) leaked light");
                assert_eq!(unc[idx], 0.0, "bore cell ({ix},{iy}) uncertainty must be 0");
                dark_cells += 1;
            }
        }
    }
    assert!(dark_cells > 2000);

    // 2. Measure the bore edge radius along +x and +y axes (midpoint between
    //    last dark cell and first lit cell); must be within h/2 = 0.25 mm.
    let mut max_edge_err = 0.0_f64;
    let mid_iy = fine_grid.ny / 2;
    let mid_ix = fine_grid.nx / 2;
    // +x ray
    let mut last_dark_r = 0.0_f64;
    let mut first_lit_r = f64::INFINITY;
    for ix in mid_ix..fine_grid.nx {
        let c = fine_grid.cell_center(ix, mid_iy);
        let r = c.norm();
        if r > 6.0 {
            break;
        }
        let v = tube_map.get(ix, mid_iy).unwrap_or(0.0);
        if v < 0.5 * i_src {
            last_dark_r = r;
        } else if first_lit_r.is_infinite() {
            first_lit_r = r;
        }
    }
    let edge_x_pos = 0.5 * (last_dark_r + first_lit_r);
    max_edge_err = max_edge_err.max((edge_x_pos - bore_r).abs());

    // +y ray
    let mut last_dark_r = 0.0_f64;
    let mut first_lit_r = f64::INFINITY;
    for iy in mid_iy..fine_grid.ny {
        let c = fine_grid.cell_center(mid_ix, iy);
        let r = c.norm();
        if r > 6.0 {
            break;
        }
        let v = tube_map.get(mid_ix, iy).unwrap_or(0.0);
        if v < 0.5 * i_src {
            last_dark_r = r;
        } else if first_lit_r.is_infinite() {
            first_lit_r = r;
        }
    }
    let edge_y_pos = 0.5 * (last_dark_r + first_lit_r);
    max_edge_err = max_edge_err.max((edge_y_pos - bore_r).abs());

    assert!(
        max_edge_err <= 0.5 * h,
        "bore edge error {max_edge_err:.4} mm exceeded h/2 = {:.4} mm",
        0.5 * h
    );

    // 3. For the record: CloudInCell binning smears light into the bore at a
    //    typical low-noise binning resolution (~10 rays/cell, dx = 1.6 mm).
    let bin_grid = MapGrid::new((-11.2, 11.2), (-11.2, 11.2), 14, 14)?;
    let bin_map = Binning::cloud_in_cell().estimate(&bin_grid, &samples, None)?;
    let tube_on_bin_grid = RayTubes::new().estimate(&bin_grid, &samples, Some(&mesh))?;

    let mut bin_max_in_bore = 0.0_f64;
    let mut tube_max_in_bore = 0.0_f64;
    for iy in 0..bin_grid.ny {
        for ix in 0..bin_grid.nx {
            let r = bin_grid.cell_center(ix, iy).norm();
            if r < bore_r - h {
                bin_max_in_bore = bin_max_in_bore.max(bin_map.get(ix, iy).unwrap_or(0.0));
                tube_max_in_bore = tube_max_in_bore.max(tube_on_bin_grid.get(ix, iy).unwrap_or(0.0));
            }
        }
    }
    println!(
        "FLAT_TOP_BORE h={h:.3} bore_r={bore_r:.2} edge_x={edge_x_pos:.4} edge_y={edge_y_pos:.4} edge_err={max_edge_err:.4} (limit={:.4}) tube_bore_max={tube_max_in_bore:.6} cic_bore_max={bin_max_in_bore:.6}",
        0.5 * h
    );
    assert_eq!(tube_max_in_bore, 0.0, "RayTubes must stay strictly 0 inside bore");
    assert!(
        bin_max_in_bore > 0.01 * i_src,
        "expected CloudInCell binning to smear into the bore, got {bin_max_in_bore}"
    );
    Ok(())
}

#[test]
fn cubic_fold_matches_two_branch_analytic_sum_and_grows_toward_fold() -> Result<()> {
    // Map (x, y) -> (x - x^3 / 48, y) over x in [-6, 6], y in [-3, 3].
    // Fold at x = 4 mm maps to x' = 8/3 ≈ 2.6667 mm.
    // For x' in (1.5, 8/3), both x1 in (0, 4) and x2 in (4, 6) contribute:
    //   I_analytic(x') = 1/|1 - x1^2/16| + 1/|1 - x2^2/16|.
    let nx = 121_usize;
    let ny = 13_usize;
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

    // 1-D fine sampling along x in [1.5, 2.7] at y = 0.
    let grid = MapGrid::new((1.5, 2.7), (-0.25, 0.25), 120, 1)?;
    let map = RayTubes::new()
        .with_uncertainty(true)
        .estimate(&grid, &samples, Some(&mesh))?;

    assert!(map.folds.warn, "cubic fold must set folds.warn");
    assert!(map.folds.flipped_tubes > 0);

    let solve_root = |x_prime: f64, mut x: f64| -> f64 {
        for _ in 0..20 {
            let f = x - x.powi(3) / 48.0 - x_prime;
            let df = 1.0 - x * x / 16.0;
            x -= f / df;
        }
        x
    };
    let analytic_two_branch = |x_prime: f64| -> f64 {
        let x1 = solve_root(x_prime, 2.0);
        let x2 = solve_root(x_prime, 5.2);
        1.0 / (1.0 - x1 * x1 / 16.0).abs() + 1.0 / (1.0 - x2 * x2 / 16.0).abs()
    };

    // Sample points approaching the fold at 8/3 ≈ 2.6667 mm.
    let probe_xs = [1.75_f64, 2.05, 2.35, 2.55, 2.63];
    let mut errs = Vec::with_capacity(probe_xs.len());
    for &xp in &probe_xs {
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let ix = ((xp - grid.x_mm.0) / grid.dx()).floor() as usize;
        let x_cell = grid.cell_center(ix, 0).x;
        let est = map.get(ix, 0).unwrap_or(f64::NAN);
        let exact = analytic_two_branch(x_cell);
        let rel_err = (est - exact).abs() / exact;
        println!(
            "CUBIC_FOLD x={x_cell:.4} est={est:.5} exact={exact:.5} rel_err={:.3}%",
            100.0 * rel_err
        );
        errs.push((x_cell, rel_err));
    }

    // Away from the fold (x <= 2.35 mm), the two-branch sum agrees within 1%.
    for &(x_cell, rel_err) in &errs[..3] {
        assert!(
            rel_err < 0.01,
            "cubic fold at x={x_cell:.3} mm exceeded 1% tolerance: {rel_err:.4}"
        );
    }
    // Error grows as x approaches the fold at 2.667 mm.
    assert!(
        errs[4].1 > errs[0].1,
        "expected error near fold ({:.4}) > error away from fold ({:.4})",
        errs[4].1,
        errs[0].1
    );
    Ok(())
}

#[test]
fn parallel_ray_tubes_is_bit_identical_across_thread_counts() -> Result<()> {
    // Large enough to trigger parallel chunks (> 1024 triangles) and parallel
    // Hessian fitting (> 256 vertices).
    let rings = 30_usize;
    let r_src = 8.0_f64;
    let pts = hex_points(rings, r_src);
    let mesh = TubeMesh::hexapolar(rings);
    let a_src = mesh.source_areas(&pts);
    let samples: Vec<RaySample> = pts
        .iter()
        .zip(a_src)
        .map(|(&p, area)| {
            let d = p - Vec2::new(1.0, -0.5);
            let irrad = (-0.5 * (d.x * d.x + d.y * d.y) / 4.0).exp();
            // Mild vignetting on outer rim to exercise incremental boundary edges too.
            let hit = if p.norm() > 7.95 && p.x > 0.0 { None } else { Some(p) };
            RaySample {
                source: p,
                hit,
                energy: irrad * area,
                sheet: 0,
            }
        })
        .collect();

    let run_with_threads =
        |n_threads: usize, grid: &MapGrid, with_unc: bool| -> Result<taffeta_core::irradiance::IrradianceMap> {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(n_threads)
                .build()
                .map_err(|e| taffeta_core::Error::InvalidParameter(format!("thread pool error: {e}")))?;
            pool.install(|| {
                RayTubes::new()
                    .with_uncertainty(with_unc)
                    .estimate(grid, &samples, Some(&mesh))
            })
        };

    let assert_bit_identical = |a: &taffeta_core::irradiance::IrradianceMap,
                                b: &taffeta_core::irradiance::IrradianceMap| {
        assert_eq!(a.values.len(), b.values.len());
        for (i, (&va, &vb)) in a.values.iter().zip(&b.values).enumerate() {
            assert_eq!(va.to_bits(), vb.to_bits(), "values[{i}] differed in bits: {va} vs {vb}");
        }
        assert_eq!(a.uncertainty.is_some(), b.uncertainty.is_some());
        if let (Some(ua), Some(ub)) = (&a.uncertainty, &b.uncertainty) {
            for (i, (&xa, &xb)) in ua.iter().zip(ub).enumerate() {
                assert_eq!(
                    xa.to_bits(),
                    xb.to_bits(),
                    "uncertainty[{i}] differed in bits: {xa} vs {xb}"
                );
            }
        }
        assert_eq!(
            a.peak_uncertainty.map(f64::to_bits),
            b.peak_uncertainty.map(f64::to_bits)
        );
        assert_eq!(a.energy().to_bits(), b.energy().to_bits());
        assert_eq!(
            a.energy_report.tube_energy.to_bits(),
            b.energy_report.tube_energy.to_bits()
        );
        assert_eq!(
            a.energy_report.margin_energy.to_bits(),
            b.energy_report.margin_energy.to_bits()
        );
        assert_eq!(
            a.energy_report.outside_energy.to_bits(),
            b.energy_report.outside_energy.to_bits()
        );
        assert_eq!(a.folds.flipped_tubes, b.folds.flipped_tubes);
        assert_eq!(a.folds.flipped_energy.to_bits(), b.folds.flipped_energy.to_bits());
    };

    // 1. Standard grid (chunk-buffer parallel path), uncertainty off and on.
    let grid = MapGrid::new((-9.0, 9.0), (-9.0, 9.0), 64, 64)?;
    for with_unc in [false, true] {
        let m1 = run_with_threads(1, &grid, with_unc)?;
        let m4 = run_with_threads(4, &grid, with_unc)?;
        let m8 = run_with_threads(8, &grid, with_unc)?;
        assert_bit_identical(&m1, &m4);
        assert_bit_identical(&m1, &m8);
    }

    // 2. Large grid (> 65_536 cells -> row-band parallel path), uncertainty on.
    let large_grid = MapGrid::new((-9.0, 9.0), (-9.0, 9.0), 260, 260)?;
    let l1 = run_with_threads(1, &large_grid, true)?;
    let l4 = run_with_threads(4, &large_grid, true)?;
    assert_bit_identical(&l1, &l4);
    Ok(())
}
