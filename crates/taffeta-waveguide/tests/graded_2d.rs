//! 2-D graded out-couplers: a [`Table2D`] and a separable product profile.
//!
//! The 1-D story is in `tests/pupil_expansion.rs`: a profile along the
//! propagation direction that rises as the guided beam weakens flattens the
//! delivered series. A 2-D profile has to do the same thing when it varies only
//! along that direction — and it must do something *worse* when it varies the
//! other way, which is the only way to show that the map follows the profile
//! rather than merely changing.

mod support;

use std::sync::Arc;

use support::{
    expansion_plate, out_couple_positions, table, LAMBDA_NM, OUT_FROM, OUT_TO,
};

use taffeta_core::interaction::OrderEfficiency;
use taffeta_waveguide::{
    Eyebox, GradedEfficiency, GradedProfile, LinearRamp, SeparableProfile, Table1D, Table2D,
    TraceConfig, Tracer, UniformProfile, Uniformity,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// Efficiency of the flat reference coupler.
const ETA: f64 = 0.3;

/// The delivered series of a coupler with the given efficiency model: the
/// energies that reach the eyebox detector, in x order.
fn delivered_series(graded: Arc<dyn OrderEfficiency>) -> core::result::Result<Vec<f64>, Box<dyn std::error::Error>> {
    let (plate, _) = expansion_plate(graded)?;
    let sources = support::expansion_source()?.rays()?;
    let results = Tracer::new(&plate.scene, &TraceConfig::deterministic())
        .trace(&sources.iter().map(|r| r.ray).collect::<Vec<_>>())?;
    let mut hits: Vec<(f64, f64)> = results[0]
        .detector_hits
        .iter()
        .map(|hit| (hit.point.x, hit.energy))
        .collect();
    hits.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(hits.into_iter().map(|(_, energy)| energy).collect())
}

/// The eyebox map of the fixture with the given efficiency model.
fn eyebox_map(graded: Arc<dyn OrderEfficiency>) -> core::result::Result<Uniformity, Box<dyn std::error::Error>> {
    let (plate, detector) = expansion_plate(graded)?;
    let sources = support::expansion_source()?.rays()?;
    let results = Tracer::new(&plate.scene, &TraceConfig::deterministic())
        .trace(&sources.iter().map(|r| r.ray).collect::<Vec<_>>())?;
    let mut eyebox = Eyebox::new(detector, 20, 5, (0.0, 14.0), (-3.0, 3.0), 1, 1)?;
    eyebox.accumulate_batch(&plate.scene, &sources, &results)?;
    Ok(eyebox.uniformity(0, 0)?)
}

/// A 2-D table that varies along x through `values` at `positions` and is
/// constant along y, i.e. a 1-D coupler written as a 2-D profile.
fn x_table(
    positions: &[f64],
    values: &[f64],
) -> core::result::Result<Table2D, Box<dyn std::error::Error>> {
    let mut samples = Vec::with_capacity(values.len() * 2);
    for _ in [-2.0, 2.0] {
        samples.extend_from_slice(values);
    }
    Ok(Table2D::new(positions.to_vec(), vec![-2.0, 2.0], samples)?)
}

/// The ramp 0.2 → 0.8 across the out-coupler as a 2-D table on three samples.
fn rising_ramp(positions: &[f64]) -> core::result::Result<Table2D, Box<dyn std::error::Error>> {
    let first = positions[0];
    let last = positions[positions.len() - 1];
    x_table(&[first, (first + last) / 2.0, last], &[0.2, 0.5, 0.8])
}

/// The same ramp run the other way, 0.8 → 0.2.
fn falling_ramp(positions: &[f64]) -> core::result::Result<Table2D, Box<dyn std::error::Error>> {
    let first = positions[0];
    let last = positions[positions.len() - 1];
    x_table(&[first, (first + last) / 2.0, last], &[0.8, 0.5, 0.2])
}

#[test]
fn a_2d_graded_out_coupler_changes_the_eyebox_map_in_the_expected_direction() -> TestResult {
    let positions = out_couple_positions();
    let flat = eyebox_map(table(vec![(-1, ETA)]))?;
    let rising = eyebox_map(Arc::new(GradedEfficiency::replacing(
        Arc::new(rising_ramp(&positions)?),
        -1,
    )))?;
    let falling = eyebox_map(Arc::new(GradedEfficiency::replacing(
        Arc::new(falling_ramp(&positions)?),
        -1,
    )))?;

    // The flat coupler gives the geometric series' own ratio, (1 − η)^(n−1).
    let reference = (1.0 - ETA).powi(3);
    assert!((flat.min_over_max - reference).abs() < 1e-12, "{flat:?}");
    // Rising towards the far end, where the guided beam is weakest: flatter.
    assert!(
        rising.min_over_max > flat.min_over_max + 0.05,
        "a rising 2-D profile must flatten the map: {rising:?} against {flat:?}"
    );
    // The same profile the other way round concentrates the beam: flatter is
    // the wrong answer, and it is decisively worse than the flat coupler.
    assert!(
        falling.min_over_max < flat.min_over_max / 2.0,
        "a profile rising away from the beam concentrates it: {falling:?}"
    );
    assert_eq!(flat.occupied, 4);
    assert_eq!(rising.occupied, 4);
    assert_eq!(falling.occupied, 4);
    Ok(())
}

#[test]
fn an_inverse_series_2d_table_flattens_the_map_completely() -> TestResult {
    // Tabulate η_k = 1/(N−k) at the exact positions the beam out-couples: a
    // 2-D table used the 1-D way, and the series it produces is flat.
    let positions = out_couple_positions();
    let n = positions.len();
    let etas: Vec<f64> = (0..n).map(|k| 1.0 / (n - k) as f64).collect();
    let graded = Arc::new(GradedEfficiency::replacing(
        Arc::new(x_table(&positions, &etas)?),
        -1,
    ));
    let series = delivered_series(Arc::clone(&graded) as Arc<dyn OrderEfficiency>)?;
    assert_eq!(series.len(), n);
    for (k, energy) in series.iter().enumerate() {
        assert!((energy - 1.0 / n as f64).abs() < 1e-12, "beam {k}: {energy}");
    }
    let map = eyebox_map(graded as Arc<dyn OrderEfficiency>)?;
    assert!((map.min_over_max - 1.0).abs() < 1e-12, "{map:?}");
    assert_eq!(map.occupied, n);
    Ok(())
}

#[test]
fn a_2d_graded_coupler_follows_the_profile_at_the_hit_positions() -> TestResult {
    // The delivered series must be what the profile says at the four positions
    // where the guided beam really meets the coupler: r₀ = 1, e_k = r_k·η(x_k),
    // r_{k+1} = r_k·(1 − η(x_k)).
    let positions = out_couple_positions();
    let profile = rising_ramp(&positions)?;
    let series = delivered_series(Arc::new(GradedEfficiency::replacing(
        Arc::new(profile.clone()),
        -1,
    )))?;
    let mut remaining = 1.0;
    for (k, x) in positions.iter().enumerate() {
        let eta = profile.at(*x, 0.0);
        assert!(
            (series[k] - remaining * eta).abs() < 1e-12,
            "beam {k} at {x}: {} against {}·{eta}",
            series[k],
            remaining
        );
        remaining *= 1.0 - eta;
    }
    // Rising towards the far end, so the first beam is weaker than the last
    // one it overtakes: the opposite of the constant coupler's decay.
    assert!(series[0] < ETA, "{series:?}");
    Ok(())
}

#[test]
fn a_2d_table_that_only_varies_along_x_matches_the_1d_ramp() -> TestResult {
    // The same ramp written twice: as a `Table1D` and as a `Table2D` that is
    // constant along y. The beams hit at y = 0, so the two agree exactly.
    let positions = out_couple_positions();
    let first = positions[0];
    let last = positions[positions.len() - 1];
    let one_d = Arc::new(LinearRamp::new((first, 0.2), (last, 0.8))?);
    let two_d = Arc::new(x_table(&[first, last], &[0.2, 0.8])?);

    let a = delivered_series(Arc::new(GradedEfficiency::replacing(one_d, -1)))?;
    let b = delivered_series(Arc::new(GradedEfficiency::replacing(two_d, -1)))?;
    assert_eq!(a.len(), 4);
    assert_eq!(a.len(), b.len());
    for (k, (x, y)) in a.iter().zip(&b).enumerate() {
        assert!((x - y).abs() < 1e-15, "beam {k}: {x} against {y}");
    }
    Ok(())
}

#[test]
fn a_separable_profile_reproduces_the_table1d_it_factorises() -> TestResult {
    let positions = out_couple_positions();
    let n = positions.len();
    let etas: Vec<f64> = (0..n).map(|k| 1.0 / (n - k) as f64).collect();
    let table = Arc::new(Table1D::new(positions, etas)?);

    let plain = delivered_series(Arc::new(GradedEfficiency::replacing(table.clone(), -1)))?;
    let product = delivered_series(Arc::new(GradedEfficiency::replacing(
        Arc::new(SeparableProfile::new(
            table,
            // Constant along y: a separable 2-D profile that is really 1-D.
            Arc::new(UniformProfile(1.0)),
        )),
        -1,
    )))?;

    assert_eq!(plain.len(), 4);
    for (k, (x, y)) in plain.iter().zip(&product).enumerate() {
        // The inverse series is flat by construction: 1/n each, then exactly
        // equal through the product profile.
        assert!((x - 1.0 / 4.0).abs() < 1e-12, "beam {k}: {x}");
        assert!((x - y).abs() < 1e-12, "beam {k}: {x} against {y}");
    }
    Ok(())
}

#[test]
fn a_2d_table_is_exact_at_its_nodes_and_bilinear_between_them() -> TestResult {
    // Two samples per axis: every interior point is a bilinear mix of the four
    // corners, and the node values come back exactly.
    let table = Table2D::new(
        vec![OUT_FROM, OUT_TO],
        vec![-1.0, 1.0],
        vec![0.1, 0.2, 0.3, 0.4],
    )?;
    for (ix, x) in [OUT_FROM, OUT_TO].iter().enumerate() {
        for (iy, y) in [-1.0, 1.0].iter().enumerate() {
            let node = table.at_node(ix, iy).ok_or("no node")?;
            assert!((table.at(*x, *y) - node).abs() < 1e-15);
        }
    }
    // The centre of the rectangle is the mean of the corners.
    let mean = (0.1 + 0.2 + 0.3 + 0.4) / 4.0;
    assert!((table.at((OUT_FROM + OUT_TO) / 2.0, 0.0) - mean).abs() < 1e-15);
    // Clamped outside: the near edge value is kept along y below the grid.
    assert!((table.at(OUT_FROM, -5.0) - 0.1).abs() < 1e-15);
    assert!((table.at(30.0, 5.0) - 0.4).abs() < 1e-15);
    // And the graded efficiency reads it at the hit point of the face.
    let graded = GradedEfficiency::replacing(Arc::new(table), -1);
    assert!(graded.profile.at(OUT_FROM, 1.0) < graded.profile.at(OUT_TO, 1.0));
    // The fixture geometry is what it says it is.
    let positions = out_couple_positions();
    assert!(positions[0] >= OUT_FROM && positions[positions.len() - 1] <= OUT_TO);
    assert!((LAMBDA_NM - 532.0).abs() < 1e-15);
    Ok(())
}
