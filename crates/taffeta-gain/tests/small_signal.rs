//! Small-signal gain along real chords, against closed forms and SciPy.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use taffeta_core::Vec3;
use taffeta_gain::{Across, Along, GainMedium, HostLoss, Pump, VoxelGrid};

const NM: f64 = 1030.0;

fn factor(medium: &GainMedium, from: Vec3, to: Vec3) -> f64 {
    medium.pass(&from, &to, NM, 0.0).unwrap().factor()
}

fn bell(radius_mm: f64, order: f64) -> Across {
    Across::SuperGaussian {
        radius_mm,
        order,
        centre_mm: [0.0; 2],
    }
}

fn end_pump(absorption_per_mm: f64) -> Along {
    if absorption_per_mm == 0.0 {
        return Along::Flat;
    }
    Along::BeerLambert {
        absorption_per_mm,
        direction: Vec3::z(),
        entrance_mm: Vec3::zeros(),
    }
}

#[test]
fn a_uniform_slab_gives_exp_g0_l_on_the_real_length() {
    let medium = GainMedium::small_signal(0.03, Pump::flat()).unwrap();
    let straight = factor(&medium, Vec3::zeros(), Vec3::new(0.0, 0.0, 50.0));
    assert_eq!(straight, (0.03f64 * 50.0).exp());
    let slanted = factor(&medium, Vec3::zeros(), Vec3::new(30.0, 0.0, 40.0));
    assert_eq!(slanted, (0.03f64 * 50.0).exp());
}

/// Printed by `docs/chord_reference.py`: start, end, radius, order, absorption,
/// integral.
#[rustfmt::skip]
const CHORDS: [[f64; 10]; 25] = [
    [0.3, -0.2, 0.0, 0.8, 1.1, 40.0, 1.2, 2.0, 0.0, 26.714458079335675],
    [-3.0, 0.4, 2.0, 2.5, -0.1, 25.0, 1.2, 2.0, 0.0, 8.992476218966987],
    [0.0, 0.0, 0.0, 0.05, 0.0, 60.0, 1.2, 2.0, 0.0, 59.965316676075304],
    [-6.0, 0.5, 10.0, 6.0, 0.7, 10.5, 1.2, 2.0, 0.0, 1.6580181227485717],
    [1.5, 1.5, 30.0, 1.0, 2.5, 0.0, 1.2, 2.0, 0.0, 0.6759826134119519],
    [0.3, -0.2, 0.0, 0.8, 1.1, 40.0, 1.2, 2.0, 0.07, 10.830751804686317],
    [-3.0, 0.4, 2.0, 2.5, -0.1, 25.0, 1.2, 2.0, 0.07, 3.3403644440849014],
    [0.0, 0.0, 0.0, 0.05, 0.0, 60.0, 1.2, 2.0, 0.07, 14.069276537596199],
    [-6.0, 0.5, 10.0, 6.0, 0.7, 10.5, 1.2, 2.0, 0.07, 0.8090902645838508],
    [1.5, 1.5, 30.0, 1.0, 2.5, 0.0, 1.2, 2.0, 0.07, 0.20601476737232965],
    [0.3, -0.2, 0.0, 0.8, 1.1, 40.0, 1.5, 5.0, 0.0, 36.41525714406291],
    [-3.0, 0.4, 2.0, 2.5, -0.1, 25.0, 1.5, 5.0, 0.0, 11.744013570694522],
    [0.0, 0.0, 0.0, 0.05, 0.0, 60.0, 1.5, 5.0, 0.0, 60.00002042180696],
    [-6.0, 0.5, 10.0, 6.0, 0.7, 10.5, 1.5, 5.0, 0.0, 2.4522070047744107],
    [1.5, 1.5, 30.0, 1.0, 2.5, 0.0, 1.5, 5.0, 0.0, 0.01669385724236249],
    [0.3, -0.2, 0.0, 0.8, 1.1, 40.0, 1.5, 5.0, 0.07, 13.046311120392122],
    [-3.0, 0.4, 2.0, 2.5, -0.1, 25.0, 1.5, 5.0, 0.07, 4.359996452085332],
    [0.0, 0.0, 0.0, 0.05, 0.0, 60.0, 1.5, 5.0, 0.07, 14.071496632315974],
    [-6.0, 0.5, 10.0, 6.0, 0.7, 10.5, 1.5, 5.0, 0.07, 1.1966431609911306],
    [1.5, 1.5, 30.0, 1.0, 2.5, 0.0, 1.5, 5.0, 0.07, 0.0027820319365000207],
    [0.3, -0.2, 0.0, 0.8, 1.1, 40.0, 2.0, 20.0, 0.03, 23.307367528071786],
    [-3.0, 0.4, 2.0, 2.5, -0.1, 25.0, 2.0, 20.0, 0.03, 10.84904872268706],
    [0.0, 0.0, 0.0, 0.05, 0.0, 60.0, 2.0, 20.0, 0.03, 27.823380053504607],
    [-6.0, 0.5, 10.0, 6.0, 0.7, 10.5, 2.0, 20.0, 0.03, 2.7256405636353507],
    [1.5, 1.5, 30.0, 1.0, 2.5, 0.0, 2.0, 20.0, 0.03, 0.03437244720640973],
];

#[test]
fn skew_chords_agree_with_scipy() {
    for row in CHORDS {
        let [x0, y0, z0, x1, y1, z1, w, p, alpha, want] = row;
        let (from, to) = (Vec3::new(x0, y0, z0), Vec3::new(x1, y1, z1));
        let pump = Pump::shape(bell(w, p), end_pump(alpha)).unwrap();
        for (a, b) in [(from, to), (to, from)] {
            let found = pump.along_chord(&a, &b);
            assert!((found.value - want).abs() < 3e-13 * want, "{row:?}: {}", found.value);
            // The stated error is not smaller than the true one, beyond rounding.
            let allowed = found.error + 1e-14 * want * 20.0;
            assert!((found.value - want).abs() <= allowed && found.error <= 1e-12 * want);
        }
        let medium = GainMedium::small_signal(0.05, pump).unwrap();
        assert!((factor(&medium, from, to) - (0.05 * want).exp()).abs() < 1e-12 * (0.05 * want).exp());
    }
}

/// `∫₀ᴸ exp(−(s/w)^p) ds = (w/p)·Γ(1/p)·P(1/p, (L/w)^p)`, from the same script.
#[test]
fn chords_through_the_axis_give_the_incomplete_gamma_function() {
    for (w, p, to, want) in [
        (1.5, 5.0, 4.0, 1.377_253_113_599_641),
        (2.0, 20.0, 5.0, 1.947_008_531_125_551_4),
        (0.7, 3.0, 1.0, 0.619_852_102_616_559_8),
    ] {
        let pump = Pump::shape(bell(w, p), Along::Flat).unwrap();
        let half = pump.along_chord(&Vec3::zeros(), &Vec3::new(to, 0.0, 0.0)).value;
        assert!((half - want).abs() < 1e-13 * want);
        let whole = pump
            .along_chord(&Vec3::new(0.0, -to, 3.0), &Vec3::new(0.0, to, 3.0))
            .value;
        assert!((whole - 2.0 * want).abs() < 2e-13 * want);
    }
}

#[test]
fn a_ray_along_the_axis_reads_the_radial_profile() {
    let pump = Pump::shape(bell(1.5, 6.0), end_pump(0.05)).unwrap();
    let medium = GainMedium::small_signal(0.04, pump).unwrap();
    let depth = (1.0 - (-0.05f64 * 30.0).exp()) / 0.05;
    for r in [0.0, 0.7, 1.4, 1.6, 2.2] {
        let want = (0.04 * (-(r / 1.5f64).powi(6)).exp() * depth).exp();
        let found = factor(&medium, Vec3::new(0.0, r, 0.0), Vec3::new(0.0, r, 30.0));
        assert!((found - want).abs() < 1e-14 * want, "{r}");
    }
}

#[test]
fn a_top_hat_counts_the_length_inside_its_circle() {
    let hat = Across::TopHat {
        radius_mm: 2.0,
        centre_mm: [1.0, 0.0],
    };
    let pump = Pump::shape(hat, Along::Flat).unwrap();
    // A chord 1.2 off the centre is 2·√(4 − 1.44) = 3.2 long, slanted 3:4:5.
    let (from, to) = (Vec3::new(-9.0, 1.2, 0.0), Vec3::new(11.0, 1.2, 15.0));
    let found = pump.along_chord(&from, &to).value;
    assert!((found - 3.2 * 25.0 / 20.0).abs() < 4e-15, "{found}");
    // Past the circle, along its axis inside and outside, and ending inside.
    let length = |a: Vec3, b: Vec3| pump.along_chord(&a, &b).value;
    assert_eq!(length(Vec3::new(-9.0, 3.0, 0.0), Vec3::new(11.0, 3.0, 0.0)), 0.0);
    assert_eq!(length(Vec3::new(1.5, 0.0, 0.0), Vec3::new(1.5, 0.0, 7.0)), 7.0);
    assert_eq!(length(Vec3::new(9.0, 0.0, 0.0), Vec3::new(9.0, 0.0, 7.0)), 0.0);
    assert!((length(Vec3::new(1.0, 0.0, 0.0), Vec3::new(9.0, 0.0, 0.0)) - 2.0).abs() < 1e-15);
}

#[test]
fn a_side_pump_decays_along_its_own_direction() {
    let along = Along::BeerLambert {
        absorption_per_mm: 0.4,
        direction: Vec3::new(1.0, 0.0, 0.0),
        entrance_mm: Vec3::new(-3.0, 0.0, 0.0),
    };
    let pump = Pump::shape(Across::Flat, along).unwrap();
    // Along the rod at x = 1 the pump is constant, across it it decays.
    let rod = pump
        .along_chord(&Vec3::new(1.0, 0.0, 0.0), &Vec3::new(1.0, 0.0, 20.0))
        .value;
    assert!((rod - 20.0 * (-1.6f64).exp()).abs() < 1e-13);
    let across = pump
        .along_chord(&Vec3::new(-3.0, 0.0, 0.0), &Vec3::new(3.0, 0.0, 0.0))
        .value;
    assert!((across - (1.0 - (-2.4f64).exp()) / 0.4).abs() < 1e-14);
}

/// The grid is exact for what it says: a dense sum over the same grid.
#[test]
fn a_voxel_grid_is_summed_cell_by_cell() {
    let (corner, cell) = (Vec3::new(-2.0, -1.0, 0.0), Vec3::new(0.4, 0.3, 2.5));
    let grid = VoxelGrid::sampled(corner, cell, [10, 7, 4], |p| (3.0 * p.x).sin() + p.y * p.z).unwrap();
    let (from, to) = (Vec3::new(-2.3, -0.7, -1.0), Vec3::new(1.7, 0.9, 12.0));
    let steps = 2_000_000_u32;
    let run = to - from;
    let dense: f64 = (0..steps)
        .map(|i| grid.at(&(from + run * ((f64::from(i) + 0.5) / f64::from(steps)))))
        .sum::<f64>()
        * run.norm()
        / f64::from(steps);
    let found = Pump::Grid(grid).along_chord(&from, &to);
    assert_eq!(found.error, 0.0);
    // The dense sum is wrong by at most a step at each of some twenty walls.
    assert!((found.value - dense).abs() < 1e-3 * 0.05, "{} {dense}", found.value);
}

/// Cell-centre values are a midpoint rule: the error falls with the square of
/// the cell size.
#[test]
fn a_fine_grid_converges_to_the_shape_it_samples() {
    let pump = Pump::shape(bell(1.5, 4.0), end_pump(0.05)).unwrap();
    let (from, to) = (Vec3::new(-2.8, -1.9, 0.0), Vec3::new(2.1, 2.6, 30.0));
    let want = pump.along_chord(&from, &to).value;
    let error = |n: usize| {
        let side = 6.0 / n as f64;
        let cell = Vec3::new(side, side, 30.0 / n as f64);
        let grid = VoxelGrid::sampled(Vec3::new(-3.0, -3.0, 0.0), cell, [n; 3], |p| pump.at(p)).unwrap();
        (Pump::Grid(grid).along_chord(&from, &to).value - want).abs()
    };
    let (coarse, fine) = (error(20), error(160));
    assert!(fine < coarse / 30.0 && fine < 1e-4 * want, "{coarse} {fine}");
}

#[test]
fn gain_and_host_loss_multiply() {
    let medium = GainMedium::small_signal(0.03, Pump::flat())
        .unwrap()
        .with_host_loss(HostLoss::PerMm(0.01))
        .unwrap();
    let found = factor(&medium, Vec3::zeros(), Vec3::new(0.0, 0.0, 50.0));
    assert!((found - 1f64.exp()).abs() < 1e-15 * 4.0);
    assert!(GainMedium::small_signal(f64::INFINITY, Pump::flat()).is_err());
}
