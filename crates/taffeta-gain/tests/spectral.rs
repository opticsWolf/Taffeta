//! Spectral gain. The tables here are made-up line shapes, not data.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use std::sync::Arc;

use taffeta_core::Vec3;
use taffeta_gain::{Across, Along, CrossSections, GainMedium, HostLoss, McCumber, Pump, VoxelGrid};

/// A Gaussian emission line at 1060 nm and an absorption line at 1010 nm.
fn table() -> Arc<CrossSections> {
    let wavelengths: Vec<f64> = (0..=1200).map(|i| 1000.0 + 0.1 * f64::from(i)).collect();
    let line = |centre: f64, sigma: f64, peak: f64| -> Vec<f64> {
        wavelengths
            .iter()
            .map(|w| peak * (-0.5 * ((w - centre) / sigma).powi(2)).exp())
            .collect()
    };
    let (emission, absorption) = (line(1060.0, 10.0, 4e-18), line(1010.0, 12.0, 1e-18));
    Arc::new(CrossSections::new(wavelengths, emission, absorption).unwrap())
}

const N2: f64 = 5e15;
const N1: f64 = 2e16;

#[test]
fn a_flat_pump_is_the_two_level_formula() {
    let medium = GainMedium::spectral(table(), N2, N1, Pump::flat()).unwrap();
    for nm in [1005.0, 1030.0, 1060.0, 1100.0] {
        let sigma = table().at(nm).unwrap();
        let want = (sigma.emission_mm2 * N2 - sigma.absorption_mm2 * N1) * 40.0;
        let pass = medium
            .pass(&Vec3::zeros(), &Vec3::new(0.0, 0.0, 40.0), nm, 0.0)
            .unwrap();
        assert!((pass.gain - want).abs() < 1e-15 * 40.0, "{nm}: {} {want}", pass.gain);
    }
    // A line outside the table is an error, not a passive medium.
    assert!(medium.pass(&Vec3::zeros(), &Vec3::z(), 1121.0, 0.0).is_err());
}

/// `k = −g·λ/4π`: the same medium written as an index.
#[test]
fn a_flat_pump_is_a_negative_extinction_coefficient() {
    let named = GainMedium::spectral(table(), N2, N1, Pump::flat())
        .unwrap()
        .with_host_loss(HostLoss::None)
        .unwrap();
    let as_index = GainMedium::small_signal(0.0, Pump::flat()).unwrap();
    let (from, to) = (Vec3::new(0.1, 0.2, 0.0), Vec3::new(3.0, -1.0, 25.0));
    for nm in [1005.0, 1060.0] {
        let sigma = table().at(nm).unwrap();
        let g = sigma.emission_mm2 * N2 - sigma.absorption_mm2 * N1;
        let k = -g * nm * 1e-6 / (4.0 * core::f64::consts::PI);
        let a = named.pass(&from, &to, nm, 0.0).unwrap();
        let b = as_index.pass(&from, &to, nm, k).unwrap();
        assert!((a.factor() - b.factor()).abs() < 1e-14 * b.factor());
        let (a, b) = (a.apply(2.0), b.apply(2.0));
        assert!((a.gained - b.gained).abs() < 1e-14 && (a.absorbed - b.absorbed).abs() < 1e-14);
    }
}

/// Ions the pump does not reach stay below and absorb.
#[test]
fn outside_the_pump_the_medium_absorbs() {
    let hat = Across::TopHat {
        radius_mm: 1.0,
        centre_mm: [0.0; 2],
    };
    let medium = GainMedium::spectral(table(), N2, N1, Pump::shape(hat, Along::Flat).unwrap()).unwrap();
    let nm = 1015.0;
    let sigma = table().at(nm).unwrap();
    // Straight across: 2 mm pumped out of 10.
    let pass = medium
        .pass(&Vec3::new(-5.0, 0.0, 0.0), &Vec3::new(5.0, 0.0, 0.0), nm, 0.0)
        .unwrap();
    let inside = sigma.emission_mm2 * N2 - sigma.absorption_mm2 * N1;
    let outside = -sigma.absorption_mm2 * (N1 + N2);
    assert!((pass.gain - (2.0 * inside + 8.0 * outside)).abs() < 1e-14);
}

/// Gain narrowing: a line `σ(1 − δ²/2s²)` near its peak turns a Gaussian input
/// of variance `v` into one of variance `1/(1/v + g₀L/s²)`.
#[test]
fn a_broad_pulse_is_narrowed_by_the_line() {
    let medium = GainMedium::spectral(table(), N2, 0.0, Pump::flat()).unwrap();
    let length = 350.0;
    let sigma = table().at(1060.0).unwrap();
    let exponent = sigma.emission_mm2 * N2 * length;
    let variance: f64 = 0.8;
    let (mut sum, mut square) = (0.0, 0.0);
    for i in -300..=300 {
        let delta = f64::from(i) * 0.02;
        let pass = medium
            .pass(&Vec3::zeros(), &Vec3::new(0.0, 0.0, length), 1060.0 + delta, 0.0)
            .unwrap();
        let out = (-0.5 * delta * delta / variance).exp() * pass.factor();
        sum += out;
        square += out * delta * delta;
    }
    let want = 1.0 / (1.0 / variance + exponent / 100.0);
    assert!(exponent > 6.0);
    // The parabola is the first term of the line; the next is δ²/4s² of it.
    assert!((square / sum - want).abs() < 0.01 * want, "{} {want}", square / sum);
}

#[test]
fn a_table_from_mccumber_feeds_the_same_formula() {
    let relation = McCumber::new(1000.0, 1.0, 300.0).unwrap();
    let table = CrossSections::from_absorption(vec![1000.0, 1030.0], vec![2e-18, 1e-19], &relation).unwrap();
    let medium = GainMedium::spectral(Arc::new(table), N2, N1, Pump::flat()).unwrap();
    let pass = medium.pass(&Vec3::zeros(), &Vec3::z(), 1030.0, 0.0).unwrap();
    // hc/kT·(1/1000 nm − 1/1030 nm) = 1.396 868 at 300 K.
    let ratio = (1.438_776_877e7 / 300.0 * (1.0 / 1000.0 - 1.0 / 1030.0_f64)).exp();
    // The two terms nearly cancel, so the error is measured against one of them.
    assert!((pass.gain - 1e-19 * (ratio * N2 - N1)).abs() < 1e-9 * 1e-19 * N1);
}

#[test]
fn impossible_densities_are_refused() {
    let new = |upper, lower, pump| GainMedium::spectral(table(), upper, lower, pump);
    assert!(new(-1.0, N1, Pump::flat()).is_err());
    assert!(new(N2, f64::NAN, Pump::flat()).is_err());
    let grid =
        |value| Pump::Grid(VoxelGrid::new(Vec3::zeros(), Vec3::new(1.0, 1.0, 1.0), [1; 3], vec![value]).unwrap());
    assert!(new(N2, N1, grid(5.0)).is_ok());
    assert!(new(N2, N1, grid(5.1)).is_err());
    assert!(new(N2, N1, grid(-0.1)).is_err());
}
