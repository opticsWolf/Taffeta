//! Saturation against the closed form, the differential equation, an independent
//! recursion and a published amplifier. The pinned numbers come from
//! `docs/saturation_reference.py`.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use taffeta_core::Vec3;
use taffeta_gain::saturation::extracted;
use taffeta_gain::{
    Across, Along, Amplifier, CrossSections, GainError, GainMedium, HostLoss, PassReport, Pump, Saturation, TubePath,
    VoxelGrid,
};

const J_SAT: f64 = 0.02;

/// A box of `half` mm around the axis, `length` mm long from `z = 0`.
fn uniform(half: f64, length: f64, (cells, layers): (usize, usize), stored: f64) -> VoxelGrid {
    let cell = Vec3::new(
        2.0 * half / cells as f64,
        2.0 * half / cells as f64,
        length / layers as f64,
    );
    VoxelGrid::sampled(Vec3::new(-half, -half, 0.0), cell, [cells, cells, layers], |_| stored).unwrap()
}

/// Squares of `n × n`, two tubes each, over `±half`, with the energy that
/// `fluence` (J/mm² across the light) puts into each by the mid-edge rule.
fn beam(
    half: f64,
    n: usize,
    (z0, z1): (f64, f64),
    slope: [f64; 2],
    fluence: impl Fn(f64, f64) -> f64,
) -> (Vec<TubePath>, Vec<f64>) {
    let h = 2.0 * half / n as f64;
    let secant = (1.0 + slope[0] * slope[0] + slope[1] * slope[1]).sqrt();
    let (mut tubes, mut energies) = (Vec::new(), Vec::new());
    for j in 0..n {
        for i in 0..n {
            let at = |a: usize, b: usize| [-half + (i + a) as f64 * h, -half + (j + b) as f64 * h];
            for corners in [[at(0, 0), at(1, 0), at(1, 1)], [at(0, 0), at(1, 1), at(0, 1)]] {
                tubes.push(TubePath {
                    from: corners.map(|[x, y]| Vec3::new(x, y, z0)),
                    to: corners.map(|[x, y]| Vec3::new(x + slope[0] * (z1 - z0), y + slope[1] * (z1 - z0), z1)),
                });
                let mean = (0..3)
                    .map(|c| {
                        let (p, q) = (corners[c], corners[(c + 1) % 3]);
                        fluence(0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]))
                    })
                    .sum::<f64>()
                    / 3.0;
                energies.push(mean * 0.5 * h * h / secant);
            }
        }
    }
    (tubes, energies)
}

fn total(energies: &[f64]) -> f64 {
    energies.iter().sum()
}

fn closes(before: f64, amplifier: &Amplifier, report: &PassReport) {
    let scale = before.abs() + report.input;
    assert!((before - amplifier.stored_energy() - report.extracted).abs() < 1e-13 * scale);
    assert!((report.input + report.extracted - report.absorbed - report.output).abs() < 1e-13 * scale);
}

#[test]
fn a_uniform_slab_is_the_closed_form_with_any_number_of_layers() {
    let (stored, length) = (0.0015, 30.0);
    let a = stored * length / J_SAT;
    for layers in [1, 7, 40] {
        for fluence in [1e-9, 1e-3, 0.02, 0.5] {
            let mut slab = Amplifier::new(uniform(1.0, length, (4, layers), stored), J_SAT, 0.0).unwrap();
            let before = slab.stored_energy();
            let (tubes, mut energies) = beam(1.0, 3, (0.0, length), [0.0; 2], |_, _| fluence);
            let report = slab.pass(&tubes, &mut energies).unwrap();
            let want = 4.0 * (fluence + J_SAT * extracted(a, fluence / J_SAT));
            assert!((report.output - want).abs() < 1e-13 * want, "{layers} {fluence}");
            assert!((total(&energies) - report.output).abs() < 1e-15 * want.max(1.0));
            assert!((report.peak_fluence - want / 4.0).abs() < 1e-13 * want);
            closes(before, &slab, &report);
            // Each column gave what the light in it gained.
            let given = (want / 4.0 - fluence) / length;
            let mean: f64 = slab.stored().values().iter().sum::<f64>() / slab.stored().values().len() as f64;
            assert!((stored - mean - given).abs() < 1e-15, "{layers} {fluence}");
        }
    }
}

#[test]
fn weak_light_sees_the_small_signal_gain_and_strong_light_takes_everything() {
    let a = 2.25;
    let run = |fluence: f64| {
        let mut slab = Amplifier::new(uniform(1.0, 30.0, (2, 10), 0.0015), J_SAT, 0.0).unwrap();
        let (tubes, mut energies) = beam(1.0, 2, (0.0, 30.0), [0.0; 2], |_, _| fluence);
        (slab.pass(&tubes, &mut energies).unwrap(), slab.stored_energy())
    };
    let (weak, _) = run(1e-12);
    assert!((weak.output / weak.input - f64::exp(a)).abs() < 1e-8);
    let (strong, left) = run(100.0 * J_SAT);
    assert!((strong.output - strong.input - 4.0 * a * J_SAT).abs() < 1e-13);
    assert!(left.abs() < 1e-13);
}

/// Tilted light runs a longer way and lights less of its own cross-section per
/// cell. Away from the beam's edge that is the closed form on the slanted path.
#[test]
fn slanted_light_uses_its_own_path_and_cross_section() {
    let (stored, length, fluence) = (0.0015, 10.0, 0.01);
    let slope = [0.3, -0.2];
    let secant = (1.0 + 0.09 + 0.04_f64).sqrt();
    let mut slab = Amplifier::new(uniform(12.0, length, (24, 20), stored), J_SAT, 0.0).unwrap();
    let before = slab.stored_energy();
    let (tubes, mut energies) = beam(8.0, 16, (0.0, length), slope, |_, _| fluence);
    let entered = energies.clone();
    let report = slab.pass(&tubes, &mut energies).unwrap();
    closes(before, &slab, &report);
    let want = 1.0 + J_SAT / fluence * extracted(stored * length * secant / J_SAT, fluence / J_SAT);
    // Two tubes near the middle, more than the drift away from every edge.
    for tube in [2 * (8 * 16 + 8), 2 * (8 * 16 + 8) + 1] {
        assert!((energies[tube] / entered[tube] - want).abs() < 1e-12 * want);
    }
}

#[test]
fn a_pulse_cut_in_two_takes_the_same_as_one() {
    let fluence = |x: f64, y: f64| 0.03 * f64::exp(-2.0 * (x * x + y * y));
    let grid = || uniform(2.0, 20.0, (16, 5), 0.002);
    // Tubes that stay inside their cells: 32 squares on 16 cells.
    let (tubes, whole) = beam(2.0, 32, (0.0, 20.0), [0.0; 2], fluence);
    let half: Vec<f64> = whole.iter().map(|e| 0.5 * e).collect();

    let mut one = Amplifier::new(grid(), J_SAT, 0.0).unwrap();
    let mut out = whole.clone();
    let report = one.pass(&tubes, &mut out).unwrap();

    let mut two = Amplifier::new(grid(), J_SAT, 0.0).unwrap();
    let mut slices = [half.clone(), half.clone()];
    let parts = two.pass_in_time(&tubes, &mut slices).unwrap();
    let sum = PassReport::total(&parts);
    assert!((sum.output - report.output).abs() < 1e-13 * report.output);
    // The front takes more than the tail.
    assert!(parts[0].extracted > 1.2 * parts[1].extracted);

    // Two calls are the same thing as two slices of one call.
    let mut calls = Amplifier::new(grid(), J_SAT, 0.0).unwrap();
    let mut again = [half.clone(), half];
    for slice in &mut again {
        calls.pass(&tubes, slice).unwrap();
    }
    for (a, b) in one.stored().values().iter().zip(two.stored().values()) {
        assert!((a - b).abs() < 1e-16);
    }
    for (a, b) in calls.stored().values().iter().zip(two.stored().values()) {
        assert!((a - b).abs() < 1e-16);
    }
    for (a, b) in again.iter().flatten().zip(slices.iter().flatten()) {
        assert!((a - b).abs() < 1e-15);
    }

    // Tubes across the cells' walls differ by the size of the cells.
    let difference = |cells: usize, squares: usize| {
        let store = || Amplifier::new(uniform(2.0, 20.0, (cells, 5), 0.002), J_SAT, 0.0).unwrap();
        let (tubes, mut whole) = beam(2.0, squares, (0.0, 20.0), [0.0; 2], fluence);
        let half: Vec<f64> = whole.iter().map(|e| 0.5 * e).collect();
        let one = store().pass(&tubes, &mut whole).unwrap().output;
        let two = store().pass_in_time(&tubes, &mut [half.clone(), half]).unwrap();
        (PassReport::total(&two).output / one - 1.0).abs()
    };
    let (coarse, fine) = (difference(16, 20), difference(32, 40));
    assert!(coarse < 1e-4 && fine < 0.4 * coarse, "{coarse} {fine}");
}

/// With a host loss the layers are a splitting of the differential equation, and
/// its error falls with the square of their thickness.
#[test]
fn layers_with_a_host_loss_converge_with_the_second_order() {
    for (fluence, want) in [
        (0.001, 4.430_141_534_647_1e-3),
        (0.01, 2.579_750_268_894_5e-2),
        (0.06, 7.199_671_481_433_7e-2),
    ] {
        let error = |layers: usize| {
            let mut slab = Amplifier::new(uniform(1.0, 40.0, (1, layers), 0.05 * J_SAT), J_SAT, 0.01).unwrap();
            let before = slab.stored_energy();
            let (tubes, mut energies) = beam(1.0, 1, (0.0, 40.0), [0.0; 2], |_, _| fluence);
            let report = slab.pass(&tubes, &mut energies).unwrap();
            closes(before, &slab, &report);
            assert!(report.absorbed > 0.0);
            (report.output / 4.0 - want) / want
        };
        let (coarse, middle, fine) = (error(10), error(20), error(40));
        assert!((coarse / middle - 4.0).abs() < 0.1, "{fluence}: {coarse} {middle}");
        assert!((middle / fine - 4.0).abs() < 0.03, "{fluence}: {middle} {fine}");
        assert!(fine.abs() < 1e-3);
        // Extrapolated to thin layers it is the solver's number.
        assert!((fine - (middle - fine) / 3.0).abs() < 2e-7, "{fluence}");
    }
}

/// Five passes back and forth with 5 % lost in between.
#[test]
fn a_flat_multipass_is_the_independent_recursion() {
    const OUT: [f64; 5] = [
        4.136_723_920_597_187e-3,
        1.210_653_640_035_105e-2,
        2.182_818_022_596_525e-2,
        2.651_402_074_930_518e-2,
        2.707_103_725_114_888e-2,
    ];
    let length = 25.0;
    let mut slab = Amplifier::new(uniform(1.0, length, (3, 8), 0.03 / length), J_SAT, 0.0).unwrap();
    let (there, mut energies) = beam(1.0, 4, (0.0, length), [0.0; 2], |_, _| 0.001);
    let back: Vec<TubePath> = there.iter().map(|t| TubePath { from: t.to, to: t.from }).collect();
    for (number, want) in OUT.iter().enumerate() {
        if number > 0 {
            energies.iter_mut().for_each(|e| *e *= 0.95);
        }
        let tubes = if number % 2 == 0 { &there } else { &back };
        let report = slab.pass(tubes, &mut energies).unwrap();
        assert!((report.output / 4.0 - want).abs() < 1e-13 * want, "pass {number}");
    }
    assert!((slab.stored_energy() / 4.0 - 6.996_896_840_401_889e-4).abs() < 1e-15);
}

/// The same with a Gaussian beam: the grid's error falls with the square of the
/// cell size.
#[test]
fn a_gaussian_multipass_converges_to_the_recursion_per_radius() {
    const OUT: [f64; 3] = [7.982_374_550_257e-2, 2.198_434_895_170e-1, 4.266_208_072_384e-1];
    let peak = 2.0 * 0.02 / (core::f64::consts::PI * 4.0);
    let errors = |cells: usize| {
        let mut slab = Amplifier::new(uniform(8.0, 25.0, (cells, 3), 0.03 / 25.0), J_SAT, 0.0).unwrap();
        let (tubes, mut energies) = beam(8.0, 2 * cells, (0.0, 25.0), [0.0; 2], |x, y| {
            peak * f64::exp(-0.5 * (x * x + y * y))
        });
        OUT.map(|want| {
            let report = slab.pass(&tubes, &mut energies).unwrap();
            energies.iter_mut().for_each(|e| *e *= 0.95);
            report.output / want - 1.0
        })
    };
    let (coarse, middle, fine) = (errors(32), errors(64), errors(128));
    for ((a, b), c) in coarse.iter().zip(&middle).zip(&fine) {
        assert!((a / b - 4.0).abs() < 0.1 && (b / c - 4.0).abs() < 0.03, "{a} {b} {c}");
        // Without the second order, what is left is of the fourth.
        let (first, second) = (b - (a - b) / 3.0, c - (b - c) / 3.0);
        assert!((first / second - 16.0).abs() < 2.0, "{first} {second}");
        assert!(second.abs() < 2e-6 && c.abs() < 1e-3, "{second} {c}");
    }
}

/// NASA Contractor Report 178144 (Laughman, Capuano, Wayne, "NASA Lidar System
/// Support and MOPA Technology Demonstration", 1986, NTRS 19860020664): a CO₂
/// amplifier with a saturation fluence of 500 mJ/cm² and 0.03/cm over 48 cm.
#[test]
fn a_published_amplifier_is_reproduced() {
    let j_sat = 0.005;
    let slab = |side: f64, passes: f64, cells: usize| {
        let gain = 0.003 * passes;
        Amplifier::new(uniform(0.5 * side, 480.0, (cells, 4), gain * j_sat), j_sat, 0.0).unwrap()
    };
    let flat = |area_cm2: f64, passes: f64, input_mj: f64| {
        let side = 10.0 * area_cm2.sqrt();
        let fluence = input_mj * 1e-3 / (side * side);
        let (tubes, mut energies) = beam(0.5 * side, 2, (0.0, 480.0), [0.0; 2], |_, _| fluence);
        1e3 * slab(side, passes, 2).pass(&tubes, &mut energies).unwrap().output
    };
    // Page 6: the first pass, printed to the millijoule.
    for (input, printed) in [(20.0, 76.0), (30.0, 108.0), (40.0, 138.0), (50.0, 166.0)] {
        assert!((flat(0.52, 1.0, input) - printed).abs() < 0.5, "{input}");
    }
    // The second and third pass taken as one of twice the length, net of input.
    // The third value is printed as 945 mJ; the report's own formula gives 946.5.
    for (input, printed, digit) in [
        (76.0, 688.0, 0.5),
        (108.0, 836.0, 1.0),
        (138.0, 945.0, 1.6),
        (166.0, 1030.0, 5.0),
    ] {
        assert!((flat(1.33, 2.0, input) - input - printed).abs() < digit, "{input}");
    }

    // The table with Gaussian light, 42 mJ at w = 0.286 cm cut off at 2w and 3 %
    // absorbed: 125 mJ calculated, 130 mJ measured.
    let w = 2.86;
    let peak = 2.0 * 0.042 / (core::f64::consts::PI * w * w);
    let (tubes, mut energies) = beam(2.0 * w, 96, (0.0, 480.0), [0.0; 2], |x, y| {
        let r2 = (x * x + y * y) / (w * w);
        if r2 <= 4.0 { peak * f64::exp(-2.0 * r2) } else { 0.0 }
    });
    let output = 0.97e3 * slab(4.0 * w, 1.0, 96).pass(&tubes, &mut energies).unwrap().output;
    assert!((output - 125.06).abs() < 0.1, "{output}");
}

#[test]
fn an_absorber_bleaches() {
    let mut slab = Amplifier::new(uniform(1.0, 10.0, (2, 5), -0.004), J_SAT, 0.0).unwrap();
    let before = slab.stored_energy();
    let (tubes, energies) = beam(1.0, 2, (0.0, 10.0), [0.0; 2], |_, _| 0.03);
    let mut first = energies.clone();
    let one = slab.pass(&tubes, &mut first).unwrap();
    closes(before, &slab, &one);
    assert!(one.extracted < 0.0);
    let mut second = energies;
    let two = slab.pass(&tubes, &mut second).unwrap();
    assert!(two.output > one.output && two.output < two.input);
}

#[test]
fn the_store_follows_the_pump_and_the_cross_sections() {
    let grid = Saturation {
        fluence_j_per_mm2: Some(J_SAT),
        corner_mm: Vec3::new(-2.0, -2.0, 0.0),
        cell_mm: Vec3::new(0.25, 0.25, 1.0),
        counts: [16, 16, 10],
    };
    // Weak light on the axis of a pump that decays along z: the chord integral.
    let pump = Pump::shape(
        Across::Flat,
        Along::BeerLambert {
            absorption_per_mm: 0.2,
            direction: Vec3::z(),
            entrance_mm: Vec3::zeros(),
        },
    )
    .unwrap();
    let medium = GainMedium::small_signal(0.1, pump)
        .unwrap()
        .with_host_loss(HostLoss::PerMm(0.003))
        .unwrap()
        .with_saturation(grid)
        .unwrap();
    let mut store = Amplifier::pumped(&medium, 1064.0, 0.0).unwrap();
    let (tubes, mut energies) = beam(1.0, 2, (0.0, 10.0), [0.0; 2], |_, _| 1e-14);
    let report = store.pass(&tubes, &mut energies).unwrap();
    let chord = medium
        .pass(&Vec3::zeros(), &Vec3::new(0.0, 0.0, 10.0), 1064.0, 0.0)
        .unwrap();
    assert!((chord.gain - 0.5 * (1.0 - f64::exp(-2.0))).abs() < 1e-13);
    assert!((report.output / report.input / chord.factor() - 1.0).abs() < 1e-7);

    // hν/(σ_e + σ_a), and g = σ_e·N₂ − σ_a·N₁.
    let sections = CrossSections::from_cm2(vec![1000.0, 1100.0], &[1e-21, 1e-21], &[2e-20, 2e-20]).unwrap();
    let spectral = GainMedium::spectral(sections.into(), 1e17, 3e17, Pump::flat())
        .unwrap()
        .with_saturation(Saturation {
            fluence_j_per_mm2: None,
            ..grid
        })
        .unwrap();
    let store = Amplifier::pumped(&spectral, 1050.0, 0.0).unwrap();
    let photon = 6.626_070_15e-34 * 299_792_458.0 / 1050e-9;
    assert!((store.saturation_fluence() / (photon / 2.1e-18) - 1.0).abs() < 1e-13);
    let g = 1e-19 * 1e17 - 2e-18 * 3e17;
    assert!((store.stored().values()[0] / (g * photon / 2.1e-18) - 1.0).abs() < 1e-13);
    assert!(Amplifier::pumped(&spectral, 1200.0, 0.0).is_err());
}

#[test]
fn what_makes_no_sense_is_refused() {
    let grid = Saturation {
        fluence_j_per_mm2: None,
        corner_mm: Vec3::zeros(),
        cell_mm: Vec3::new(1.0, 1.0, 1.0),
        counts: [1, 1, 1],
    };
    let small = GainMedium::small_signal(0.1, Pump::flat()).unwrap();
    assert!(small.clone().with_saturation(grid).is_err());
    let given = Saturation {
        fluence_j_per_mm2: Some(1.0),
        ..grid
    };
    assert!(
        small
            .clone()
            .with_saturation(Saturation {
                counts: [0, 1, 1],
                ..given
            })
            .is_err()
    );
    assert!(GainMedium::per_pass(2.0).unwrap().with_saturation(given).is_err());
    assert!(matches!(
        Amplifier::pumped(&small, 1064.0, 0.0),
        Err(GainError::Unsupported(_))
    ));
    let saturating = small.with_saturation(given).unwrap();
    assert!(saturating.require_small_signal("rod").is_err());
    assert!(Amplifier::pumped(&saturating, 1064.0, -1e-6).is_err());
    assert!(Amplifier::new(uniform(1.0, 1.0, (1, 1), 1.0), 0.0, 0.0).is_err());
    assert!(Amplifier::new(uniform(1.0, 1.0, (1, 1), 1.0), 1.0, -0.1).is_err());

    let mut slab = Amplifier::new(uniform(1.0, 1.0, (1, 1), 1.0), 1.0, 0.0).unwrap();
    let fresh = slab.clone();
    let (mut tubes, energies) = beam(1.0, 1, (0.0, 1.0), [0.0; 2], |_, _| 1.0);
    assert!(slab.pass(&tubes, &mut [1.0]).is_err());
    assert!(slab.pass(&tubes, &mut [1.0, f64::NAN]).is_err());
    assert!(slab.pass(&tubes, &mut [1.0, -1.0]).is_err());
    let turned = tubes[1];
    tubes[1] = TubePath {
        from: turned.to,
        to: turned.from,
    };
    assert!(matches!(
        slab.pass(&tubes, &mut energies.clone()),
        Err(GainError::Unsupported(_))
    ));
    assert_eq!(slab, fresh);
}
