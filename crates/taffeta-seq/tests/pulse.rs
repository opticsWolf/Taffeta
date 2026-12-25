//! A saturating element in a sequential system: the passes in order, the
//! surfaces in between, and the ledger.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use std::sync::Arc;

use taffeta_core::coating::IdealCoating;
use taffeta_core::fresnel::Index;
use taffeta_core::interaction::{PassThrough, Reflective, Refractive};
use taffeta_core::irradiance::TubeMesh;
use taffeta_core::material::{Constant, Vacuum};
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Aperture, Conic, Material, Ray, Surface, Vec3};
use taffeta_gain::saturation::extracted;
use taffeta_gain::{Amplifier, GainMedium, HostLoss, PlacedGain, Pump, Saturation};
use taffeta_seq::system::{ResolvedSystem, SeqSurface, SequentialSystem};
use taffeta_seq::{
    AmplifiedPulse, GapBody, Pulse, SeqError, SystemGain, amplify, pumped_stores, trace_polarized_with_gain,
    trace_with_gain,
};

const NM: f64 = 1064.0;
const ROD: f64 = 25.0;
const J_SAT: f64 = 0.02;
/// Stored fluence of the whole rod, J/mm².
const STORED: f64 = 0.03;

fn doped() -> Arc<dyn Material> {
    Arc::new(Constant {
        name: "doped".into(),
        index: Index::new(1.82, 0.0),
    })
}

fn row(surface: Surface, medium: Arc<dyn Material>, gap: f64) -> SeqSurface {
    SeqSurface::new(surface, medium, gap)
}

fn plane() -> Arc<Conic> {
    Arc::new(Conic::plane())
}

/// A face that reflects `r` of the light.
fn face(r: f64) -> Surface {
    Surface::new(plane(), Arc::new(Refractive::default())).with_coating(Arc::new(IdealCoating::splitter(r)))
}

fn resolved(rows: Vec<SeqSurface>) -> ResolvedSystem {
    let mut system = SequentialSystem::vacuum();
    for row in rows {
        system.push(row);
    }
    system.resolve().unwrap()
}

/// `passes` crossings of one rod between two mirrors. Each surface but the
/// mirrors takes `r`.
fn multipass(passes: usize, r: f64) -> (ResolvedSystem, Vec<usize>) {
    let (mut rows, mut gaps) = (Vec::new(), Vec::new());
    for pass in 0..passes {
        let sign = if pass % 2 == 0 { 1.0 } else { -1.0 };
        gaps.push(rows.len());
        rows.push(row(face(r), doped(), sign * ROD));
        rows.push(row(face(r), Arc::new(Vacuum), sign * 5.0));
        if pass + 1 < passes {
            let mirror = Surface::new(plane(), Arc::new(Reflective::default()));
            rows.push(row(mirror, Arc::new(Vacuum), -sign * 5.0));
        }
    }
    let end = Surface::new(plane(), Arc::new(PassThrough));
    rows.push(row(end, Arc::new(Vacuum), 0.0));
    (resolved(rows), gaps)
}

fn medium(cells: usize, half: f64) -> GainMedium {
    let side = 2.0 * half / cells as f64;
    GainMedium::small_signal(STORED / J_SAT / ROD, Pump::flat())
        .unwrap()
        .with_host_loss(HostLoss::None)
        .unwrap()
        .with_saturation(Saturation {
            fluence_j_per_mm2: Some(J_SAT),
            corner_mm: Vec3::new(-half, -half, 0.0),
            cell_mm: Vec3::new(side, side, ROD / 5.0),
            counts: [cells, cells, 5],
        })
        .unwrap()
}

fn rod(system: &ResolvedSystem, gaps: &[usize], medium: GainMedium) -> SystemGain {
    let body = GapBody::at_entrance(system, gaps).unwrap();
    SystemGain::new(system)
        .fill(PlacedGain::new("rod", Arc::new(medium), body.frame), gaps)
        .unwrap()
}

/// `n × n` rays over `±half`.
fn pulse(n: usize, half: f64, direction: Vec3, fluence: impl Fn(&Vec3) -> f64) -> Pulse {
    let at = |i: usize| half * (2.0 * i as f64 / (n - 1) as f64 - 1.0);
    let rays = (0..n * n)
        .map(|v| Ray::new(Vec3::new(at(v % n), at(v / n), -3.0), direction, NM, 1.0).unwrap())
        .collect();
    Pulse::new(rays, &TubeMesh::rectangular(n, n), fluence).unwrap()
}

fn closes(result: &AmplifiedPulse, before: f64, stores: &[Amplifier]) {
    let left = result.input + result.extracted - result.output - result.absorbed - result.surfaces - result.clipped;
    assert!(left.abs() < 1e-12 * (result.input + before), "{left}");
    let after: f64 = stores.iter().map(Amplifier::stored_energy).sum();
    assert!((before - after - result.extracted).abs() < 1e-12 * before);
}

/// The numbers of `taffeta-gain/docs/saturation_reference.py`: 5 % are lost
/// between two passes.
#[test]
fn a_folded_multipass_is_the_independent_recursion() {
    const OUT: [f64; 5] = [
        4.136_723_920_597_187e-3,
        1.210_653_640_035_105e-2,
        2.182_818_022_596_525e-2,
        2.651_402_074_930_518e-2,
        2.707_103_725_114_888e-2,
    ];
    // Two faces between the passes that keep 95 % together.
    let kept = 0.95f64.sqrt();
    let (system, gaps) = multipass(5, 1.0 - kept);
    let hot = rod(&system, &gaps, medium(4, 1.0));
    let mut stores = pumped_stores(&system, &hot, NM).unwrap();
    let before = stores[0].stored_energy();
    let light = pulse(5, 1.0, Vec3::z(), |_| 0.001 / kept);
    let result = amplify(&system, &light, &hot, &mut stores).unwrap();
    assert_eq!(result.passes.len(), 5);
    for (pass, want) in result.passes.iter().zip(OUT) {
        assert!((pass.total().output / 4.0 - want).abs() < 1e-12 * want);
    }
    assert!((result.output / 4.0 - OUT[4] * kept).abs() < 1e-14);
    assert!((stores[0].stored_energy() / 4.0 - 6.996_896_840_401_889e-4).abs() < 1e-14);
    closes(&result, before, &stores);

    // The rays behind the system share the energy of the triangles.
    let shared: f64 = result.rays.iter().flatten().map(|r| r.energy).sum();
    assert!((shared - result.output).abs() < 1e-14);
}

#[test]
fn weak_light_is_the_small_signal_trace_and_polarization_counts() {
    // Bare faces, met at an angle, so that s and p lose differently.
    let bare = || Surface::new(plane(), Arc::new(Refractive::default()));
    let system = resolved(vec![row(bare(), doped(), ROD), row(bare(), Arc::new(Vacuum), 1.0)]);
    let direction = Vec3::new(0.8, 0.0, 1.0).normalize();
    let small = GainMedium::small_signal(STORED / J_SAT / ROD, Pump::flat())
        .unwrap()
        .with_host_loss(HostLoss::None)
        .unwrap();
    let weak = pulse(5, 1.0, direction, |_| 1e-13);
    let chief = Ray::new(Vec3::new(0.0, 0.0, -3.0), direction, NM, 1.0).unwrap();
    let hot = rod(&system, &[0], medium(20, 40.0));
    let cold = rod(&system, &[0], small);
    let ratio = |light: &Pulse| {
        let mut stores = pumped_stores(&system, &hot, NM).unwrap();
        let result = amplify(&system, light, &hot, &mut stores).unwrap();
        result.output / result.input
    };
    let scalar = trace_with_gain(&system, &chief, &cold).unwrap().trace.exit.energy;
    assert!((ratio(&weak) / scalar - 1.0).abs() < 1e-9);
    let mut seen = Vec::new();
    for state in [
        JonesVector::from_sp(Index::new(1.0, 0.0), Index::new(0.0, 0.0)),
        JonesVector::from_sp(Index::new(0.0, 0.0), Index::new(1.0, 0.0)),
    ] {
        let want = trace_polarized_with_gain(&system, &chief, &state, &cold).unwrap();
        let want = want.trace.transmission();
        let got = ratio(&weak.clone().with_state(state));
        assert!((got / want - 1.0).abs() < 1e-9, "{got} {want}");
        seen.push(got);
    }
    assert!(seen[1] > 1.05 * seen[0]);
}

#[test]
fn a_second_pulse_and_a_second_slice_find_what_is_left() {
    let (system, gaps) = multipass(1, 0.0);
    let hot = rod(&system, &gaps, medium(4, 1.0));
    let light = pulse(5, 1.0, Vec3::z(), |_| 1.0).with_energy(0.08).unwrap();
    assert!((light.energy() - 0.08).abs() < 1e-15);

    let mut stores = pumped_stores(&system, &hot, NM).unwrap();
    let whole = amplify(&system, &light, &hot, &mut stores).unwrap();
    let want = 4.0 * J_SAT * extracted(STORED / J_SAT, 0.02 / J_SAT);
    assert!((whole.extracted - want).abs() < 1e-13);

    let cut = light.clone().in_time(&[1.0, 3.0]).unwrap();
    let mut sliced = pumped_stores(&system, &hot, NM).unwrap();
    let parts = amplify(&system, &cut, &hot, &mut sliced).unwrap();
    assert!((parts.output - whole.output).abs() < 1e-13);
    let [front, tail] = [0, 1].map(|s| &parts.passes[0].slices[s]);
    assert!((front.input - 0.02).abs() < 1e-15);
    assert!(front.output / front.input > tail.output / tail.input);

    // Two pulses, one after the other, with the same energies.
    let mut twice = pumped_stores(&system, &hot, NM).unwrap();
    let first = amplify(&system, &light.clone().with_energy(0.02).unwrap(), &hot, &mut twice).unwrap();
    let second = amplify(&system, &light.with_energy(0.06).unwrap(), &hot, &mut twice).unwrap();
    assert!((first.output - front.output).abs() < 1e-14);
    assert!((second.output - tail.output).abs() < 1e-14);
    assert!((twice[0].stored_energy() - sliced[0].stored_energy()).abs() < 1e-14);
}

/// An aperture takes the triangles whose corners it stops, before or after they
/// were amplified.
#[test]
fn clipped_light_is_booked_where_it_ends() {
    let stop = |rows_before: bool| {
        let edge = Surface::new(plane(), Arc::new(PassThrough)).with_aperture(Aperture::circular(0.8));
        let edge = row(edge, Arc::new(Vacuum), 2.0);
        let rod = [row(face(0.0), doped(), ROD), row(face(0.0), Arc::new(Vacuum), 2.0)];
        let rows: Vec<SeqSurface> = if rows_before {
            core::iter::once(edge).chain(rod).collect()
        } else {
            rod.into_iter().chain(core::iter::once(edge)).collect()
        };
        let system = resolved(rows);
        let hot = self::rod(&system, &[usize::from(rows_before)], medium(4, 1.0));
        let mut stores = pumped_stores(&system, &hot, NM).unwrap();
        let before = stores[0].stored_energy();
        let result = amplify(&system, &pulse(21, 1.0, Vec3::z(), |_| 0.01), &hot, &mut stores).unwrap();
        closes(&result, before, &stores);
        assert!(result.rays.iter().any(Option::is_none));
        result
    };
    let (before, after) = (stop(true), stop(false));
    assert!(before.clipped > 0.0 && before.clipped < before.input);
    assert!((before.passes[0].total().input + before.clipped - before.input).abs() < 1e-15);
    assert!((after.passes[0].total().input - after.input).abs() < 1e-15);
    assert!(after.clipped > 2.0 * before.clipped);
    assert!(after.extracted > before.extracted);
}

#[test]
fn a_sampled_fluence_is_the_mean_of_the_corners() {
    let rays = pulse(3, 1.0, Vec3::new(0.3, 0.0, 1.0), |_| 1.0).rays().to_vec();
    let mesh = TubeMesh::rectangular(3, 3);
    // Linear in x, so the mean of the corners is the mean over the triangle.
    let linear = |p: &Vec3| 2.0 + p.x;
    let values: Vec<f64> = rays.iter().map(|ray| linear(&ray.origin)).collect();
    let sampled = Pulse::sampled(rays.clone(), &mesh, &values).unwrap().energy();
    let exact = Pulse::new(rays.clone(), &mesh, linear).unwrap().energy();
    // Two by two millimetres, seen under the slant of the light.
    let expected = 2.0 * 4.0 / 1.09_f64.sqrt();
    assert!((sampled - expected).abs() < 1e-14 * expected, "{sampled} {expected}");
    assert!((sampled - exact).abs() < 1e-14 * expected);
    assert!(Pulse::sampled(rays, &mesh, &values[1..]).is_err());
}

#[test]
fn what_does_not_fit_is_refused() {
    let (system, gaps) = multipass(1, 0.0);
    let hot = rod(&system, &gaps, medium(4, 1.0));
    let light = pulse(3, 1.0, Vec3::z(), |_| 0.01);

    // Single rays do not know the fluence.
    let message = trace_with_gain(&system, &light.rays()[0], &hot)
        .unwrap_err()
        .to_string();
    assert!(message.contains("saturates"), "{message}");
    assert!(trace_polarized_with_gain(&system, &light.rays()[0], &JonesVector::linear_at(0.0), &hot).is_err());

    // Nor does a constant factor know a store.
    let constant = rod(&system, &gaps, GainMedium::per_pass(2.0).unwrap());
    assert!(matches!(pumped_stores(&system, &constant, NM), Err(SeqError::Gain(_))));

    assert!(amplify(&system, &light, &hot, &mut []).is_err());
    assert!(Pulse::new(light.rays().to_vec(), &TubeMesh::rectangular(2, 2), |_| 1.0).is_err());
    assert!(Pulse::new(light.rays().to_vec(), &TubeMesh::rectangular(3, 3), |_| -1.0).is_err());
    let mut colours = light.rays().to_vec();
    colours[3].wavelength_nm = 1030.0;
    assert!(Pulse::new(colours, &TubeMesh::rectangular(3, 3), |_| 1.0).is_err());
    assert!(light.clone().with_energy(f64::NAN).is_err());
    assert!(light.clone().in_time(&[]).is_err());
    assert!(light.in_time(&[1.0, -1.0]).is_err());
}
