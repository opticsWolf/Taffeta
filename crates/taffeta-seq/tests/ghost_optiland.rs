// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Every ghost of two lenses against Optiland 0.7.1.
//!
//! `docs/optiland_ghost_oracle.py` unfolds each ghost by hand and has Optiland
//! trace one skew ray through it, polarized, with Optiland's Fresnel
//! coatings. It prints the tables below.

use taffeta_core::material::MaterialLibrary;
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Ray, Vec3};
use taffeta_seq::analysis::{GhostPath, fourth_order_ghost_system, ghost_system};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::polarized::trace_polarized_field;
use taffeta_seq::system::SequentialSystem;

const NM: f64 = 587.5618;

/// First and second reflection, then `x`, `y`, `L`, `M` at the image and the
/// power for light launched along `x` and along `y`.
type Expected = ((usize, usize), [f64; 6]);

/// The doublet, for the ray through (3, 6) mm with `L = 0.15`, `M = −0.25`.
#[rustfmt::skip]
const DOUBLET: [Expected; 3] = [
    ((1, 0), [-33.75759250148, -105.7036463526, -0.2438908101803, -0.7148065415768, 1.993452940558e-04, 3.068753515457e-05]),
    ((2, 0), [-12.10045454362, -53.79957609574, -0.1396858255377, -0.4846956929896, 0.003461059721706, 0.001531399265514]),
    ((2, 1), [34.88602015259, -10.05195899995, 0.3030301897069, -0.134611142863, 1.611151810848e-04, 1.139721880365e-04]),
];

/// The triplet, for the ray through (0.6, 1.1) mm with `L = 0.05`, `M = −0.08`.
#[rustfmt::skip]
const TRIPLET: [Expected; 15] = [
    ((1, 0), [-2.960399180468, -9.547104283191, -0.05922304966516, -0.1561980675352, 0.002311440325595, 0.002133997070143]),
    ((2, 0), [-5.03379730087, -4.708987657807, -0.08629548588346, -0.06026551325323, 0.002030240503733, 0.001928241567939]),
    ((2, 1), [-1.075252982863, -8.07825137169, -0.02971517838006, -0.1274552897717, 0.002306295919722, 0.002137418006937]),
    ((3, 0), [-2.550178096716, -1.271107191668, -0.09397666910987, -0.006452263069689, 0.001784116488213, 0.001741700725547]),
    ((3, 1), [17.88812438925, -5.980819435953, 0.2451680297408, -0.08772891350703, 0.001942040382816, 0.001967506500719]),
    ((3, 2), [17.34683756179, -4.299578596611, 0.2790673818491, -0.0751071852359, 0.002083433555395, 0.00233772866737]),
    ((4, 0), [-4.388152207106, 0.2513362552566, -0.1205535325845, 0.03037713077087, 0.001598100906799, 0.001546443212722]),
    ((4, 1), [15.74682401228, -9.570685758054, 0.210794320201, -0.1346586585696, 0.001765036208742, 0.001723892550696]),
    ((4, 2), [17.0164387254, -8.627403636745, 0.2667581029974, -0.1413004134844, 0.001932138880747, 0.001998765695375]),
    ((4, 3), [-1.006286830272, -2.96063920483, -0.05279977379226, -0.05298795402212, 0.002243670061846, 0.002199471639601]),
    ((5, 0), [-3.446271363206, 1.528387113626, -0.0308078722204, 0.04355035894802, 0.001397039245996, 0.001405454072699]),
    ((5, 1), [-10.77355031941, -5.687016905435, -0.1616176459032, -0.07575239918805, 0.00154307278343, 0.00159725385697]),
    ((5, 2), [-7.10272315756, -6.071060529268, -0.1323025387698, -0.09858426205197, 0.001725008445127, 0.001802402849607]),
    ((5, 3), [-9.170220659204, 0.1616458765002, -0.1940432465621, 0.01465245992032, 0.001893796824944, 0.002065401046789]),
    ((5, 4), [-8.72200113391, -1.098119419421, -0.2048869555994, -0.01398650869874, 0.002135902724758, 0.002312419553785]),
];

/// Both round trips, then the numbers of [`Expected`].
type Fourth = ((usize, usize), (usize, usize), [f64; 6]);

/// The doublet's fourth-order ghosts with both round trips, for the triplet's ray.
#[rustfmt::skip]
const DOUBLET_FOURTH: [Fourth; 8] = [
    ((1, 0), (1, 0), [-9.333939938846, -8.539374806401, -0.09447761780089, -0.07540007690522, 9.566475624069e-09, 8.632305730993e-09]),
    ((1, 0), (2, 0), [-6.24896885555, -8.093886687857, -0.06388145091671, -0.06625880761239, 2.568028519907e-07, 2.238257881304e-07]),
    ((1, 0), (2, 1), [-2.221298135894, -19.79041053457, -0.02682160051578, -0.1925948068333, 1.474234891159e-08, 1.263099426532e-08]),
    ((2, 0), (1, 0), [-10.80732680108, -5.268984245471, -0.112607130056, -0.04536970179748, 2.446744607547e-07, 2.347428399378e-07]),
    ((2, 0), (2, 0), [-6.53381329939, -5.239673330933, -0.07166340484449, -0.04170502257739, 6.558561372944e-06, 6.097819543947e-06]),
    ((2, 0), (2, 1), [2.61848965662, -13.96693800411, 0.01824931432168, -0.1366768972501, 3.758912662792e-07, 3.448605504186e-07]),
    ((2, 1), (2, 0), [1.284218983232, -7.314843747402, -0.001434808714676, -0.07203179492952, 3.660972139679e-07, 3.545992072936e-07]),
    ((2, 1), (2, 1), [15.34006842968, -5.509468885761, 0.145342113846, -0.05891485153203, 2.063740161243e-08, 2.039450139536e-08]),
];

fn lens(rows: &[(f64, f64, f64)]) -> SequentialSystem {
    let mut builder = SystemBuilder::new();
    for (k, &(radius, gap, index)) in rows.iter().enumerate() {
        let row = Row::new(radius, gap).index(index);
        builder = builder.row(if k == 0 { row.semi_diameter(20.0).stop() } else { row });
    }
    let image = rows.last().expect("rows").1;
    builder
        .build(&MaterialLibrary::new())
        .expect("builds")
        .with_image_plane(image, None)
        .expect("image")
}

fn second_order(system: &SequentialSystem, table: &[Expected]) -> Vec<(SequentialSystem, [f64; 6])> {
    table
        .iter()
        .map(|&((first, second), want)| (ghost_system(system, GhostPath { first, second }).expect("ghost"), want))
        .collect()
}

/// Traces the ray through every ghost and compares it with Optiland's.
fn check(name: &str, (x, y, l, m): (f64, f64, f64, f64), table: &[(SequentialSystem, [f64; 6])]) {
    let k = Vec3::new(l, m, (1.0 - l * l - m * m).sqrt());
    let origin = Vec3::new(x, y, 0.0) - k * (10.0 / k.z);
    let ray = Ray::new(origin, k, NM, 1.0).expect("ray");
    // The launch axes of `GhostOptions::polarization`, which are Optiland's.
    let along_x = (Vec3::x() - k * k.x).normalize();
    let along_y = k.cross(&along_x);
    let (mut place, mut power) = (0.0_f64, 0.0_f64);
    for (index, (ghost, want)) in table.iter().enumerate() {
        let ghost = ghost.resolve().expect("resolves");
        for (state, want_power) in [
            (JonesVector::linear_horizontal(), want[4]),
            (JonesVector::linear_vertical(), want[5]),
        ] {
            let field = state.to_field(&along_x, &along_y);
            let traced = trace_polarized_field(&ghost, &ray, &field).expect("trace");
            assert!(traced.is_complete(&ghost), "{name}, ghost {index}");
            let hit = traced.trace.record_at_image(&ghost).expect("image");
            let got = [hit.point.x, hit.point.y, hit.incoming.x, hit.incoming.y];
            for (got, want) in got.iter().zip(want) {
                place = place.max((got - want).abs());
            }
            power = power.max((traced.power() / want_power - 1.0).abs());
        }
    }
    println!("{name}: worst place or direction {place:.1e}, worst relative power {power:.1e}");
    assert!(place < 1e-9, "{name}: {place}");
    assert!(power < 1e-10, "{name}: {power}");
}

#[test]
fn a_doublets_ghosts_are_optilands() {
    let system = lens(&[(61.0, 6.0, 1.5168), (-44.0, 2.5, 1.6727), (-130.0, 95.0, 1.0)]);
    check("doublet", (3.0, 6.0, 0.15, -0.25), &second_order(&system, &DOUBLET));
    let fourth: Vec<_> = DOUBLET_FOURTH
        .iter()
        .map(|&(one, two, want)| {
            let path = |(first, second)| GhostPath { first, second };
            let ghost = fourth_order_ghost_system(&system, path(one), path(two)).expect("ghost");
            (ghost, want)
        })
        .collect();
    check("doublet, fourth order", (0.6, 1.1, 0.05, -0.08), &fourth);
}

#[test]
fn a_triplets_ghosts_are_optilands() {
    let system = lens(&[
        (30.0189, 4.0, 1.62041),
        (-63.0945, 4.21698, 1.0),
        (-18.2466, 4.0, 1.62004),
        (31.338, 2.17393, 1.0),
        (623.507, 4.0, 1.62041),
        (-16.4225, 43.5928, 1.0),
    ]);
    check("triplet", (0.6, 1.1, 0.05, -0.08), &second_order(&system, &TRIPLET));
}
