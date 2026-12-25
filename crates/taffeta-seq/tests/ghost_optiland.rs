// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Every ghost of two lenses, and ghosts of two mirror systems, against Optiland 0.7.1.
//!
//! `docs/optiland_ghost_oracle.py` unfolds each ghost by hand and has Optiland
//! trace one skew ray through it, polarized, with Optiland's Fresnel
//! coatings. It prints the tables below.

use std::sync::Arc;

use taffeta_core::coating::FresnelCoating;
use taffeta_core::material::{Constant, MaterialLibrary};
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Ray, Vec3};
use taffeta_seq::analysis::{
    GhostOptions, GhostPath, GhostRoute, RouteAnalysis, RouteEvent, fourth_order_ghost_system, ghost_system,
    route_system,
};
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

/// The telescope's ghosts for the ray through (18, 9) mm with `L = 0.004`, `M = −0.007`:
/// the parts the light meets, those it turns back at with a minus sign.
#[rustfmt::skip]
const TELESCOPE: [(&str, [f64; 6]); 5] = [
    ("0 1 -2 -3 4 -5 -4 5", [3.352593865692e-01, -3.139371884831e+00, -4.684966761213e-02, -4.450724210145e-02, 1.929229754283e-04, 1.950158318385e-04]),
    ("0 -1 -0 1 -2 -3 4 5", [-4.402926621358e+00, -5.416143885544e+00, -7.890203655994e-02, -6.026554737112e-02, 1.927620353342e-04, 1.951231498311e-04]),
    ("0 1 -2 -3 -4 -3 4 5", [-1.417586740252e+01, -2.386325584599e+01, -1.046373589256e-01, -1.647157102128e-01, 1.648588675399e-03, 1.663246686883e-03]),
    ("0 1 -2 -3 4 -5 4 -3 4 5", [-1.474653903070e+01, -2.441087423882e+01, -1.081359691652e-01, -1.680186475502e-01, 1.512503090141e-03, 1.525884700399e-03]),
    ("0 1 -2 -1 -2 -3 4 5", [-5.603647540334e+01, -2.880049980238e+01, -3.522178370946e-01, -1.781348608346e-01, 1.599864011400e-03, 1.710268024304e-03]),
];

/// The Mangin mirror's, for the ray through (12, 7) mm in the same direction.
#[rustfmt::skip]
const MANGIN: [(&str, [f64; 6]); 3] = [
    ("-0", [-6.543470558510e+00, -4.935032809328e+00, -1.552717688534e-01, -9.998841865390e-02, 4.200380964197e-02, 4.232785157027e-02]),
    ("0 -1 -0 -1 0", [9.985320596712e+00, 4.553581726468e+00, -1.603782328569e-02, -1.853015506652e-02, 1.588141170102e-03, 1.587682209402e-03]),
    ("0 -1 -0 -1 -0 -1 0", [1.884076978352e+01, 9.518110239204e+00, 5.067714797618e-02, 1.965687630076e-02, 1.348556942418e-05, 1.364501723653e-05]),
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

/// The ghosts of a mirror system the table names. `parts` gives each row its part.
fn mirror_ghosts(rows: Vec<Row>, parts: &[usize], table: &[(&str, [f64; 6])]) -> Vec<(SequentialSystem, [f64; 6])> {
    let builder = rows.into_iter().fold(SystemBuilder::new(), SystemBuilder::row);
    let mut system = builder.build(&MaterialLibrary::new()).expect("builds");
    // A mirror of dense glass tells s from p.
    for row in &mut system.surfaces {
        if row.surface.interaction.is_reflective() {
            row.surface.coating = Some(Arc::new(FresnelCoating));
            row.medium_after = Arc::new(Constant::real("mirror", 4.0));
        }
    }
    let options = GhostOptions {
        pupil_radius_mm: Some(1.0),
        ..GhostOptions::default()
    };
    let analysis = RouteAnalysis::compute(&system, NM, &options).expect("analysis");
    let way = |route: &GhostRoute| {
        let steps = route.steps().iter().filter_map(|step| match step.event {
            RouteEvent::Transmit => Some(format!("{}", parts[step.surface])),
            RouteEvent::Mirror | RouteEvent::Reflect => Some(format!("-{}", parts[step.surface])),
            _ => None,
        });
        steps.collect::<Vec<_>>().join(" ")
    };
    table
        .iter()
        .map(|&(name, want)| {
            let found: Vec<_> = analysis.screened.iter().filter(|g| way(&g.route) == name).collect();
            assert_eq!(found.len(), 1, "{name}");
            (route_system(&system, NM, &found[0].route).expect("ghost"), want)
        })
        .collect()
}

#[test]
fn a_telescopes_ghosts_are_optilands() {
    let rows = vec![
        Row::new(0.0, 5.0).index(1.5168).stop(),
        Row::new(-4000.0, 95.0),
        Row::new(-240.0, -85.0).mirror(),
        Row::new(-105.0, 90.0).mirror(),
        Row::new(0.0, 3.0).index(1.5168),
        Row::new(0.0, 12.0),
        Row::new(0.0, 0.0).image(),
    ];
    let ghosts = mirror_ghosts(rows, &[0, 1, 2, 3, 4, 5], &TELESCOPE);
    check("telescope", (18.0, 9.0, 0.004, -0.007), &ghosts);
}

#[test]
fn a_mangin_mirrors_ghosts_are_optilands() {
    let rows = vec![
        Row::new(-150.0, 8.0).index(1.5168).stop(),
        Row::new(-220.0, -8.0).mirror(),
        Row::new(-150.0, -118.0),
        Row::new(0.0, 0.0).image(),
    ];
    let ghosts = mirror_ghosts(rows, &[0, 1, 0], &MANGIN);
    check("Mangin mirror", (12.0, 7.0, 0.004, -0.007), &ghosts);
}
