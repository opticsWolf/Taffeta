// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Second-order lens ghosts against hand derivations and against real rays.
//!
//! The references do not use the crate's matrices. The thin-lens ones are closed
//! forms; the thick doublet is worked in the textbook Cartesian convention, with
//! object and image distances signed along a fixed `z`, where the engine unfolds
//! the path instead.
//!
//! The timing is a release test:
//! `cargo test --release -p taffeta-seq --test ghost -- --ignored --nocapture --test-threads=1`

use std::f64::consts::PI;
use std::hint::black_box;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use taffeta_coatings::{LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_core::coating::{Coating, IdealCoating};
use taffeta_core::fresnel::{Index, Power};
use taffeta_core::material::{Constant, Material, MaterialLibrary};
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Ray, Vec3, fresnel};
use taffeta_seq::analysis::{
    GhostAnalysis, GhostLeg, GhostOptions, GhostPath, GhostScreen, GhostSite, fourth_order_ghost_system, ghost_system,
};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::Field;
use taffeta_seq::polarized::trace_polarized_field;
use taffeta_seq::system::{Conjugate, SequentialSystem};
use taffeta_seq::trace;

#[path = "../../taffeta-waveguide/tests/support/bench.rs"]
mod bench;
use bench::{Variant, interleave, time_ms};

const NM: f64 = 587.5618;

fn build(builder: SystemBuilder, image_mm: f64) -> SequentialSystem {
    builder
        .build(&MaterialLibrary::new())
        .expect("builds")
        .with_image_plane(image_mm, None)
        .expect("image")
}

fn singlet(r1: f64, r2: f64, thickness: f64, n: f64, image_mm: f64) -> SequentialSystem {
    build(
        SystemBuilder::new()
            .row(Row::new(r1, thickness).index(n).semi_diameter(5.0).stop())
            .row(Row::new(r2, image_mm)),
        image_mm,
    )
}

/// A crown-first cemented doublet of about 100 mm focal length.
const DOUBLET_R: [f64; 3] = [61.0, -44.0, -130.0];
const DOUBLET_N: [f64; 4] = [1.0, 1.5168, 1.6727, 1.0];
const DOUBLET_T: [f64; 2] = [6.0, 2.5];
const DOUBLET_IMAGE: f64 = 95.0;

fn doublet(thickness: [f64; 2]) -> SequentialSystem {
    build(
        SystemBuilder::new()
            .row(
                Row::new(DOUBLET_R[0], thickness[0])
                    .index(DOUBLET_N[1])
                    .semi_diameter(8.0)
                    .stop(),
            )
            .row(Row::new(DOUBLET_R[1], thickness[1]).index(DOUBLET_N[2]))
            .row(Row::new(DOUBLET_R[2], DOUBLET_IMAGE)),
        DOUBLET_IMAGE,
    )
}

/// Six surfaces, 15 ghosts.
fn triplet() -> SequentialSystem {
    build(
        SystemBuilder::new()
            .row(Row::new(30.0189, 4.0).index(1.62041))
            .row(Row::new(-63.0945, 4.21698))
            .row(Row::new(-18.2466, 4.0).index(1.62004))
            .row(Row::new(31.338, 2.17393).semi_diameter(4.0).stop())
            .row(Row::new(623.507, 4.0).index(1.62041))
            .row(Row::new(-16.4225, 43.5928)),
        43.5928,
    )
}

fn paths(n: usize) -> impl Iterator<Item = GhostPath> {
    (0..n).flat_map(|first| (0..first).map(move |second| GhostPath { first, second }))
}

fn close(got: f64, want: f64, tolerance: f64, what: &str) {
    assert!(
        (got - want).abs() <= tolerance * want.abs().max(1.0),
        "{what}: {got} against {want}"
    );
}

/// The focus of the ghost behind the last surface, by conjugates measured along
/// a fixed `z` axis: `n'/s' = n/s + (n' − n)/R` at a refraction and
/// `1/s' = 2/R − 1/s` at a reflection, whichever way the light runs.
fn focus_by_conjugates(path: GhostPath, radii: &[f64], n: &[f64], gaps: &[f64]) -> f64 {
    let z: Vec<f64> = std::iter::once(0.0)
        .chain(gaps.iter().scan(0.0, |z, gap| {
            *z += gap;
            Some(*z)
        }))
        .collect();
    // Position of the current image on the axis; the object is at infinity.
    let mut image = f64::NEG_INFINITY;
    let refract = |image: &mut f64, k: usize, from: f64, to: f64| {
        let vergence = from / (*image - z[k]) + (to - from) / radii[k];
        *image = z[k] + to / vergence;
    };
    let reflect = |image: &mut f64, k: usize| {
        *image = z[k] + 1.0 / (2.0 / radii[k] - 1.0 / (*image - z[k]));
    };
    for k in 0..path.first {
        refract(&mut image, k, n[k], n[k + 1]);
    }
    reflect(&mut image, path.first);
    for k in (path.second + 1..path.first).rev() {
        refract(&mut image, k, n[k + 1], n[k]);
    }
    reflect(&mut image, path.second);
    for k in path.second + 1..radii.len() {
        refract(&mut image, k, n[k], n[k + 1]);
    }
    image - z[radii.len() - 1]
}

#[test]
fn a_thin_singlets_ghost_focuses_at_a_seventh_of_its_focal_length() {
    // Two inner reflections give a thin lens the power (3n − 1)(c₁ − c₂), so the
    // ghost focuses at f·(n − 1)/(3n − 1): f/7 for n = 1.5.
    for n in [1.5, 1.7] {
        let f = 1.0 / ((n - 1.0) * (1.0 / 80.0 + 1.0 / 120.0));
        let screen = GhostScreen::new(&singlet(80.0, -120.0, 0.0, n, f), NM).expect("screen");
        assert_eq!((screen.surfaces, screen.ghosts.len()), (2, 1));
        let ghost = &screen.ghosts[0];
        let focus = f + ghost.image_defocus_mm.expect("focus");
        close(focus, f * (n - 1.0) / (3.0 * n - 1.0), 1e-12, "thin ghost");
        // It lies in front of the image, and so is on the path, in air.
        assert_eq!(ghost.foci.len(), 1);
        assert!(!ghost.foci[0].in_element);
        close(ghost.foci[0].distance_mm, focus, 1e-12, "focus on the path");
        // Similar triangles from the 5 mm pupil.
        close(ghost.image_radius_mm, 5.0 * (f / focus - 1.0), 1e-12, "spot");
    }
}

#[test]
fn a_thin_doublets_ghosts_have_the_closed_form_powers() {
    // In contact, a reflection pair adds 2n(c_a − c_b) for every glass between
    // the two mirrors to the power of the doublet itself.
    let [c1, c2, c3] = DOUBLET_R.map(f64::recip);
    let [_, n1, n2, _] = DOUBLET_N;
    let power = (n1 - 1.0) * (c1 - c2) + (n2 - 1.0) * (c2 - c3);
    let crown = 2.0 * n1 * (c1 - c2);
    let flint = 2.0 * n2 * (c2 - c3);
    let screen = GhostScreen::new(&doublet([0.0, 0.0]), NM).expect("screen");
    for (first, second, extra) in [(1, 0, crown), (2, 1, flint), (2, 0, crown + flint)] {
        let ghost = screen.get(GhostPath { first, second }).expect("ghost");
        let focus = DOUBLET_IMAGE + ghost.image_defocus_mm.expect("focus");
        close(focus, 1.0 / (power + extra), 1e-11, "thin doublet ghost");
    }
}

#[test]
fn a_thick_doublets_ghosts_match_the_conjugate_equations() {
    let screen = GhostScreen::new(&doublet(DOUBLET_T), NM).expect("screen");
    assert_eq!(screen.ghosts.len(), 3);
    for path in paths(3) {
        let ghost = screen.get(path).expect("ghost");
        let got = DOUBLET_IMAGE + ghost.image_defocus_mm.expect("focus");
        let want = focus_by_conjugates(path, &DOUBLET_R, &DOUBLET_N, &DOUBLET_T);
        println!("doublet ghost {path:?}: focus {got:.6} mm behind the last vertex");
        close(got, want, 1e-11, "thick doublet ghost");
    }
}

/// Where a real ray at height `h` crosses the axis, from the image plane.
fn real_defocus(system: &SequentialSystem, path: GhostPath, h: f64) -> f64 {
    let ghost = ghost_system(system, path).expect("ghost").resolve().expect("resolves");
    let ray = Ray::new(Vec3::new(0.0, h, -5.0), Vec3::z(), NM, 1.0).expect("ray");
    let end = trace::trace_through(&ghost, &ray).expect("reaches the image");
    let hit = end.record_at_image(&ghost).expect("image");
    -hit.local.y * hit.incoming.z / hit.incoming.y
}

#[test]
fn paraxial_foci_are_the_limit_of_real_rays() {
    for (name, system, n) in [("doublet", doublet(DOUBLET_T), 3), ("triplet", triplet(), 6)] {
        let screen = GhostScreen::new(&system, NM).expect("screen");
        assert_eq!(screen.ghosts.len(), n * (n - 1) / 2);
        let mut worst = 0.0_f64;
        for path in paths(n) {
            let paraxial = screen.get(path).expect("ghost").image_defocus_mm.expect("focus");
            let error = |h: f64| (real_defocus(&system, path, h) - paraxial).abs();
            let (coarse, fine) = (error(0.04), error(0.02));
            worst = worst.max(fine / paraxial.abs());
            assert!(fine < 1e-3 * paraxial.abs(), "{name} {path:?}: {fine} of {paraxial}");
            // What is left is third-order aberration: it falls as h².
            assert!((coarse / fine - 4.0).abs() < 0.1, "{name} {path:?}: {coarse} / {fine}");
        }
        println!("{name}: worst relative focus error at h = 0.02 mm is {worst:.2e}");
    }
}

#[test]
fn every_ghost_carries_its_coating_product() {
    let (r, t) = (0.02_f64, 0.95_f64);
    let mut system = triplet();
    for row in system.surfaces.iter_mut().take(6) {
        row.surface.coating = Some(Arc::new(IdealCoating {
            reflectance: r,
            transmittance: t,
        }));
    }
    let options = GhostOptions {
        top_k: usize::MAX,
        // Narrow, so that no aperture and no total reflection takes a ray.
        pupil_radius_mm: Some(0.2),
        rings: 6,
        ..GhostOptions::default()
    };
    let analysis = GhostAnalysis::compute(&system, NM, &options).expect("analysis");
    assert_eq!(analysis.traced.len(), 15);
    for ghost in &analysis.traced {
        let GhostPath { first, second } = ghost.path;
        // Refractions: up to the first mirror, back to the second, on to the end.
        let refractions = first + (first - second - 1) + (5 - second);
        let want = r * r * t.powi(i32::try_from(refractions).unwrap());
        let image = ghost.image.expect("light at the image");
        close(image.power / want, 1.0, 1e-12, "image power");
        // The second mirror is lit before it takes its own share.
        let lit = ghost
            .stations
            .iter()
            .find(|s| {
                matches!(
                    s.site,
                    GhostSite::Surface {
                        leg: GhostLeg::SecondReflection,
                        ..
                    }
                )
            })
            .expect("second reflection");
        let want = r * t.powi(i32::try_from(first + first - second - 1).unwrap());
        close(lit.light.power / want, 1.0, 1e-12, "power on the second mirror");
    }
}

#[test]
fn bare_glass_reflects_by_fresnel_and_agrees_with_the_sequential_trace() {
    let system = doublet(DOUBLET_T);
    let options = GhostOptions {
        top_k: 3,
        pupil_radius_mm: Some(1e-3),
        rings: 2,
        ..GhostOptions::default()
    };
    let analysis = GhostAnalysis::compute(&system, NM, &options).expect("analysis");
    let normal = |a: f64, b: f64| ((a - b) / (a + b)).powi(2);
    for ghost in &analysis.traced {
        let screened = analysis.screen.get(ghost.path).expect("ghost");
        for (got, k) in [
            (screened.reflectance.0, ghost.path.first),
            (screened.reflectance.1, ghost.path.second),
        ] {
            let want = normal(DOUBLET_N[k], DOUBLET_N[k + 1]);
            assert!((got / want - 1.0).abs() < 1e-6, "{got} against {want}");
        }
        let path = ghost_system(&system, ghost.path).unwrap().resolve().unwrap();
        let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), NM, 1.0).unwrap();
        let axial = trace::trace_through(&path, &ray).unwrap().throughput;
        close(ghost.image.expect("image").power / axial, 1.0, 1e-7, "throughput");
    }
}

#[test]
fn a_plates_ghost_keeps_the_beams_size_and_its_share_of_the_light() {
    // Collimated through a plate, nothing focuses, so every light level is known.
    let system = singlet(0.0, 0.0, 10.0, 1.5, 20.0);
    let analysis = GhostAnalysis::compute(&system, NM, &GhostOptions::default()).expect("analysis");
    let ghost = &analysis.screen.ghosts[0];
    assert!(ghost.foci.is_empty() && ghost.image_defocus_mm.is_none());
    let r = fresnel::power(1.0, 1.5.into(), 1.0).r();
    close(ghost.score * PI * 25.0 / (r * r), 1.0, 1e-12, "score");
    let traced = &analysis.traced[0];
    let image = traced.image.expect("image");
    close(
        image.concentration / (r * r * (1.0 - r).powi(2)),
        1.0,
        1e-9,
        "concentration",
    );
    assert!(image.diffraction_peak.is_none());
    assert!(analysis.findings.is_empty());
}

#[test]
fn a_ghost_that_focuses_inside_the_glass_is_a_finding() {
    // The rear face is a concave mirror of 20 mm radius seen from the glass: the
    // beam comes to a focus about 9 mm in front of it, inside the 15 mm lens.
    let system = singlet(50.0, -20.0, 15.0, 1.5, 30.0);
    let path = GhostPath { first: 1, second: 0 };
    // Not even in the top K: the internal focus alone selects it.
    let options = GhostOptions {
        top_k: 0,
        pupil_radius_mm: Some(1.0),
        ..GhostOptions::default()
    };
    let analysis = GhostAnalysis::compute(&system, NM, &options).expect("analysis");
    let screened = analysis.screen.get(path).expect("ghost");
    // By conjugates: n/s' = (n − 1)/50 behind the front face, then the mirror.
    let s = 1.5 / (0.5 / 50.0) - 15.0;
    let want = -1.0 / (2.0 / -20.0 - 1.0 / s);
    let paraxial = screened.foci[0];
    close(paraxial.distance_mm, want, 1e-12, "paraxial focus");
    assert!(paraxial.in_element);
    assert_eq!((paraxial.after_surface, paraxial.leg), (1, GhostLeg::FirstReflection));

    let finding = analysis
        .findings
        .iter()
        .find(|f| matches!(f.station.site, GhostSite::InElement(_)))
        .expect("the focus is reported");
    let GhostSite::InElement(real) = finding.station.site else {
        unreachable!()
    };
    assert!(
        (real.distance_mm - want).abs() < 0.05,
        "{} against {want}",
        real.distance_mm
    );
    let light = finding.station.light;
    println!("focus at {:.4} mm (paraxial {want:.4}): {light:?}", real.distance_mm);
    // 4 % of the beam, yet far brighter than the beam that came in, and no
    // brighter than diffraction lets it be.
    assert!(light.power > 0.035 && light.power < 0.04);
    assert!(light.concentration > 100.0);
    assert!(light.peak() <= light.diffraction_peak.expect("near a focus"));

    let off = GhostOptions {
        trace_internal_foci: false,
        ..options
    };
    let none = GhostAnalysis::compute(&system, NM, &off).expect("analysis");
    assert!(none.traced.is_empty() && none.findings.is_empty());
}

#[test]
fn ranking_follows_the_coating() {
    let bare = GhostScreen::new(&triplet(), NM).expect("screen");
    assert!(bare.ghosts.windows(2).all(|w| w[0].score >= w[1].score));
    let worst = bare.ghosts[0].path;
    // Coat both of its surfaces and it drops by the square of the improvement.
    let mut system = triplet();
    for k in [worst.first, worst.second] {
        system.surfaces[k].surface.coating = Some(Arc::new(IdealCoating {
            reflectance: 1e-4,
            transmittance: 0.9999,
        }));
    }
    let coated = GhostScreen::new(&system, NM).expect("screen");
    assert_ne!(coated.ghosts[0].path, worst);
    let ghost = coated.get(worst).expect("ghost");
    close(ghost.score * ghost.image_area_mm2, 1e-8, 1e-20, "R product");
}

#[test]
fn a_finite_object_and_an_early_reflection_use_the_nominal_pupil() {
    // The stop is the last surface, so ghost (1, 0) reflects before reaching it.
    let system = build(
        SystemBuilder::new()
            .with_conjugate(Conjugate::Finite { distance_mm: 200.0 })
            .row(Row::new(80.0, 5.0).index(1.5))
            .row(Row::new(-80.0, 10.0))
            .row(Row::new(0.0, 150.0).semi_diameter(4.0).stop()),
        150.0,
    );
    let screen = GhostScreen::new(&system, NM).expect("screen");
    let ghost = screen.get(GhostPath { first: 1, second: 0 }).expect("ghost");
    assert!(ghost.image_defocus_mm.is_some());
    let nominal = GhostAnalysis::compute(&system, NM, &GhostOptions::default()).expect("analysis");
    assert!(nominal.traced.iter().any(|g| g.path == ghost.path));
}

/// The ghost along `path` for one polarization of a beam from `degrees` in `y`.
fn image_power(
    system: &SequentialSystem,
    path: GhostPath,
    degrees: f64,
    pupil_radius_mm: f64,
    polarization: Option<JonesVector>,
) -> f64 {
    let options = GhostOptions {
        top_k: usize::MAX,
        field: Some(Field::angle_y(degrees)),
        pupil_radius_mm: Some(pupil_radius_mm),
        rings: 4,
        polarization,
        ..GhostOptions::default()
    };
    let analysis = GhostAnalysis::compute(system, NM, &options).expect("analysis");
    let traced = analysis.traced.iter().find(|g| g.path == path).expect("traced");
    traced.image.map_or(0.0, |light| light.power)
}

#[test]
fn a_plates_ghost_at_brewsters_angle_is_all_s() {
    // Every ray meets both faces at Brewster's angle, so p is never reflected and
    // the ghost of the s light is known in closed form.
    let n = 1.5_f64;
    // Thin, so that the ghost stays on the stop, which is the first face.
    let system = singlet(0.0, 0.0, 1.0, n, 20.0);
    let path = GhostPath { first: 1, second: 0 };
    let angle = n.atan();
    let rs = fresnel::power(1.0, n.into(), angle.cos()).rs;
    let power = |state| image_power(&system, path, angle.to_degrees(), 1.0, state);

    // The field is in y, so x is s and y is p.
    let s = power(Some(JonesVector::linear_horizontal()));
    let p = power(Some(JonesVector::linear_vertical()));
    close(s / (rs * (1.0 - rs)).powi(2), 1.0, 1e-12, "s");
    assert!(p < 1e-25, "p: {p}");
    // Any state splits by the power it has in each, whatever its length.
    let long = JonesVector::new(3.0.into(), Index::new(0.0, 4.0));
    close(power(Some(long)) / s, 9.0 / 25.0, 1e-12, "elliptical");
    // The mean at every surface is not the mean of the two states.
    let mean = rs / 2.0;
    close(
        power(None) / (mean * (1.0 - mean)).powi(2),
        1.0,
        1e-12,
        "mean of s and p",
    );
    assert!(power(None) < 0.8 * (s + p) / 2.0);
}

#[test]
fn a_polarized_ghost_carries_the_field_of_the_polarized_trace() {
    let system = doublet(DOUBLET_T);
    let degrees = 14.0_f64;
    let k = Vec3::new(0.0, degrees.to_radians().sin(), degrees.to_radians().cos());
    let ray = Ray::new(k * -10.0, k, NM, 1.0).unwrap();
    for path in paths(3) {
        let ghost = ghost_system(&system, path).unwrap().resolve().unwrap();
        for state in [
            JonesVector::linear_horizontal(),
            JonesVector::linear_vertical(),
            JonesVector::circular_left(),
        ] {
            // A thin beam through the stop's centre is its chief ray.
            let got = image_power(&system, path, degrees, 1e-4, Some(state));
            let field = state.to_field(&Vec3::x(), &k.cross(&Vec3::x()));
            let want = trace_polarized_field(&ghost, &ray, &field).unwrap().power();
            close(got / want, 1.0, 1e-7, "polarized power");
        }
    }
}

#[test]
fn on_the_axis_every_polarization_makes_the_same_ghost() {
    let system = doublet(DOUBLET_T);
    for path in paths(3) {
        let power = |state| image_power(&system, path, 0.0, 4.0, state);
        let x = power(Some(JonesVector::linear_horizontal()));
        close(power(Some(JonesVector::linear_vertical())) / x, 1.0, 1e-12, "x and y");
        close(power(Some(JonesVector::circular_right())) / x, 1.0, 1e-12, "circular");
    }
}

/// A lens with the stop `gap` behind it.
fn rear_stop(gap: f64) -> SequentialSystem {
    build(
        SystemBuilder::new()
            .row(Row::new(80.0, 5.0).index(1.5).semi_diameter(12.0))
            .row(Row::new(-80.0, gap).semi_diameter(12.0))
            .row(Row::new(0.0, 60.0).semi_diameter(1.0).stop()),
        60.0,
    )
}

#[test]
fn a_ghost_brings_light_from_outside_the_pupil_through_the_stop() {
    let path = GhostPath { first: 1, second: 0 };
    let beam = 3.0;
    let mut clipped = 0;
    for gap in [10.0, 14.0, 16.0] {
        let system = rear_stop(gap);
        let options = GhostOptions {
            rings: 40,
            ..GhostOptions::default()
        };
        let wide = GhostOptions {
            beam_radius_mm: Some(beam),
            ..options
        };
        let nominal = GhostAnalysis::compute(&system, NM, &options).expect("analysis");
        let analysis = GhostAnalysis::compute(&system, NM, &wide).expect("analysis");
        assert_eq!(analysis.screen, nominal.screen, "the screen keeps the pupil");
        let pupil = analysis.screen.pupil_radius_mm;

        // The highest ray of the ghost that the stop lets through.
        let ghost = ghost_system(&system, path).unwrap().resolve().unwrap();
        let trace_at = |h: f64| {
            let ray = Ray::new(Vec3::new(0.0, h, -5.0), Vec3::z(), NM, 1.0).unwrap();
            trace::trace(&ghost, &ray).unwrap()
        };
        let (mut inside, mut outside) = (0.0, beam);
        if trace_at(beam).is_complete(&ghost) {
            inside = beam;
        } else {
            clipped += 1;
            for _ in 0..50 {
                let middle = 0.5 * (inside + outside);
                if trace_at(middle).is_complete(&ghost) {
                    inside = middle;
                } else {
                    outside = middle;
                }
            }
        }
        assert!(inside > 1.1 * pupil, "gap {gap}: {inside} mm of a {pupil} mm pupil");
        let want = (inside / pupil).powi(2) * trace_at(0.0).throughput;
        let got = analysis.traced[0].image.expect("image").power;
        println!("gap {gap}: light from {inside:.3} mm, pupil {pupil:.3} mm, {got:.4e} against {want:.4e}");
        // The edge of the light is known to about half a ring of 40 in the pupil.
        close(got / want, 1.0, 1.5 * pupil / 40.0 / inside, "power");
        assert!(got > 1.3 * nominal.traced[0].image.expect("image").power);

        // Before the ghost comes back to the stop, all of the beam is on its way.
        let lit = &analysis.traced[0].stations[0].light;
        let before = &nominal.traced[0].stations[0].light;
        close(
            lit.power / before.power,
            (beam / pupil).powi(2),
            0.01,
            "power on the first station",
        );
    }
    assert!(clipped > 0 && clipped < 3, "both cases are covered: {clipped}");
}

#[test]
fn a_stop_in_front_keeps_the_extra_light_out() {
    let system = doublet(DOUBLET_T);
    let options = GhostOptions {
        rings: 32,
        ..GhostOptions::default()
    };
    let nominal = GhostAnalysis::compute(&system, NM, &options).expect("analysis");
    // The pupil's own radius asks for nothing new.
    let same = GhostOptions {
        beam_radius_mm: Some(nominal.screen.pupil_radius_mm),
        ..options
    };
    assert_eq!(GhostAnalysis::compute(&system, NM, &same).expect("analysis"), nominal);
    let wide = GhostOptions {
        beam_radius_mm: Some(1.77 * nominal.screen.pupil_radius_mm),
        ..options
    };
    let analysis = GhostAnalysis::compute(&system, NM, &wide).expect("analysis");
    for (a, b) in analysis.traced.iter().zip(&nominal.traced) {
        assert_eq!(a.path, b.path);
        let ratio = a.image.expect("image").power / b.image.expect("image").power;
        assert!((ratio - 1.0).abs() < 0.035, "{:?}: {ratio}", a.path);
    }
}

#[test]
fn a_narrow_beam_and_an_empty_polarization_are_refused() {
    let system = doublet(DOUBLET_T);
    let refused = |options: GhostOptions| GhostAnalysis::compute(&system, NM, &options).is_err();
    for radius in [1.0, f64::NAN, f64::INFINITY] {
        assert!(refused(GhostOptions {
            beam_radius_mm: Some(radius),
            ..GhostOptions::default()
        }));
    }
    for value in [0.0, f64::NAN] {
        assert!(refused(GhostOptions {
            polarization: Some(JonesVector::new(value.into(), Index::new(0.0, 0.0))),
            ..GhostOptions::default()
        }));
    }
}

/// Every pair of round trips between `n` surfaces.
fn double_paths(n: usize) -> impl Iterator<Item = (GhostPath, GhostPath)> {
    paths(n).flat_map(move |path| {
        paths(n)
            .filter(move |again| again.first > path.second)
            .map(move |again| (path, again))
    })
}

#[test]
fn the_fourth_order_is_left_out_unless_it_is_asked_for() {
    let system = triplet();
    let off = GhostAnalysis::compute(&system, NM, &GhostOptions::default()).expect("analysis");
    assert!(off.screen.fourth_order.is_empty());
    assert!(off.traced.iter().all(|g| g.again.is_none()));
    let options = GhostOptions {
        fourth_order_top_k: 3,
        trace_internal_foci: false,
        ..GhostOptions::default()
    };
    let on = GhostAnalysis::compute(&system, NM, &options).expect("analysis");
    assert_eq!(on.screen.ghosts, off.screen.ghosts, "the second order is untouched");
    assert_eq!(on.screen.fourth_order.len(), double_paths(6).count());
    assert!(on.screen.fourth_order.windows(2).all(|w| w[0].score >= w[1].score));
    let traced: Vec<_> = on
        .traced
        .iter()
        .filter(|g| g.again.is_some())
        .map(|g| (g.path, g.again))
        .collect();
    let best: Vec<_> = on.screen.fourth_order[..3].iter().map(|g| (g.path, g.again)).collect();
    assert_eq!(traced, best);
    // The internal foci add the brightest three, not every ghost with one.
    let options = GhostOptions {
        trace_internal_foci: true,
        ..options
    };
    let more = GhostAnalysis::compute(&system, NM, &options).expect("analysis");
    let inside = more
        .screen
        .fourth_order
        .iter()
        .filter(|g| g.focuses_in_element())
        .count();
    let count = more.traced.iter().filter(|g| g.again.is_some()).count();
    println!(
        "{inside} of {} focus inside glass, {count} traced",
        more.screen.fourth_order.len()
    );
    assert!(inside > 6 && (3..=6).contains(&count));
}

#[test]
fn a_thin_singlets_fourth_order_ghost_has_the_closed_form_power() {
    // Each round trip adds 2n(c₁ − c₂) to the power (n − 1)(c₁ − c₂).
    let n = 1.5;
    let system = singlet(80.0, -120.0, 0.0, n, 90.0);
    let screen = GhostScreen::with_fourth_order(&system, NM, None).expect("screen");
    assert_eq!(screen.fourth_order.len(), 1);
    let focus = 90.0 + screen.fourth_order[0].image_defocus_mm.expect("focus");
    close(
        focus,
        1.0 / ((5.0 * n - 1.0) * (1.0 / 80.0 + 1.0 / 120.0)),
        1e-12,
        "focus",
    );
}

#[test]
fn a_plates_fourth_order_ghost_keeps_its_share_of_the_light() {
    let system = singlet(0.0, 0.0, 10.0, 1.5, 20.0);
    let options = GhostOptions {
        fourth_order_top_k: 1,
        // Inside the stop, whose rim the light passes five times.
        pupil_radius_mm: Some(4.0),
        ..GhostOptions::default()
    };
    let analysis = GhostAnalysis::compute(&system, NM, &options).expect("analysis");
    let ghost = analysis.traced.iter().find(|g| g.again.is_some()).expect("traced");
    let r = fresnel::power(1.0, 1.5.into(), 1.0).r();
    let light = ghost.image.expect("image");
    close(light.power / (r.powi(4) * (1.0 - r).powi(2)), 1.0, 1e-12, "power");
    // What it lights before the third reflection belongs to the second order.
    let legs: Vec<GhostLeg> = ghost
        .stations
        .iter()
        .map(|s| match s.site {
            GhostSite::Surface { leg, .. } => leg,
            GhostSite::InElement(focus) => focus.leg,
        })
        .collect();
    assert_eq!(legs, [GhostLeg::FourthReflection, GhostLeg::Final]);
    close(
        ghost.stations[0].light.power / (r.powi(3) * (1.0 - r)),
        1.0,
        1e-12,
        "before the last mirror",
    );
}

#[test]
fn fourth_order_foci_are_the_limit_of_real_rays() {
    let system = doublet(DOUBLET_T);
    let screen = GhostScreen::with_fourth_order(&system, NM, None).expect("screen");
    assert_eq!((screen.fourth_order.len(), double_paths(3).count()), (8, 8));
    for ghost in &screen.fourth_order {
        let paraxial = ghost.image_defocus_mm.expect("focus");
        let unfolded = fourth_order_ghost_system(&system, ghost.path, ghost.again.expect("fourth order"))
            .expect("ghost")
            .resolve()
            .expect("resolves");
        let error = |h: f64| {
            let ray = Ray::new(Vec3::new(0.0, h, -5.0), Vec3::z(), NM, 1.0).expect("ray");
            let end = trace::trace_through(&unfolded, &ray).expect("reaches the image");
            let hit = end.record_at_image(&unfolded).expect("image");
            (-hit.local.y * hit.incoming.z / hit.incoming.y - paraxial).abs()
        };
        let (coarse, fine) = (error(0.04), error(0.02));
        assert!(fine < 1e-3 * paraxial.abs(), "{ghost:?}: {fine}");
        assert!((coarse / fine - 4.0).abs() < 0.1, "{ghost:?}: {coarse} / {fine}");
        // The axial ray pays the four reflectances and every transmission.
        let (r3, r4) = ghost.again_reflectance.expect("fourth order");
        let product = ghost.reflectance.0 * ghost.reflectance.1 * r3 * r4;
        close(ghost.score * ghost.image_area_mm2 / product, 1.0, 1e-12, "score");
    }
}

#[test]
fn a_fourth_order_path_must_zigzag() {
    let system = triplet();
    let path = |first, second| GhostPath { first, second };
    assert!(fourth_order_ghost_system(&system, path(4, 2), path(3, 0)).is_ok());
    for (a, b) in [
        (path(4, 2), path(2, 0)),
        (path(4, 2), path(1, 0)),
        (path(4, 2), path(3, 3)),
        (path(2, 4), path(5, 0)),
        (path(4, 2), path(6, 0)),
    ] {
        assert!(fourth_order_ghost_system(&system, a, b).is_err(), "{a:?} {b:?}");
    }
}

#[test]
fn unsupported_systems_and_paths_are_refused() {
    let lens = singlet(80.0, -80.0, 4.0, 1.5, 70.0);
    for (first, second) in [(0, 0), (0, 1), (2, 0), (9, 0)] {
        assert!(ghost_system(&lens, GhostPath { first, second }).is_err());
    }
    let mirror = SystemBuilder::new()
        .row(Row::new(-100.0, 50.0).mirror().semi_diameter(5.0))
        .build(&MaterialLibrary::new())
        .unwrap()
        .with_image_plane(50.0, None)
        .unwrap();
    assert!(GhostScreen::new(&mirror, NM).is_err());
    // No image surface: the last lens face must not pass for one.
    let mut open = lens.clone();
    open.surfaces.pop();
    assert!(GhostScreen::new(&open, NM).is_err());
    let tilted = build(
        SystemBuilder::new()
            .row(Row::new(80.0, 4.0).index(1.5).semi_diameter(5.0))
            .row(Row::new(-80.0, 70.0).tilt_deg(Vec3::new(1.0, 0.0, 0.0))),
        70.0,
    );
    assert!(GhostScreen::new(&tilted, NM).is_err());
    let mut decentered = lens.clone();
    decentered.surfaces[0].local_break = Some(taffeta_core::CoordinateBreak::new(
        Vec3::new(0.1, 0.0, 0.0),
        Vec3::zeros(),
    ));
    assert!(GhostScreen::new(&decentered, NM).is_err());
    assert!(GhostScreen::with_pupil_radius(&lens, NM, Some(-1.0)).is_err());
}

/// Five elements and a stop: ten surfaces and 45 ghosts.
fn ten_surface_lens() -> SequentialSystem {
    let mut builder = SystemBuilder::new();
    for (index, radius) in [60.0, -90.0, 45.0, 200.0, -70.0, 35.0, 120.0, -50.0, 80.0, -110.0]
        .into_iter()
        .enumerate()
    {
        let row = Row::new(radius, 3.0);
        let row = if index % 2 == 0 { row.index(1.6) } else { row };
        builder = builder.row(if index == 4 { row.semi_diameter(5.0).stop() } else { row });
    }
    build(builder, 60.0)
}

#[test]
#[ignore = "timing; run in release"]
fn a_ten_surface_screen_takes_under_a_millisecond() {
    let system = ten_surface_lens();
    let options = GhostOptions::default();
    let run = || {
        const REPEATS: u32 = 2000;
        let start = Instant::now();
        for _ in 0..REPEATS {
            black_box(GhostScreen::new(black_box(&system), NM).expect("screen"));
        }
        start.elapsed().as_secs_f64() * 1e6 / f64::from(REPEATS)
    };
    assert_eq!(GhostScreen::new(&system, NM).unwrap().ghosts.len(), 45);
    run();
    let mut micros = [run(), run(), run()];
    micros.sort_by(f64::total_cmp);
    println!("screen, 45 ghosts: {micros:.1?} us");
    let mut fourth = [0.0; 21];
    for time in &mut fourth {
        let start = Instant::now();
        let screen = black_box(GhostScreen::with_fourth_order(black_box(&system), NM, None).expect("screen"));
        *time = start.elapsed().as_secs_f64() * 1e6;
        assert_eq!(screen.fourth_order.len(), 1695);
    }
    fourth.sort_by(f64::total_cmp);
    println!("with 1695 ghosts of fourth order: {:.0} us", fourth[10]);
    let start = Instant::now();
    let analysis = GhostAnalysis::compute(&system, NM, &options).expect("analysis");
    println!(
        "full analysis, {} ghosts traced: {:.1} ms",
        analysis.traced.len(),
        start.elapsed().as_secs_f64() * 1e3
    );
    assert!(micros[1] < 1000.0, "{micros:?} us");
}

/// A coating that counts what the screen asks it.
#[derive(Debug, Default)]
struct Counting(AtomicUsize);

impl Coating for Counting {
    fn response(&self, _cos_i: f64, _wavelength_nm: f64, _n1: Index, _n2: Index, _front: bool) -> Power {
        self.0.fetch_add(1, Ordering::Relaxed);
        Power {
            rs: 0.01,
            rp: 0.01,
            ts: 0.99,
            tp: 0.99,
        }
    }
}

/// F7: the ghost screen with every surface coated. The screen is serial, so
/// there is one thread count.
#[test]
#[ignore = "F7 bench: run alone, in release"]
fn f7_ghost_screen_with_coated_surfaces() {
    let bare = ten_surface_lens();
    let coated = |coating: Arc<dyn Coating>| {
        let mut system = bare.clone();
        for row in &mut system.surfaces[..10] {
            row.surface.coating = Some(Arc::clone(&coating));
        }
        system
    };
    let counting = Arc::new(Counting::default());
    let counted = coated(Arc::clone(&counting) as Arc<dyn Coating>);
    assert_eq!(GhostScreen::new(&counted, NM).expect("screen").ghosts.len(), 45);
    let queries = counting.0.load(Ordering::Relaxed);
    println!("check: ghost coating queries per screen={queries}");
    assert_eq!(queries, 55);

    let mgf2: Arc<dyn Material> = Arc::new(Constant::real("MgF2", 1.38));
    let stack = LayerStack::quarter_wave_ar(550.0, mgf2.as_ref());
    let registry = MaterialRegistry::new().with(Arc::clone(&mgf2));
    let systems = [
        ("uncoated", bare.clone()),
        (
            "ideal",
            coated(Arc::new(IdealCoating {
                reflectance: 0.005,
                transmittance: 0.995,
            })),
        ),
        (
            "navette_solved",
            coated(Arc::new(
                NavetteCoating::new(stack.clone(), registry.clone()).with_cache_capacity(0),
            )),
        ),
        ("navette_cached", coated(Arc::new(NavetteCoating::new(stack, registry)))),
    ];
    let screens: Vec<GhostScreen> = systems
        .iter()
        .map(|(_, system)| GhostScreen::new(system, NM).expect("screen"))
        .collect();
    // A coating changes the two reflectances of a ghost and nothing else, and
    // each of these films reflects less than the bare glass.
    for ((name, _), screen) in systems.iter().zip(&screens).skip(1) {
        let mut worst = 0.0_f64;
        for ghost in &screen.ghosts {
            let plain = screens[0].get(ghost.path).expect("same paths");
            assert_eq!(ghost.image_area_mm2, plain.image_area_mm2);
            worst = worst.max(ghost.score / plain.score);
        }
        println!("check: ghost {name} largest score ratio to uncoated={worst:.3}");
        assert!(worst < 0.1, "{name}: {worst}");
    }
    for (a, b) in screens[2].ghosts.iter().zip(&screens[3].ghosts) {
        assert_eq!((a.path, a.score), (b.path, b.score), "the cache changes no result");
    }

    const REPEATS: usize = 500;
    let variants: Vec<Variant<'_>> = systems
        .iter()
        .map(|(name, system)| {
            let run = move || {
                time_ms(|| {
                    for _ in 0..REPEATS {
                        black_box(GhostScreen::new(black_box(system), NM).expect("screen"));
                    }
                })
                .0
            };
            (name.to_string(), Box::new(run) as Box<dyn FnMut() -> f64 + Send>)
        })
        .collect();
    interleave(&format!("ghost_screen screens={REPEATS}"), 7, variants);

    let options = GhostOptions::default();
    let variants: Vec<Variant<'_>> = systems
        .iter()
        .map(|(name, system)| {
            let options = &options;
            let run = move || time_ms(|| GhostAnalysis::compute(system, NM, options).expect("analysis")).0;
            (name.to_string(), Box::new(run) as Box<dyn FnMut() -> f64 + Send>)
        })
        .collect();
    interleave("ghost_analysis", 5, variants);
}

#[test]
fn a_front_concave_to_the_object_keeps_the_rim_of_its_beam() {
    // The rim stands 2.5 mm in front of the vertex, further than a launch starts.
    // A concentric shell of zero power sends its ghost out like a mirror would, so
    // all that counts here is that none of the light is lost.
    let system = SystemBuilder::new()
        .row(Row::new(-30.0, 4.0).index(1.6).semi_diameter(13.0).stop())
        .row(Row::new(-34.0, 60.0).semi_diameter(20.0))
        .build(&MaterialLibrary::new())
        .unwrap()
        .with_image_plane(60.0, None)
        .unwrap();
    let power = |radius: f64| {
        let options = GhostOptions {
            pupil_radius_mm: Some(radius),
            ..GhostOptions::default()
        };
        let lens = GhostAnalysis::compute(&system, NM, &options).unwrap();
        let routes = taffeta_seq::analysis::RouteAnalysis::compute(&system, NM, &options).unwrap();
        let (lens, route) = (
            lens.traced[0].image.unwrap().power,
            routes.traced[0].image.unwrap().power,
        );
        assert!((lens / route - 1.0).abs() < 1e-12);
        lens
    };
    let (narrow, wide) = (power(0.1), power(12.0));
    assert!((wide / narrow - 1.0).abs() < 0.02, "{wide} against {narrow}");
}
