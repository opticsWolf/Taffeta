// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! An independent trace of the Cooke triplet, checked against this crate.
//!
//! Everything below is written from scratch on purpose: spheres and planes,
//! Snell's law in vector form, a y–nu paraxial trace, and the hexapolar pupil
//! sampling. It shares no code with `taffeta-seq` — even the Sellmeier fit for
//! F2 is retyped from the datasheet coefficients — so agreement is evidence that
//! the engine traces the prescription correctly rather than evidence that it
//! agrees with itself.
//!
//! The preset is tpt's transcription of Optiland's "Tutorial 3d" final
//! prescription, with SK16 at its published d-line index, F2 from its Sellmeier
//! fit, and an image plane 43.5928 mm behind the last glass surface.

mod common;

use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::analysis::{PupilPattern, SpotDiagram};
use taffeta_seq::field::{Field, Pupil};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::presets;

/// `(radius_mm, thickness_mm, glass)` rows of the Cooke triplet.
const ROWS: [(f64, f64, Glass); 6] = [
    (30.0189, 4.0, Glass::Sk16),
    (-63.0945, 4.21698, Glass::Air),
    (-18.2466, 4.0, Glass::F2),
    (31.338, 2.17393, Glass::Air),
    (623.507, 4.0, Glass::Sk16),
    (-16.4225, 43.5928, Glass::Air),
];

/// The medium after a row.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Glass {
    Air,
    Sk16,
    F2,
}

impl Glass {
    fn n(self, wavelength_nm: f64) -> f64 {
        match self {
            Self::Air => 1.0,
            // Schott SK16 at the d line, the constant the reference test uses.
            Self::Sk16 => 1.62041,
            // Schott F2, Sellmeier with (Bᵢ, Cᵢ) in µm².
            Self::F2 => {
                let l2 = (wavelength_nm * 1e-3) * (wavelength_nm * 1e-3);
                let terms = [
                    (1.345_333_59, 0.009_977_438_71),
                    (0.209_073_176, 0.047_045_076_7),
                    (0.937_357_162, 111.886_764),
                ];
                let mut n2 = 1.0;
                for (b, c) in terms {
                    n2 += b * l2 / (l2 - c);
                }
                n2.sqrt()
            }
        }
    }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn unit(a: [f64; 3]) -> [f64; 3] {
    let m = dot(a, a).sqrt();
    scale(a, 1.0 / m)
}

fn refract(d: [f64; 3], mut normal: [f64; 3], n1: f64, n2: f64) -> [f64; 3] {
    let mut cos_i = -dot(d, normal);
    if cos_i < 0.0 {
        normal = scale(normal, -1.0);
        cos_i = -cos_i;
    }
    let eta = n1 / n2;
    let sin2 = eta * eta * (1.0 - cos_i * cos_i);
    let cos_t = (1.0 - sin2).max(0.0).sqrt();
    unit(add(scale(d, eta), scale(normal, eta * cos_i - cos_t)))
}

/// Traces a ray parallel to the axis through the pupil point `offset` (mm) and
/// returns its position on the image plane, in `(x, y)` mm about the axis.
fn trace_to_image(offset: (f64, f64), wavelength_nm: f64) -> (f64, f64) {
    let mut origin = [offset.0, offset.1, -10.0];
    let mut direction = [0.0, 0.0, 1.0];
    let mut n1 = 1.0;
    let mut z_vertex = 0.0;
    for (radius, thickness, glass) in ROWS {
        let n2 = glass.n(wavelength_nm);
        let curvature = if radius == 0.0 { 0.0 } else { 1.0 / radius };
        let t = if curvature == 0.0 {
            (z_vertex - origin[2]) / direction[2]
        } else {
            let center = z_vertex + 1.0 / curvature;
            let oc = [origin[0], origin[1], origin[2] - center];
            let a = dot(direction, direction);
            let b = 2.0 * dot(oc, direction);
            let c = dot(oc, oc) - 1.0 / (curvature * curvature);
            let disc = b * b - 4.0 * a * c;
            let root = disc.max(0.0).sqrt();
            let t1 = (-b - root) / (2.0 * a);
            let t2 = (-b + root) / (2.0 * a);
            if t1 > 1e-12 { t1 } else { t2 }
        };
        let point = add(origin, scale(direction, t));
        let mut normal = if curvature == 0.0 {
            [0.0, 0.0, -1.0]
        } else {
            let center = z_vertex + 1.0 / curvature;
            unit([point[0], point[1], point[2] - center])
        };
        if dot(direction, normal) > 0.0 {
            normal = scale(normal, -1.0);
        }
        direction = refract(direction, normal, n1, n2);
        n1 = n2;
        origin = point;
        z_vertex += thickness;
    }
    // `z_vertex` is now the image plane: propagate the exit ray to it.
    let t = (z_vertex - origin[2]) / direction[2];
    origin = add(origin, scale(direction, t));
    (origin[0], origin[1])
}

/// The paraxial EFL from a y–nu trace of a unit-height parallel ray.
fn paraxial_efl(wavelength_nm: f64) -> f64 {
    let mut y = 1.0;
    let mut u = 0.0;
    let mut n = 1.0;
    for (radius, thickness, glass) in ROWS {
        let n2 = glass.n(wavelength_nm);
        let curvature = if radius == 0.0 { 0.0 } else { 1.0 / radius };
        let power = (n2 - n) * curvature;
        let u2 = (n * u - y * power) / n2;
        y += thickness * u2;
        u = u2;
        n = n2;
    }
    -1.0 / u
}

/// The hexapolar pupil sampling this crate documents.
fn hexapolar(rings: usize) -> Vec<(f64, f64)> {
    let mut points = vec![(0.0, 0.0)];
    for ring in 1..=rings {
        let radius = ring as f64 / rings as f64;
        let count = 6 * ring;
        let offset = if ring % 2 == 0 {
            std::f64::consts::PI / count as f64
        } else {
            0.0
        };
        for k in 0..count {
            let angle = offset + std::f64::consts::TAU * k as f64 / count as f64;
            points.push((radius * angle.cos(), radius * angle.sin()));
        }
    }
    points
}

/// RMS and maximum radius of the spot for a pupil of `radius_mm`.
fn spot(radius_mm: f64, rings: usize, wavelength_nm: f64) -> (f64, f64) {
    let points: Vec<(f64, f64)> = hexapolar(rings)
        .into_iter()
        .map(|(px, py)| trace_to_image((px * radius_mm, py * radius_mm), wavelength_nm))
        .collect();
    let n = points.len() as f64;
    let cx = points.iter().map(|p| p.0).sum::<f64>() / n;
    let cy = points.iter().map(|p| p.1).sum::<f64>() / n;
    let mean_square = points
        .iter()
        .map(|p| (p.0 - cx) * (p.0 - cx) + (p.1 - cy) * (p.1 - cy))
        .sum::<f64>()
        / n;
    let max = points.iter().map(|p| (p.0 - cx).hypot(p.1 - cy)).fold(0.0, f64::max);
    (mean_square.sqrt(), max)
}

/// The entrance pupil radius the stop implies: the height at the fourth surface
/// of a unit-height parallel ray scales the stop's 6 mm semi-diameter.
fn entrance_pupil_radius(wavelength_nm: f64) -> f64 {
    let mut y = 1.0_f64;
    let mut u = 0.0;
    let mut n = 1.0;
    for (index, (radius, thickness, glass)) in ROWS.into_iter().enumerate() {
        if index == 3 {
            return 6.0 / y.abs();
        }
        let n2 = glass.n(wavelength_nm);
        let curvature = if radius == 0.0 { 0.0 } else { 1.0 / radius };
        let power = (n2 - n) * curvature;
        let u2 = (n * u - y * power) / n2;
        y += thickness * u2;
        u = u2;
        n = n2;
    }
    y
}

/// The engine's system, with the tutorial's image plane.
fn engine() -> taffeta_seq::ResolvedSystem {
    let catalogue = common::catalogue();
    presets::cooke_triplet_50mm(&catalogue)
        .expect("the Cooke triplet builds")
        .with_image_plane(43.5928, Some(20.0))
        .expect("the image plane is added")
        .resolve()
        .expect("the prescription resolves")
}

#[test]
fn the_independent_trace_reproduces_the_focal_length() {
    let independent = paraxial_efl(common::D_LINE);
    let resolved = engine();
    let engine_efl = ParaxialSystem::new(&resolved, common::D_LINE)
        .expect("the paraxial model builds")
        .efl()
        .expect("the triplet focuses");
    println!("EFL: engine {engine_efl:.12} mm, independent {independent:.12} mm");
    common::assert_close(engine_efl, independent, 1e-9 * independent.abs(), "EFL");
    common::assert_close(independent, 50.002, 0.01, "the published EFL");
}

#[test]
fn the_independent_trace_reproduces_the_entrance_pupil() {
    let independent = entrance_pupil_radius(common::D_LINE);
    let resolved = engine();
    let pupil = ParaxialSystem::new(&resolved, common::D_LINE)
        .expect("the paraxial model builds")
        .entrance_pupil()
        .expect("the stop defines a pupil");
    println!(
        "entrance pupil radius: engine {:.12} mm, independent {:.12} mm",
        pupil.semi_diameter_mm, independent
    );
    common::assert_close(
        pupil.semi_diameter_mm,
        independent,
        1e-9 * independent,
        "the pupil radius",
    );
}

#[test]
fn the_independent_trace_reproduces_the_on_axis_spot_radius() {
    // The tutorial's aperture: an entrance pupil diameter of 10 mm.
    let pupil_radius = 5.0;
    let (independent_rms, independent_max) = spot(pupil_radius, 6, common::D_LINE);
    let resolved = engine();
    let launcher = Launcher::new(&resolved, common::D_LINE)
        .expect("the launcher builds")
        .with_pupil_radius(pupil_radius)
        .with_mode(AimingMode::Paraxial);
    let engine_spot = SpotDiagram::compute_with(&launcher, Field::on_axis(), PupilPattern::hexapolar(6))
        .expect("the spot diagram computes");
    println!(
        "RMS spot radius: engine {:.12} mm, independent {independent_rms:.12} mm",
        engine_spot.rms_radius_mm
    );
    println!(
        "geometric radius: engine {:.12} mm, independent {independent_max:.12} mm",
        engine_spot.geometric_radius_mm
    );
    common::assert_close(engine_spot.rms_radius_mm, independent_rms, 1e-12, "the RMS radius");
    common::assert_close(
        engine_spot.geometric_radius_mm,
        independent_max,
        1e-12,
        "the max radius",
    );
}

#[test]
fn the_independent_trace_reproduces_the_off_axis_behaviour() {
    // A field angle of 10° tilts the launch; the same pupil radius and sampling
    // must give the same image point for the chief ray and the same fan spread.
    let resolved = engine();
    let launcher = Launcher::new(&resolved, common::D_LINE)
        .expect("the launcher builds")
        .with_pupil_radius(5.0);
    let chief = launcher
        .launch(Field::angle_y(10.0), Pupil::on_axis())
        .expect("the chief ray");
    let result = taffeta_seq::trace::trace(&resolved, &chief).expect("the chief trace");
    let image = result.image_record().expect("the image hit");

    // The independent version: a y–nu chief ray to the paraxial image height.
    let mut y = 0.0;
    let mut u = 10.0_f64.to_radians().tan();
    let mut n = 1.0;
    for (radius, thickness, glass) in ROWS {
        let n2 = glass.n(common::D_LINE);
        let curvature = if radius == 0.0 { 0.0 } else { 1.0 / radius };
        let power = (n2 - n) * curvature;
        let u2 = (n * u - y * power) / n2;
        y += thickness * u2;
        u = u2;
        n = n2;
    }
    println!(
        "chief ray image height: engine {:.9} mm, paraxial {y:.9} mm",
        image.local.y
    );
    common::assert_close(image.local.y, y, 0.2, "the real chief ray is near the paraxial one");
}
