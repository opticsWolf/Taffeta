// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Optical path and wavefront error.
//!
//! Two gates: the per-surface optical paths add up to the trace's own total
//! (the collected OpticsLab loop kept no path length at all, so every consumer
//! recomputed it), and a perfect paraboloid has a flat on-axis wavefront while a
//! sphere does not.

mod common;

use std::sync::Arc;

use taffeta_core::material::Vacuum;
use taffeta_core::types::{Ray, Vec3};
use taffeta_core::{Aperture, Conic, Surface, interaction};
use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::analysis::Wavefront;
use taffeta_seq::analysis::sampling::PupilPattern;
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::Field;
use taffeta_seq::system::{SeqSurface, SequentialSystem};
use taffeta_seq::trace;

/// A mirror of the given conic constant and radius plus an image plane at
/// `distance_mm`, with a `semi_diameter_mm` stop.
fn mirror_system(radius_mm: f64, conic: f64, semi_diameter_mm: f64, distance_mm: f64) -> SequentialSystem {
    let mut system = SequentialSystem::vacuum();
    let mirror = Surface::new(
        Arc::new(Conic::from_radius(radius_mm, conic).expect("a conic mirror")),
        Arc::new(interaction::Reflective::default()),
    )
    .with_aperture(Aperture::circular(semi_diameter_mm));
    system.push(SeqSurface::new(mirror, Arc::new(Vacuum), distance_mm));
    system.push(SeqSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::PassThrough)),
        Arc::new(Vacuum),
        0.0,
    ));
    system
}

#[test]
fn the_per_surface_optical_paths_add_up_to_the_total() {
    let catalogue = common::dispersive_catalogue();
    let system = SystemBuilder::new()
        .row(Row::new(51.68, 4.0).glass("N-BK7").semi_diameter(12.5))
        .row(Row::new(-51.68, 95.0).semi_diameter(12.5))
        .build(&catalogue)
        .expect("the singlet builds")
        .with_image_plane(95.0, Some(12.5))
        .expect("the image plane is added");
    let resolved = system.resolve().expect("the singlet resolves");
    let ray = Ray::new(Vec3::new(0.0, 3.0, -10.0), Vec3::z(), common::D_LINE, 1.0).expect("the ray");
    let result = trace::trace(&resolved, &ray).expect("the trace runs");
    assert!(result.blocked.is_none());

    let summed: f64 = result.records.iter().map(|r| r.opl_mm).sum();
    common::assert_close(summed, result.opl_mm, 1e-12, "the sum of the segments");
    common::assert_close(
        result.records.last().expect("the image").cumulative_opl_mm,
        result.opl_mm,
        1e-12,
        "the last cumulative value",
    );
    // Each segment is n·t in the medium the ray is actually in, so the path
    // through the glass is longer than the geometric distance.
    let glass: f64 = result
        .records
        .iter()
        .filter(|r| r.n_before > 1.0)
        .map(|r| r.opl_mm)
        .sum();
    assert!(glass > 0.0);
    assert!(result.opl_mm > result.path_mm, "glass adds optical path");
}

#[test]
fn a_perfect_paraboloid_has_a_flat_on_axis_wavefront() {
    // k = −1, |R| = 100: a perfect image at 50 mm. The mirror is oversized so
    // that a 10 mm pupil never touches the rim.
    let resolved = mirror_system(-100.0, -1.0, 20.0, 50.0).resolve().expect("resolves");
    let launcher = Launcher::new(&resolved, common::D_LINE)
        .expect("the launcher builds")
        .with_pupil_radius(10.0)
        .with_mode(AimingMode::Paraxial);
    let wavefront = Wavefront::compute_with(&launcher, Field::on_axis(), PupilPattern::hexapolar(4))
        .expect("the wavefront computes");
    assert_eq!(
        wavefront.used(),
        wavefront.samples.len(),
        "every ray must reach the image"
    );
    common::assert_close(wavefront.reference_radius_mm, 50.0, 1e-9, "the reference radius");
    let rms = wavefront.rms_waves.unwrap_or(f64::NAN);
    let pv = wavefront.peak_to_valley_waves.unwrap_or(f64::NAN);
    println!("paraboloid on axis: rms {rms:e} waves, PV {pv:e} waves");
    assert!(rms < 1e-6, "the RMS wavefront must vanish, got {rms:e} waves");
    assert!(pv < 1e-6, "the PV wavefront must vanish, got {pv:e} waves");
}

#[test]
fn a_spherical_mirror_has_spherical_aberration() {
    // The same mirror with k = 0: the wavefront must show third-order spherical
    // aberration, and the RMS must grow with the pupil.
    let resolved = mirror_system(-100.0, 0.0, 20.0, 50.0).resolve().expect("resolves");
    let mut previous = 0.0;
    for radius in [5.0_f64, 9.0] {
        let launcher = Launcher::new(&resolved, common::D_LINE)
            .expect("the launcher builds")
            .with_pupil_radius(radius)
            .with_mode(AimingMode::Paraxial);
        let wavefront = Wavefront::compute_with(&launcher, Field::on_axis(), PupilPattern::hexapolar(4))
            .expect("the wavefront computes");
        let rms = wavefront.rms_waves.unwrap_or(f64::NAN);
        let pv = wavefront.peak_to_valley_waves.unwrap_or(f64::NAN);
        println!("sphere at radius {radius} mm: rms {rms:.6} waves, PV {pv:.6} waves");
        assert!(rms > 0.01, "a sphere must not be aberration free, got {rms:e}");
        assert!(rms > previous, "the aberration grows with the pupil");
        previous = rms;
    }
}

#[test]
fn the_opd_of_an_off_axis_field_is_referred_to_the_chief_ray() {
    let catalogue = common::catalogue();
    let system = presets_cooke(&catalogue);
    let resolved = system.resolve().expect("resolves");
    let wavefront = Wavefront::compute(
        &resolved,
        Field::angle_y(5.0),
        common::D_LINE,
        PupilPattern::cross(2),
        AimingMode::Paraxial,
    )
    .expect("the wavefront computes");
    // The chief ray itself sits at OPD 0 by construction.
    let chief = wavefront
        .samples
        .iter()
        .find(|s| s.pupil == taffeta_seq::Pupil::on_axis())
        .expect("the chief sample");
    common::assert_close(chief.opd_waves.unwrap_or(f64::NAN), 0.0, 1e-9, "the chief ray's OPD");
    assert!(wavefront.rms_waves.is_some());
}

fn presets_cooke(catalogue: &taffeta_core::material::MaterialLibrary) -> SequentialSystem {
    taffeta_seq::presets::cooke_triplet_50mm(catalogue)
        .expect("the Cooke triplet builds")
        .with_image_plane(43.5928, Some(6.0))
        .expect("the image plane is added")
}
