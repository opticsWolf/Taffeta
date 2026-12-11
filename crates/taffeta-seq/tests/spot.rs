// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Spot diagrams, ray fans and multi-wavelength tracing.
//!
//! The Cooke triplet's on-axis RMS spot radius is computed twice: by this crate
//! and by the from-scratch tracer in `tests/cross_check.rs`, which shares no code
//! with it. The collected Optiland tutorial value is discussed where the numbers
//! are asserted.

mod common;

use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::analysis::{FanAxis, PupilPattern, RayFan, SpotDiagram};
use taffeta_seq::field::{Field, Pupil};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::presets;

/// The Cooke triplet with the tutorial's 43.5928 mm image distance and an image
/// plane wide enough not to clip anything.
fn cooke_with_image() -> taffeta_seq::ResolvedSystem {
    let catalogue = common::catalogue();
    let system = presets::cooke_triplet_50mm(&catalogue)
        .expect("the Cooke triplet builds")
        .with_image_plane(43.5928, Some(20.0))
        .expect("the image plane is added");
    system.resolve().expect("the prescription resolves")
}

#[test]
fn the_cooke_triplet_on_axis_spot_radius_is_cross_checked() {
    let resolved = cooke_with_image();
    // The tutorial's aperture is an entrance pupil diameter of 10 mm, so the
    // normalized pupil radius is 5 mm; the semi-diameters are tpt's 6 mm.
    let launcher = Launcher::new(&resolved, common::D_LINE)
        .expect("the launcher builds")
        .with_pupil_radius(5.0)
        .with_mode(AimingMode::Paraxial);
    let spot = SpotDiagram::compute_with(&launcher, Field::on_axis(), PupilPattern::hexapolar(6))
        .expect("the spot diagram computes");
    assert_eq!(spot.used(), spot.points.len(), "no ray may be clipped");

    let rms = spot.rms_radius_mm;
    println!(
        "Cooke triplet on axis, EPD 10 mm: rms {rms:.9} mm, geo {:.9} mm",
        spot.geometric_radius_mm
    );
    // `tests/cross_check.rs` traces the same prescription with its own
    // sphere-by-sphere Snell code and its own hexapolar sampling; it reports
    // 0.010743470 mm and an EFL of 50.001378 mm, which is what this engine
    // reports as well, so the number is pinned to 1e-9 mm.
    common::assert_close(rms, 0.010743470, 1e-9, "the independently computed RMS radius");
    common::assert_close(spot.geometric_radius_mm, 0.015937347, 1e-9, "the geometric radius");
    common::assert_close(spot.centroid.norm(), 0.0, 1e-12, "the axial centroid");

    // Optiland's "Tutorial 3d" reports 0.03120 mm for this design at 588 nm.
    // That number is not reproduced here and cannot be, from tpt's
    // transcription: the tutorial publishes neither its semi-diameters nor its
    // final image distance, and the collected prescription's 6 mm
    // semi-diameters already clip a pupil that fills its own stop (the marginal
    // ray reaches 6.04 mm at surface 2). Filling the declared stop therefore
    // loses the outer rings, and the spot it leaves is *smaller*, not larger:
    let full = Launcher::new(&resolved, common::D_LINE)
        .expect("the launcher builds")
        .with_mode(AimingMode::Paraxial);
    let full_spot = SpotDiagram::compute_with(&full, Field::on_axis(), PupilPattern::hexapolar(6))
        .expect("the spot diagram computes");
    println!(
        "filling the declared 6 mm stop: rms {:.9} mm, {} of {} rays clipped",
        full_spot.rms_radius_mm,
        full_spot.blocked(),
        full_spot.points.len()
    );
    assert!(full_spot.blocked() > 0, "the declared stop cannot be filled");
    assert!(
        (full_spot.rms_radius_mm - 0.03120).abs() / 0.03120 > 0.2,
        "the tutorial value is not this system's"
    );
}

#[test]
fn the_spot_radius_grows_with_the_pupil_and_the_field() {
    let resolved = cooke_with_image();
    let launcher = Launcher::new(&resolved, common::D_LINE)
        .expect("the launcher builds")
        .with_pupil_radius(5.0);
    let mut previous = 0.0;
    for rings in [2, 4, 6] {
        let spot =
            SpotDiagram::compute_with(&launcher, Field::on_axis(), PupilPattern::hexapolar(rings))
                .expect("the spot diagram computes");
        assert!(spot.rms_radius_mm > previous, "more rings must see more aberration");
        previous = spot.rms_radius_mm;
    }

    // An off-axis field is aberrated and its centroid sits at the paraxial image
    // height.
    let paraxial = ParaxialSystem::new(&resolved, common::D_LINE).expect("the paraxial model");
    let field_angle = 10.0;
    let spot =
        SpotDiagram::compute_with(&launcher, Field::angle_y(field_angle), PupilPattern::hexapolar(4))
            .expect("the spot diagram computes");
    let image_height = paraxial.paraxial_image_height(field_angle).expect("the chief ray");
    println!(
        "field {field_angle}°: centroid y {:.6} mm, paraxial image height {image_height:.6} mm, rms {:.6} mm",
        spot.centroid.y, spot.rms_radius_mm
    );
    assert!(
        spot.used() * 2 >= spot.points.len(),
        "most of the bundle must survive: {} of {}",
        spot.used(),
        spot.points.len()
    );
    assert!(spot.centroid.y.abs() > 5.0, "the field must move the spot");
    common::assert_close(spot.centroid.y, image_height, 0.05, "centroid vs paraxial image height");
    assert!(spot.rms_radius_mm > 0.001, "an off-axis spot is aberrated");
}

#[test]
fn the_ray_fan_spans_the_pupil_and_shows_the_chief_ray_on_axis() {
    let resolved = cooke_with_image();
    let launcher = Launcher::new(&resolved, common::D_LINE)
        .expect("the launcher builds")
        .with_pupil_radius(5.0);
    let fan = RayFan::compute_with(&launcher, Field::on_axis(), FanAxis::Tangential, 11)
        .expect("the fan computes");
    assert_eq!(fan.points.len(), 11);
    let abscissae = fan.abscissae();
    common::assert_close(*abscissae.first().unwrap_or(&0.0), -1.0, 1e-12, "the fan start");
    common::assert_close(*abscissae.last().unwrap_or(&0.0), 1.0, 1e-12, "the fan end");
    assert!(fan.peak_to_valley_mm() > 0.0, "an uncorrected system has a fan spread");

    // The chief ray of the axial field lands on the axis.
    let chief = launcher.launch(Field::on_axis(), Pupil::on_axis()).expect("the chief ray");
    let result = taffeta_seq::trace::trace(&resolved, &chief).expect("the chief trace");
    let image = result.image_record().expect("the image hit");
    common::assert_close(image.local.y, 0.0, 1e-12, "the axial chief ray");

    // A sagittal fan is odd-symmetric about its centre for the axial field.
    let sagittal = RayFan::compute_with(&launcher, Field::on_axis(), FanAxis::Sagittal, 5)
        .expect("the fan computes");
    let values = sagittal.values();
    let (first, last) = (values.first().copied().unwrap_or(0.0), values.last().copied().unwrap_or(0.0));
    common::assert_close(first + last, 0.0, 1e-12, "the axial fan is symmetric");
}

#[test]
fn every_wavelength_gets_its_own_indices() {
    let resolved = cooke_with_image();
    let efl = |nm: f64| {
        ParaxialSystem::new(&resolved, nm)
            .expect("the paraxial model")
            .efl()
            .expect("the triplet focuses")
    };
    let (d, f, c) = (efl(common::D_LINE), efl(486.1327), efl(656.2725));
    println!("Cooke triplet EFL: F {f:.6} mm, d {d:.6} mm, C {c:.6} mm");
    assert!((f - c).abs() > 0.05, "the triplet must show chromatic focal shift");
    // The d line sits between the two, as a crown-flint-crown design does.
    assert!((f - d).signum() != (c - d).signum(), "the d line lies between F and C");

    let launcher = Launcher::new(&resolved, 486.1327)
        .expect("the launcher builds")
        .with_pupil_radius(5.0);
    let spot = SpotDiagram::compute_with(&launcher, Field::on_axis(), PupilPattern::hexapolar(4))
        .expect("the spot diagram computes");
    assert!(spot.rms_radius_mm > 0.0);
    assert_eq!(spot.wavelength_nm, 486.1327);
}
