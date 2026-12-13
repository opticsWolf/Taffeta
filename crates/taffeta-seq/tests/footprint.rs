// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Clear-aperture sizing on the published prescriptions.
//!
//! The preset gives every Cooke triplet surface tpt's uniform 6 mm, which is
//! less than the beam the declared 6 mm stop admits (the marginal ray needs
//! 8.876 mm at the front surface). The footprint solve measures that beam and
//! writes the numbers down; the unit tests of the solve itself (a singlet whose
//! semi-diameters are hand-computable, a field that dominates) live in
//! `src/footprint.rs`.

mod common;

use taffeta_core::aperture::ApertureShape;
use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::{Field, Pupil};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::presets;
use taffeta_seq::system::{ClearAperture, SequentialSystem};

/// The Cooke triplet with the tutorial's image distance.
fn cooke(catalogue: &taffeta_core::material::MaterialLibrary) -> SequentialSystem {
    presets::cooke_triplet_50mm(catalogue)
        .expect("the Cooke triplet builds")
        .with_image_plane(43.5928, Some(20.0))
        .expect("the image plane is added")
}

#[test]
fn the_cooke_triplet_footprint_is_wider_than_the_preset_apertures() {
    let catalogue = common::catalogue();
    let mut system = cooke(&catalogue).with_solved_apertures();
    assert_eq!(
        system.semi_diameters_mm(),
        [
            Some(6.0),
            Some(6.0),
            Some(6.0),
            Some(6.0),
            Some(6.0),
            Some(6.0),
            Some(20.0)
        ],
        "the preset starts from tpt's uniform 6 mm"
    );

    let report = system
        .solve_semi_diameters(
            &[Field::on_axis(), Field::angle_y(5.0), Field::angle_y(10.0)],
            &[common::D_LINE],
            1.0,
        )
        .expect("the solve runs");

    // Three fields, one wavelength, chief plus the 16-ray pupil edge ring each.
    assert_eq!(report.rays, 3 * (1 + taffeta_seq::FOOTPRINT_RING_SAMPLES));
    assert_eq!(report.blocked, 0, "opening the solved rows leaves nothing to clip");
    // The stop keeps its 6 mm (it defines the pupil), the image plane keeps the
    // 20 mm the preset gave it.
    assert_eq!(report.semi_diameter_mm(3), None);
    assert_eq!(report.semi_diameter_mm(6), None);
    assert_eq!(system.surfaces[3].semi_diameter_mm(), Some(6.0));
    assert_eq!(system.surfaces[6].semi_diameter_mm(), Some(20.0));

    // The measured footprint: the front element is the wide one, and every row
    // needs more than the preset's 6 mm.
    let expected = [8.876160185244856, 8.401398600924052, 6.617530817413785];
    println!("solved clear semi-diameters: {:?}", report.semi_diameters_mm);
    for (index, want) in expected.iter().enumerate() {
        let got = report
            .semi_diameter_mm(index)
            .unwrap_or_else(|| panic!("surface {index} was not sized"));
        common::assert_close(got, *want, 1e-9, "a solved semi-diameter");
        assert!(got > 6.0, "surface {index} needs more than the preset's 6 mm");
    }
    // Rows 4 and 5 are the third element behind the stop; their footprint is a
    // little wider than the stop and the last one is the widest of the three.
    common::assert_close(
        report.semi_diameter_mm(4).unwrap_or(f64::NAN),
        6.561292673607834,
        1e-9,
        "the second crown's front face",
    );
    common::assert_close(
        report.semi_diameter_mm(5).unwrap_or(f64::NAN),
        7.0393237432067215,
        1e-9,
        "the second crown's back face",
    );
    for index in [3, 6] {
        assert_eq!(report.semi_diameter_mm(index), None);
        assert_eq!(system.surfaces[index].clear_aperture, ClearAperture::Fixed);
    }
    // The stop's own beam is not the only thing that grows the rows: the front
    // element needs 48% more clear aperture than the preset gave it.
    common::assert_close(
        report.semi_diameter_mm(0).unwrap_or(f64::NAN) / 6.0,
        1.4794,
        1e-3,
        "front surface growth",
    );

    // A margin widens every solved row and touches nothing else.
    let wide = cooke(&catalogue)
        .with_solved_apertures()
        .solve_semi_diameters(
            &[Field::on_axis(), Field::angle_y(5.0), Field::angle_y(10.0)],
            &[common::D_LINE],
            1.05,
        )
        .expect("the solve runs");
    for index in [0, 1, 2, 4, 5] {
        common::assert_close(
            wide.semi_diameter_mm(index).unwrap_or(f64::NAN),
            1.05 * report.semi_diameter_mm(index).unwrap_or(f64::NAN),
            1e-9,
            "a margined semi-diameter",
        );
    }
    assert_eq!(wide.semi_diameter_mm(3), None);
}

#[test]
fn a_solved_image_plane_is_sized_for_the_field() {
    let catalogue = common::catalogue();
    let mut system = cooke(&catalogue).with_solved_apertures();
    let image = system.len() - 1;
    system.surfaces[image].clear_aperture = ClearAperture::Solved;
    let report = system
        .solve_semi_diameters(&[Field::on_axis(), Field::angle_y(10.0)], &[common::D_LINE], 1.0)
        .expect("the solve runs");
    let detector = report.semi_diameter_mm(image).expect("the image plane is sized");
    println!("detector semi-diameter {detector:.9} mm at a 10° field");
    // The 10° chief ray lands at the paraxial image height and the pupil edge
    // ring adds half the beam there, so the detector comes out at 8.82 mm; the
    // preset's 20 mm was three times too generous, and 6 mm would have clipped
    // the field.
    common::assert_close(detector, 8.82027829541442, 1e-9, "the detector radius");
    assert_eq!(report.blocked, 0);
    assert_eq!(system.surfaces[image].semi_diameter_mm(), Some(detector));
}

/// A plano-convex singlet with the stop on its flat front face, as in the
/// unit tests of the solve: the footprint is a circle at every surface.
fn singlet(stop_radius_mm: f64) -> SequentialSystem {
    SystemBuilder::new()
        .row(Row::new(0.0, 10.0).glass("N-BK7").semi_diameter(stop_radius_mm))
        .row(Row::new(-51.68, 0.0).solve_semi_diameter())
        .with_stop(0)
        .build(&common::catalogue())
        .expect("the singlet builds")
        .with_image_plane(95.0, Some(20.0))
        .expect("the image plane is added")
}

#[test]
fn a_round_footprint_keeps_a_circular_aperture() {
    // On axis in a rotationally symmetric system the footprint is a circle, so
    // the solve must write the circle it always did — not an ellipse whose axes
    // differ in the twelfth digit.
    let mut system = singlet(5.0);
    let report = system
        .solve_semi_diameters(&[Field::on_axis()], &[common::D_LINE], 1.0)
        .expect("the solve runs");
    assert_eq!(report.elliptical, 0, "a singlet on axis has a round footprint");
    let solved = report.semi_diameter_mm(1).expect("the back surface is sized");
    match system.surfaces[1].surface.aperture.as_ref().map(|a| a.shape.clone()) {
        Some(ApertureShape::Circular { radius_mm }) => {
            common::assert_close(radius_mm, solved, 0.0, "the circular radius is the report's");
        }
        other => panic!("expected a circular aperture, got {other:?}"),
    }
    // And it is still the marginal ray's height: 5 mm of stop, less the ring's
    // part in a million.
    assert!(
        (solved - 5.0).abs() < 1e-4,
        "the back surface takes the marginal height, got {solved}"
    );
}

#[test]
fn an_oblique_footprint_is_stretched_into_an_ellipse() {
    // 10° of field through a 20 mm plate stretches the footprint along the
    // plane of incidence, so the solve squeezes the across-the-page axis.
    let mut system = SystemBuilder::new()
        .row(Row::new(0.0, 20.0).glass("N-BK7").semi_diameter(2.0))
        .row(Row::new(0.0, 0.0).solve_semi_diameter())
        .with_stop(0)
        .build(&common::catalogue())
        .expect("the plate builds")
        .with_image_plane(50.0, Some(20.0))
        .expect("the image plane is added");
    let report = system
        .solve_semi_diameters(&[Field::on_axis(), Field::angle_y(10.0)], &[common::D_LINE], 1.0)
        .expect("the solve runs");
    assert_eq!(
        report.elliptical, 1,
        "the plate's back face is the one that is stretched"
    );
    let solved = report.semi_diameter_mm(1).expect("the back surface is sized");
    let shape = system.surfaces[1]
        .surface
        .aperture
        .as_ref()
        .map(|aperture| aperture.shape.clone())
        .expect("the back face has an aperture");
    match shape {
        ApertureShape::Elliptical {
            semi_axis_x_mm,
            semi_axis_y_mm,
        } => {
            println!("plate back face: {semi_axis_x_mm} x {semi_axis_y_mm} mm, report {solved}");
            // The major axis keeps the largest radial height, which is the
            // number the report always quoted.
            common::assert_close(semi_axis_y_mm, solved, 0.0, "the major semi-axis is the report's");
            assert!(semi_axis_x_mm < semi_axis_y_mm, "the stretch is meridional");
            // A circle would have needed 4.3048 mm of glass across the page;
            // the ellipse needs 0.6947 of that.
            let area_ratio = semi_axis_x_mm / semi_axis_y_mm;
            assert!(
                (0.6..0.75).contains(&area_ratio),
                "expected the across-the-page axis to come out near 0.67 of the meridian, got \
                 {area_ratio}"
            );
        }
        other => panic!("expected an elliptical aperture, got {other:?}"),
    }
}

#[test]
fn every_traced_footprint_point_lies_inside_a_solved_aperture() {
    // The solve's own ring is 16 samples per field, so a conservative aperture
    // is not the same thing as an aperture through its samples. Sample far more
    // finely — 256 points on the stop edge and four inner rings — and check the
    // public `Aperture::contains`, which is what the tracer vignettes with.
    let catalogue = common::catalogue();
    let mut system = cooke(&catalogue).with_solved_apertures();
    let fields = [Field::on_axis(), Field::angle_y(5.0), Field::angle_y(10.0)];
    let report = system
        .solve_semi_diameters(&fields, &[common::D_LINE], 1.0)
        .expect("the solve runs");
    println!(
        "solved {:?}, {} elliptical",
        report.semi_diameters_mm, report.elliptical
    );
    assert!(
        report.elliptical > 0,
        "the Cooke's obliquely seen rows have to be elliptical"
    );
    for (index, surface) in system.surfaces.iter().enumerate() {
        println!(
            "  surface {index}: {:?}",
            surface.surface.aperture.as_ref().map(|a| a.shape.clone())
        );
    }

    let resolved = system.resolve().expect("the solved system resolves");
    let entrance_pupil = ParaxialSystem::new(&resolved, common::D_LINE)
        .expect("the paraxial model")
        .entrance_pupil()
        .expect("the stop defines an entrance pupil");
    let launcher = Launcher::new(&resolved, common::D_LINE)
        .expect("the launcher builds")
        .with_mode(AimingMode::RealIterative)
        .with_pupil_radius(entrance_pupil.semi_diameter_mm);

    let mut checked = 0usize;
    for field in fields {
        for (count, radius) in [(256usize, 1.0 - 1e-6), (32, 0.8), (32, 0.5), (32, 0.2)] {
            for k in 0..count {
                let pupil = Pupil::from_polar(radius, std::f64::consts::TAU * k as f64 / count as f64);
                let ray = launcher.launch(field, pupil).expect("the launch");
                let traced = taffeta_seq::trace::trace(&resolved, &ray).expect("the trace");
                for record in &traced.records {
                    if !system.surfaces[record.index].clear_aperture.is_solved() {
                        continue;
                    }
                    let aperture = system.surfaces[record.index]
                        .surface
                        .aperture
                        .as_ref()
                        .expect("a solved surface has an aperture");
                    assert!(
                        aperture.contains(record.local.x, record.local.y),
                        "surface {} clipped a footprint point ({}, {}) with {:?}",
                        record.index,
                        record.local.x,
                        record.local.y,
                        aperture.shape
                    );
                    checked += 1;
                }
            }
        }
    }
    // 5 solved rows behind the stop, plus the three in front of it.
    assert!(checked > 5000, "only {checked} hits were checked");
}
