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

use taffeta_seq::field::Field;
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
        [Some(6.0), Some(6.0), Some(6.0), Some(6.0), Some(6.0), Some(6.0), Some(20.0)],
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
    let detector = report
        .semi_diameter_mm(image)
        .expect("the image plane is sized");
    println!("detector semi-diameter {detector:.9} mm at a 10° field");
    // The 10° chief ray lands at the paraxial image height and the pupil edge
    // ring adds half the beam there, so the detector comes out at 8.82 mm; the
    // preset's 20 mm was three times too generous, and 6 mm would have clipped
    // the field.
    common::assert_close(detector, 8.82027829541442, 1e-9, "the detector radius");
    assert_eq!(report.blocked, 0);
    assert_eq!(system.surfaces[image].semi_diameter_mm(), Some(detector));
}
