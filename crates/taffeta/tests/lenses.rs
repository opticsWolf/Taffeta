// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The lens builders: do they hit their focal length, and is the achromat
//! achromatic?
//!
//! Every focal length here is measured by `taffeta-seq`'s own paraxial trace of
//! the built system — not by the ABCD composition the builder solved with — so a
//! builder that got a sign or an index step wrong cannot pass by being
//! self-consistent.

use std::sync::Arc;

use taffeta::lenses::{Achromat, AchromatSpec, Singlet, SingletSpec, fold_mirror};
use taffeta_core::material::{Constant, MaterialLibrary, lines};
use taffeta_materials::presets;
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::{Conjugate, SequentialSystem};

/// The built-in presets, plus air under its own name for the fold test.
fn catalogue() -> MaterialLibrary {
    presets()
}

/// The focal length `taffeta-seq` measures for a built system at a wavelength.
fn efl(system: &SequentialSystem, wavelength_nm: f64) -> f64 {
    let resolved = system.resolve().expect("the system resolves");
    ParaxialSystem::new(&resolved, wavelength_nm)
        .expect("the paraxial model builds")
        .efl()
        .expect("the system has a focus")
}

/// The back focal distance `taffeta-seq` measures.
fn bfl(system: &SequentialSystem, wavelength_nm: f64) -> f64 {
    let resolved = system.resolve().expect("the system resolves");
    ParaxialSystem::new(&resolved, wavelength_nm)
        .expect("the paraxial model builds")
        .bfl()
        .expect("the system has a focus")
}

/// The relative difference between two numbers.
fn relative(actual: f64, expected: f64) -> f64 {
    (actual - expected).abs() / expected.abs().max(actual.abs()).max(1e-300)
}

#[track_caller]
fn assert_relative(actual: f64, expected: f64, tolerance: f64, what: &str) {
    assert!(
        relative(actual, expected) <= tolerance,
        "{what}: {actual} and {expected} differ by more than {tolerance} relative"
    );
}

#[test]
fn a_singlet_hits_its_focal_length() {
    let catalogue = catalogue();
    // Focal length, bending, glass, centre thickness: converging, diverging,
    // plano-convex both ways, a meniscus, and a fast one.
    for (focal_length_mm, bending, glass, thickness_mm) in [
        (100.0, 0.0, "N-BK7", 4.0),
        (-50.0, 0.0, "N-BK7", 2.0),
        (100.0, 1.0, "N-SK16", 5.0),
        (100.0, -1.0, "N-SK16", 5.0),
        (80.0, 0.5, "F2", 6.0),
        (25.0, 0.0, "N-SF11", 3.0),
    ] {
        let spec = SingletSpec::new(focal_length_mm, glass)
            .expect("a singlet spec")
            .bending(bending)
            .thickness_mm(thickness_mm);
        let singlet = Singlet::design(&spec, &catalogue)
            .unwrap_or_else(|error| panic!("f {focal_length_mm} X {bending}: {error}"));
        let system = singlet.build(&catalogue).expect("the singlet builds");
        // The engine's paraxial trace, not the builder's own solve.
        let measured = efl(&system, lines::D);
        assert_relative(
            measured,
            focal_length_mm,
            1e-9,
            &format!("f {focal_length_mm} X {bending}"),
        );
        assert_relative(measured, focal_length_mm, 1e-6, "the required 1e-6");
        // The back focal distance the builder reports is the one the engine
        // measures, so the image plane it appends is the focus.
        assert_relative(bfl(&system, lines::D), singlet.back_focal_distance_mm, 1e-9, "BFL");
        // The image plane is the last row, and the last optical row is the
        // singlet's back surface. A diverging singlet has a virtual focus, so it
        // gets no plane.
        if focal_length_mm > 0.0 {
            assert_eq!(system.len(), 3, "two glass surfaces and the image");
            assert_eq!(system.image_index(), Some(2));
        } else {
            assert_eq!(system.len(), 2, "the focus is in front of the lens");
            assert_eq!(system.image_index(), None);
        }
    }
}

#[test]
fn the_bending_chooses_the_shape() {
    let catalogue = catalogue();
    let design = |bending: f64| {
        Singlet::design(
            &SingletSpec::new(100.0, "N-BK7").expect("a spec").bending(bending),
            &catalogue,
        )
        .expect("the singlet solves")
    };
    // X = 1 is plano-convex with a flat back, X = −1 with a flat front.
    let plano_back = design(1.0);
    assert!(
        plano_back.back_radius_mm.is_infinite(),
        "{:?}",
        plano_back.back_radius_mm
    );
    assert!(plano_back.front_radius_mm.is_finite());
    let plano_front = design(-1.0);
    assert!(plano_front.front_radius_mm.is_infinite());
    assert!(plano_front.back_radius_mm.is_finite());
    // X = 0 is equiconvex: equal radii, opposite signs.
    let equiconvex = design(0.0);
    assert_relative(
        equiconvex.front_radius_mm,
        -equiconvex.back_radius_mm,
        1e-12,
        "equiconvex",
    );
    // Plano-convex with the curve first is the shape a plano-convex lens is
    // normally drawn with: a shorter radius than the equiconvex one.
    assert!(plano_back.front_radius_mm > 0.0 && plano_back.front_radius_mm < equiconvex.front_radius_mm);
}

#[test]
fn an_impossible_singlet_is_refused() {
    let catalogue = catalogue();
    // A semi-diameter that would cut through the lens.
    let spec = SingletSpec::new(20.0, "N-BK7")
        .expect("a spec")
        .thickness_mm(2.0)
        .semi_diameter_mm(10.0);
    let error = Singlet::design(&spec, &catalogue).expect_err("no edge thickness");
    assert!(error.to_string().contains("edge thickness"), "{error}");
    // A glass the catalogue does not hold, named.
    let missing = SingletSpec::new(100.0, "unobtainium").expect("a spec");
    match Singlet::design(&missing, &catalogue) {
        Err(taffeta::Error::UnknownGlass { name, .. }) => assert_eq!(name, "unobtainium"),
        other => panic!("expected an unknown glass, got {other:?}"),
    }
    // A thickness that is not a thickness.
    let no_thickness = SingletSpec::new(100.0, "N-BK7").expect("a spec").thickness_mm(0.0);
    assert!(Singlet::design(&no_thickness, &catalogue).is_err());
}

#[test]
fn an_achromat_hits_its_focal_length() {
    let catalogue = catalogue();
    for (focal_length_mm, crown, flint) in [
        (100.0, "N-SK16", "F2"),
        (100.0, "N-BK7", "N-SF11"),
        (50.0, "N-SK16", "F2"),
        (-80.0, "N-BK7", "F2"),
    ] {
        let spec = AchromatSpec::new(focal_length_mm, crown, flint)
            .expect("an achromat spec")
            .thicknesses_mm(5.0, 4.0)
            .semi_diameter_mm(10.0);
        let achromat = Achromat::design(&spec, &catalogue)
            .unwrap_or_else(|error| panic!("f {focal_length_mm} {crown}/{flint}: {error}"));
        // The crown is the low-index, high-Abbe glass of the pair.
        assert!(
            achromat.abbe_numbers[0] > achromat.abbe_numbers[1],
            "{crown} V {} against {flint} V {}",
            achromat.abbe_numbers[0],
            achromat.abbe_numbers[1]
        );
        let system = achromat.build(&catalogue).expect("the achromat builds");
        // A diverging doublet has a virtual focus, so no image plane is added.
        let rows = if focal_length_mm > 0.0 { 4 } else { 3 };
        assert_eq!(system.len(), rows, "the surfaces and, when real, the image");
        let measured = efl(&system, lines::D);
        assert_relative(measured, focal_length_mm, 1e-9, &format!("{crown}/{flint}"));
        assert_relative(measured, focal_length_mm, 1e-6, "the required 1e-6");
        assert_relative(bfl(&system, lines::D), achromat.back_focal_distance_mm, 1e-9, "BFL");
        // A cemented pair shares its middle surface.
        assert!(achromat.radii_mm.iter().all(|radius| radius.is_finite()));
    }
}

#[test]
fn the_achromat_is_achromatic() {
    let catalogue = catalogue();
    let focal_length_mm = 100.0;
    let achromat = Achromat::design(
        &AchromatSpec::new(focal_length_mm, "N-SK16", "F2")
            .expect("an achromat spec")
            .thicknesses_mm(5.0, 4.0)
            .semi_diameter_mm(10.0),
        &catalogue,
    )
    .expect("the achromat solves");
    let achromat_system = achromat.build(&catalogue).expect("the achromat builds");
    let shift_fc = |system: &SequentialSystem| (efl(system, lines::F) - efl(system, lines::C)).abs();

    // The same power in the crown alone, plano-convex like the doublet's crown.
    let singlet = Singlet::design(
        &SingletSpec::new(focal_length_mm, "N-SK16")
            .expect("a spec")
            .bending(1.0)
            .thickness_mm(9.0),
        &catalogue,
    )
    .expect("the singlet solves");
    let singlet_system = singlet.build(&catalogue).expect("the singlet builds");

    let achromat_shift = shift_fc(&achromat_system);
    let singlet_shift = shift_fc(&singlet_system);
    assert!(
        achromat_shift < singlet_shift,
        "the achromat's F–C shift {achromat_shift} mm must be smaller than the singlet's \
         {singlet_shift} mm"
    );
    // 0.11 mm against 1.65 mm for the N-SK16/F2 pair (the published SK16 crown
    // modelled with N-SK16): the cemented doublet leaves its secondary spectrum,
    // because the two partial dispersions differ. That is a sixteenth of a
    // singlet's spread, and it is not zero.
    assert!(
        achromat_shift < 0.1 * singlet_shift,
        "the cemented pair leaves a secondary spectrum of about a sixteenth of the singlet's: \
         {achromat_shift} against {singlet_shift} mm"
    );
    assert!(
        achromat_shift > 0.0,
        "a real pair is achromatic to the second order only"
    );
}

#[test]
fn an_achromat_needs_two_different_glasses() {
    let catalogue = catalogue();
    let same = AchromatSpec::new(100.0, "N-BK7", "N-BK7").expect("a spec");
    let error = Achromat::design(&same, &catalogue).expect_err("no achromatic split");
    assert!(error.to_string().contains("Abbe"), "{error}");
}

#[test]
fn the_fold_mirror_turns_the_axis_by_its_angle() {
    // A flat surface 20 mm along the folded axis: where it lands says which way
    // the axis went.
    let folded = |fold_deg: f64| -> taffeta_core::Vec3 {
        let mut catalogue = MaterialLibrary::new();
        catalogue.insert(Arc::new(Constant::real("air", 1.0)));
        let system = SystemBuilder::new()
            .row(fold_mirror(fold_deg, Some(8.0)).expect("a fold mirror").thickness(20.0))
            .row(taffeta_seq::builder::Row::new(0.0, 0.0).semi_diameter(20.0))
            .build(&catalogue)
            .expect("the folded system builds")
            .resolve()
            .expect("it resolves");
        system.surfaces()[1].vertex()
    };

    let ninety = folded(90.0);
    assert_close(ninety, taffeta_core::Vec3::new(0.0, 20.0, 0.0), 1e-12, "a 90° fold");
    let forty_five = folded(45.0);
    let half = core::f64::consts::FRAC_PI_4;
    assert_close(
        forty_five,
        taffeta_core::Vec3::new(0.0, 20.0 * half.sin(), 20.0 * half.cos()),
        1e-12,
        "a 45° fold",
    );
    // A normal-incidence mirror sends the axis straight back, which is a 180°
    // turn; a grazing one leaves it alone, which is 0°.
    assert_close(
        folded(180.0),
        taffeta_core::Vec3::new(0.0, 0.0, -20.0),
        1e-12,
        "a retroreflection",
    );
    assert_close(
        folded(0.0),
        taffeta_core::Vec3::new(0.0, 0.0, 20.0),
        1e-12,
        "a grazing mirror",
    );
    // A turn outside [−180, 180] has no mirror orientation.
    assert!(fold_mirror(180.5, None).is_err());
    assert!(fold_mirror(90.0, Some(0.0)).is_err());
}

#[track_caller]
fn assert_close(actual: taffeta_core::Vec3, expected: taffeta_core::Vec3, tolerance: f64, what: &str) {
    assert!(
        (actual - expected).norm() <= tolerance,
        "{what}: {actual:?} is not {expected:?}"
    );
}

#[test]
fn a_folded_system_still_focuses() {
    // A plano-convex singlet, a 90° fold, then the image 60 mm down the folded
    // leg: the trace must reach the image and the focussing must be unchanged.
    let catalogue = catalogue();
    let singlet = Singlet::design(
        &SingletSpec::new(100.0, "N-BK7")
            .expect("a spec")
            .bending(1.0)
            .thickness_mm(4.0)
            .semi_diameter_mm(12.0)
            .without_image_plane(),
        &catalogue,
    )
    .expect("the singlet solves");
    let system = SystemBuilder::new()
        .with_conjugate(Conjugate::Infinite)
        .row(
            Row::new(singlet.front_radius_mm, 4.0)
                .glass("N-BK7")
                .semi_diameter(12.0),
        )
        .row(Row::new(singlet.back_radius_mm, 20.0).semi_diameter(12.0))
        .row(fold_mirror(90.0, Some(12.0)).expect("a fold mirror"))
        .build(&catalogue)
        .expect("the folded system builds")
        .with_image_plane(40.0, Some(12.0))
        .expect("the image plane");
    let resolved = system.resolve().expect("it resolves");
    // The mirror sits 24 mm down the axis and the image 40 mm along +y from it.
    assert_close(
        resolved.surfaces()[2].vertex(),
        taffeta_core::Vec3::new(0.0, 0.0, 24.0),
        1e-12,
        "the mirror",
    );
    let image = &resolved.surfaces()[3];
    assert_close(
        image.vertex(),
        taffeta_core::Vec3::new(0.0, 40.0, 24.0),
        1e-12,
        "the folded image",
    );
    // And the focal length is the singlet's: a fold does not change power.
    let paraxial = ParaxialSystem::new(&resolved, lines::D).expect("the paraxial model");
    assert_relative(paraxial.efl().expect("a focus"), 100.0, 1e-9, "the folded EFL");
}
