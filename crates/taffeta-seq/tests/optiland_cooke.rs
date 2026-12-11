// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Optiland's "Tutorial 3d" Cooke triplet, checked against the numbers the
//! tutorial publishes.
//!
//! The tutorial's last cell prints RMS spot radii: 0.03072 / 0.03120 / 0.03341 mm
//! on axis at 0.486 / 0.588 / 0.656 µm, and 0.02225 / 0.04768 mm at its 0.7 and
//! 1.0 relative fields at 0.588 µm. All six are reproduced here, and the
//! assumption set that does it is written down in `MILESTONE.md` §2.
//!
//! The off-axis pair used to come out 2.8–3.4× too large (0.075153 / 0.135608
//! mm) for exactly one reason, and it was Taffeta's: `Launcher` read the axial
//! position of the entrance pupil out of `ParaxialSystem::entrance_pupil()`,
//! which needs the stop's **clear semi-diameter** for its size and returned
//! `Err` without one. Optiland's model has no clear apertures at all, so the
//! launcher fell back to a pupil plane at the first surface's vertex and every
//! off-axis beam was displaced sideways by its field slope times the pupil
//! distance. On axis that is a no-op, which is why only the off-axis entries
//! disagreed. The pupil's *place* comes from the stop's index alone, so the
//! launcher now uses `ParaxialSystem::entrance_pupil_position()`, and an EPD
//! launch no longer depends on whether the stop carries an aperture.
//!
//! It is *not* `presets::cooke_triplet_50mm`'s prescription: that is
//! tpt-optics' transcription of the same design with a uniform 6 mm
//! semi-diameter and a 43.5928 mm image distance, and it traces to a spot three
//! times smaller. The two are recorded side by side below.
//!
//! Everything here is taken from Optiland's own sources, vendored read-only in
//! `Optiland/`:
//!
//! - the prescription is the variable table of
//!   `docs/examples/Tutorial_3d_Optimization_Case_Study_Cooke_Triplet.ipynb`
//!   after the last optimisation (radii 19.2459, -991.597, -35.6705, 23.7161,
//!   995.722, -22.5734 mm; its surface-6 thickness is the 39.0944 mm image
//!   distance);
//! - the aperture is an entrance pupil diameter of 10 mm (`EPDAperture`), so the
//!   beam is defined by the pupil, not by the stop's clear size;
//! - the stop is Optiland's surface 4, the back of the F2 element: row 3 here;
//! - the fields are angles of 0°, 14° and 20°, the wavelengths 0.4861, 0.5876
//!   (primary) and 0.6563 µm;
//! - `SpotDiagram` samples the pupil hexapolarly with 6 rings (`num_rings=6`,
//!   `distribution="hexapolar"`, 127 rays) and reports `sqrt(mean(x² + y²))`
//!   about the chief ray;
//! - `optiland/surfaces/` has no clear-aperture clipping at all — no surface
//!   carries a `semi_diameter` in that model — so nothing vignettes the beam;
//! - the pupil is Optiland's **paraxial entrance pupil**, in an `AngleField`
//!   frame: an infinite-conjugate beam is a collimated bundle at the field
//!   angle, laid out on the pupil's image plane. That convention is what makes
//!   the off-axis numbers come out, and it is `AimingMode::Paraxial` here. It
//!   is not the only defensible one — aiming at the *real* stop instead gives a
//!   smaller spot (0.015890 / 0.039731 mm at the same fields) because it
//!   samples the pupil aberration away — so the mode is named in the test that
//!   pins the numbers.

mod common;

use taffeta_core::material::MaterialLibrary;
use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::analysis::{PupilPattern, SpotDiagram};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::{Field, Pupil};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::presets;
use taffeta_materials::dispersion::SellmeierN;
use taffeta_seq::system::{ResolvedSystem, SequentialSystem};

/// The tutorial's final prescription, `(radius_mm, thickness_mm, glass)`; the
/// last thickness is the distance to the image plane.
const TUTORIAL: [(f64, f64, &str); 6] = [
    (19.2459, 4.0, "sk16"),
    (-991.597, 2.48561, ""),
    (-35.6705, 4.0, "f2"),
    (23.7161, 1.0, ""),
    (995.722, 4.0, "sk16"),
    (-22.5734, 39.0944, ""),
];

/// The image distance of the tutorial's final design, in mm.
const TUTORIAL_IMAGE_MM: f64 = 39.0944;

/// The primary wavelength of the tutorial, in nm (0.5876 µm).
const TUTORIAL_PRIMARY_NM: f64 = 587.6;

/// The row of the aperture stop: Optiland's surface 4.
const STOP: usize = 3;

/// The published on-axis RMS spot radii, `(wavelength_nm, rms_mm)`.
const PUBLISHED_ON_AXIS: [(f64, f64); 3] =
    [(486.1, 0.03072), (TUTORIAL_PRIMARY_NM, 0.03120), (656.3, 0.03341)];

/// The published RMS spot radii of the 0.7 and 1.0 relative fields at the
/// primary wavelength: `(field_deg, rms_mm)`.
const PUBLISHED_OFF_AXIS: [(f64, f64); 2] = [(14.0, 0.02225), (20.0, 0.04768)];

/// The tutorial's prescription, with the stop's clear semi-diameter set by
/// `stop_semi_diameter_mm` and every other row's left to `solve_glass`
/// (`true` marks them solved, `false` leaves them unbounded, which is what
/// Optiland's model amounts to).
fn tutorial(
    catalogue: &MaterialLibrary,
    stop_semi_diameter_mm: Option<f64>,
    solve_glass: bool,
) -> SequentialSystem {
    let mut builder = SystemBuilder::new();
    for (index, (radius, thickness, glass)) in TUTORIAL.into_iter().enumerate() {
        let mut row = Row::new(radius, thickness);
        if !glass.is_empty() {
            row = row.glass(glass);
        }
        if index != STOP {
            row = row.solve_semi_diameter();
        }
        builder = builder.row(row);
    }
    let system = builder
        .with_stop(STOP)
        .build(catalogue)
        .expect("the tutorial's prescription builds");
    let mut system = system
        .with_image_plane(TUTORIAL_IMAGE_MM, Some(40.0))
        .expect("the image plane is added");
    if let Some(semi_diameter_mm) = stop_semi_diameter_mm {
        system.surfaces[STOP].surface.aperture =
            Some(taffeta_core::Aperture::circular(semi_diameter_mm));
    }
    if !solve_glass {
        for surface in &mut system.surfaces {
            surface.surface.aperture = None;
        }
    }
    system
}

/// The stop's clear semi-diameter that puts an entrance pupil of `epd_mm` on the
/// design, and the pupil magnification it was derived from.
///
/// The magnification does not depend on the stop's size, so a 1 mm stop measures
/// it and the design's stop follows.
fn stop_semi_diameter_for_epd(
    catalogue: &MaterialLibrary,
    epd_mm: f64,
    wavelength_nm: f64,
) -> (f64, f64) {
    let probe = tutorial(catalogue, Some(1.0), true);
    let resolved = probe.resolve().expect("the probe resolves");
    let magnification = ParaxialSystem::new(&resolved, wavelength_nm)
        .expect("the paraxial model builds")
        .entrance_pupil()
        .expect("a 1 mm stop defines a pupil")
        .semi_diameter_mm;
    (epd_mm / 2.0 / magnification, magnification)
}

/// The RMS spot radius about the chief ray, with the tutorial's 10 mm entrance
/// pupil and 6-ring hexapolar sampling.
fn rms_about_chief(resolved: &ResolvedSystem, field: Field, wavelength_nm: f64) -> (f64, usize, usize) {
    let launcher = Launcher::new(resolved, wavelength_nm)
        .expect("the launcher builds")
        .with_pupil_radius(5.0);
    let spot = SpotDiagram::compute_with(&launcher, field, PupilPattern::hexapolar(6))
        .expect("the spot diagram computes");
    let used = spot.used();
    let chief = spot.chief.unwrap_or_default();
    let rms = (spot
        .points
        .iter()
        .filter_map(|p| p.point)
        .map(|p| (p.x - chief.x).powi(2) + (p.y - chief.y).powi(2))
        .sum::<f64>()
        / used as f64)
        .sqrt();
    (rms, used, spot.points.len())
}

#[test]
fn the_tutorial_rms_spot_table_is_reproduced_on_axis() {
    let catalogue = common::dispersive_catalogue();
    let resolved = tutorial(&catalogue, None, false)
        .resolve()
        .expect("the tutorial's prescription resolves");

    let (rms, used, total) = rms_about_chief(&resolved, Field::on_axis(), TUTORIAL_PRIMARY_NM);
    println!(
        "tutorial Cooke triplet, EPD 10 mm, on axis at 587.6 nm: rms {rms:.12} mm, {used}/{total} rays"
    );
    assert_eq!(used, total, "Optiland clips nothing, so nothing may be lost");
    assert_eq!(total, 127, "num_rings = 6 is 1 + 3·6·7 rays");
    // The gate: the published 0.03120 mm at the primary wavelength.
    common::assert_close(rms, 0.03120, 0.01 * 0.03120, "the published on-axis RMS at 587.6 nm");

    // On axis every published wavelength lands inside 1% of its table entry.
    for (wavelength_nm, published) in PUBLISHED_ON_AXIS {
        let (rms, _, _) = rms_about_chief(&resolved, Field::on_axis(), wavelength_nm);
        println!("  on axis at {wavelength_nm} nm: {rms:.12} mm (published {published})");
        common::assert_close(rms, published, 0.01 * published, "a published on-axis RMS");
    }

    // The transcribed prescription of `presets::cooke_triplet_50mm` is a
    // different trace of the design, and its spot is three times smaller: the
    // tutorial's number is not that prescription's number.
    let preset = presets::cooke_triplet_50mm(&catalogue)
        .expect("the preset builds")
        .with_image_plane(43.5928, Some(20.0))
        .expect("the image plane is added")
        .resolve()
        .expect("the preset resolves");
    let (preset_rms, _, _) = rms_about_chief(&preset, Field::on_axis(), TUTORIAL_PRIMARY_NM);
    println!("transcribed prescription at the same EPD: rms {preset_rms:.12} mm");
    assert!(
        (preset_rms - 0.03120).abs() > 0.01 * 0.03120,
        "the two prescriptions must not agree, or the comparison is vacuous"
    );

    // The 0.7 and 1.0 fields have a test of their own,
    // `the_tutorial_off_axis_spots_are_reproduced`, because they are what the
    // launcher's pupil plane got wrong.
}

/// Optiland's own chief-ray heights, global `y` in mm, on the seven traced
/// planes (the six lens surfaces and the image plane) at 0.5876 µm, for the 0.7
/// and 1.0 relative fields: `(field_deg, [y_mm; 7])`.
///
/// Taken from Optiland 0.6.3 with the tutorial's prescription rebuilt from its
/// own `Triplet` class, `Hy` 0.7 and 1.0, `Px = Py = 0`, and read off each
/// surface after the trace. They are the surface-by-surface evidence for the
/// pupil plane: the 20° chief ray meets the stop 0.062 mm off its centre, which
/// only happens if the launch puts the pupil where Optiland puts it.
const OPTILAND_CHIEF_Y_MM: [(f64, [f64; 7]); 2] = [
    (
        14.0,
        [
            -2.359_544_099,
            -1.587_466_776,
            -0.752_048_612,
            0.018_321_541,
            0.340_086_602,
            1.104_257_525,
            12.303_694_857,
        ],
    ),
    (
        20.0,
        [
            -3.387_929_656,
            -2.313_517_815,
            -1.054_312_336,
            0.062_233_753,
            0.546_352_658,
            1.645_267_691,
            18.159_798_614,
        ],
    ),
];

#[test]
fn the_tutorial_off_axis_spots_are_reproduced() {
    // Optiland's model has no clear aperture anywhere, so this is its beam: a
    // 10 mm entrance pupil and nothing else clipping. The stop still declares
    // *where* the pupil is, which is all the launch needs — the clear
    // semi-diameter that `ParaxialSystem::entrance_pupil()` also wants is
    // exactly what this model does not have.
    let catalogue = common::dispersive_catalogue();
    let resolved = tutorial(&catalogue, None, false)
        .resolve()
        .expect("the tutorial's prescription resolves");

    let launcher = Launcher::new(&resolved, TUTORIAL_PRIMARY_NM)
        .expect("the launcher builds")
        .with_pupil_radius(5.0);
    println!("aiming mode {:?}", launcher.mode());
    assert_eq!(
        launcher.mode(),
        AimingMode::Paraxial,
        "Optiland fills the paraxial entrance pupil, so the sampled pupil is that one"
    );
    assert!(
        launcher.entrance_pupil().is_none(),
        "the stop carries no clear aperture, so its paraxial image has no size"
    );
    assert!(
        launcher.pupil_position_mm().filter(|d| *d < 0.0).is_some(),
        "but the stop still fixes where the pupil is, 9.61 mm inside the first vertex: {:?}",
        launcher.pupil_position_mm()
    );

    // The two published off-axis entries, at the primary wavelength.
    for (field_deg, published) in PUBLISHED_OFF_AXIS {
        let (rms, used, total) =
            rms_about_chief(&resolved, Field::angle_y(field_deg), TUTORIAL_PRIMARY_NM);
        println!(
            "  field {field_deg}° at 587.6 nm: rms {rms:.9} mm (published {published}), {used}/{total} rays"
        );
        assert_eq!(used, total, "Optiland clips nothing, so nothing may be lost");
        assert_eq!(total, 127, "num_rings = 6 is 1 + 3·6·7 rays");
        // 1% is the tolerance the on-axis entries of the same table use. The
        // published values carry four decimals (2e-5 mm) and the two codes
        // agree to the fifth (7e-6 mm at 14°), which is what two hexapolar
        // samplers with different ring phases and two glass fits with their own
        // last digits owe each other. The gap this gate exists to catch was a
        // factor 2.8-3.4, so it is a gate and not a shrug.
        common::assert_close(rms, published, 0.01 * published, "a published off-axis RMS");
    }

    // ... and the chief ray, surface by surface, against Optiland's own trace.
    for (field_deg, expected) in OPTILAND_CHIEF_Y_MM {
        let result = launcher
            .trace(Field::angle_y(field_deg), Pupil::on_axis())
            .expect("the chief ray traces");
        assert!(result.blocked.is_none(), "the chief ray must reach the image");
        for (index, expected_y) in expected.iter().enumerate() {
            let actual = result.record(index).expect("every surface is recorded").point.y;
            println!("  field {field_deg}°, surface {index}: y {actual:.9} mm (Optiland {expected_y:.9})");
            // 1e-3 mm is 5% of the smallest of the seven heights (0.018 mm)
            // and 0.006% of the largest (18 mm). The two codes agree to within
            // 7e-6 mm everywhere, so this is slack for the printed digits, not
            // for a different bundle.
            common::assert_close(actual, *expected_y, 1e-3, "an Optiland chief-ray height");
        }
    }

    // The regression in one line: the launch may not depend on whether the stop
    // carries a clear aperture. Before the fix these two systems differed by
    // 3.5 mm of lateral beam shift at 20°, which is the whole "unexplained"
    // off-axis disagreement.
    let (stop_semi, _) = stop_semi_diameter_for_epd(&catalogue, 10.0, TUTORIAL_PRIMARY_NM);
    let with_aperture = tutorial(&catalogue, Some(1.05 * stop_semi), true)
        .resolve()
        .expect("the bounded prescription resolves");
    let bounded = Launcher::new(&with_aperture, TUTORIAL_PRIMARY_NM)
        .expect("the launcher builds")
        .with_pupil_radius(5.0);
    assert!(bounded.entrance_pupil().is_some(), "this stop does have a clear aperture");
    let open_chief = launcher
        .launch(Field::angle_y(20.0), Pupil::on_axis())
        .expect("the open chief ray launches");
    let bounded_chief = bounded
        .launch(Field::angle_y(20.0), Pupil::on_axis())
        .expect("the bounded chief ray launches");
    common::assert_close(
        open_chief.origin.y,
        bounded_chief.origin.y,
        1e-12,
        "the launch height of the 20° chief ray",
    );
    for (field_deg, published) in PUBLISHED_OFF_AXIS {
        let (open_rms, _, _) =
            rms_about_chief(&resolved, Field::angle_y(field_deg), TUTORIAL_PRIMARY_NM);
        let (bounded_rms, used, total) = rms_about_chief(
            &with_aperture,
            Field::angle_y(field_deg),
            TUTORIAL_PRIMARY_NM,
        );
        assert_eq!(used, total, "the 1.05× stop must not vignette either");
        println!(
            "  field {field_deg}°: rms {open_rms:.12} mm with a bare stop, {bounded_rms:.12} mm with the stop's aperture"
        );
        common::assert_close(
            open_rms,
            bounded_rms,
            1e-12 * published,
            "the same spot with and without the stop's clear aperture",
        );
    }
}

#[test]
fn the_footprint_solve_keeps_the_tutorial_bundle_open() {
    let catalogue = common::dispersive_catalogue();
    let (stop_semi, magnification) =
        stop_semi_diameter_for_epd(&catalogue, 10.0, TUTORIAL_PRIMARY_NM);
    println!(
        "stop semi-diameter for a 10 mm entrance pupil: {stop_semi:.9} mm (magnification {magnification:.9})"
    );

    // The stop defines the pupil for the solve but is not an aperture on the
    // beam: it is opened beyond the EPD so that the paraxial aimer's pupil
    // aberration (about 5% on a triplet) cannot vignette the real marginal ray,
    // which matters because Optiland's model has no clear-aperture clipping at
    // all.
    let mut system = tutorial(&catalogue, Some(1.2 * stop_semi), true);
    let report = system
        .solve_semi_diameters(
            &[Field::on_axis(), Field::angle_y(14.0), Field::angle_y(20.0)],
            &[TUTORIAL_PRIMARY_NM],
            1.05,
        )
        .expect("the solve runs");
    println!("solved clear semi-diameters: {:?}", report.semi_diameters_mm);
    assert_eq!(report.blocked, 0, "the solved rows may not clip the bundle");
    assert_eq!(report.semi_diameter_mm(STOP), None, "the stop keeps its own size");
    for index in [0, 1, 2, 4, 5] {
        assert!(
            report.semi_diameter_mm(index).unwrap_or(0.0) > stop_semi,
            "surface {index} must be a real lens edge, wider than the stop"
        );
    }

    // With those clear apertures the tutorial's own number still comes out and
    // every sampled ray still reaches the image plane.
    let resolved = system.resolve().expect("the solved prescription resolves");
    let (rms, used, total) = rms_about_chief(&resolved, Field::on_axis(), TUTORIAL_PRIMARY_NM);
    println!("with solved clear apertures: rms {rms:.12} mm, {used}/{total} rays");
    assert_eq!(used, total, "solved clear apertures must not vignette the pupil");
    common::assert_close(
        rms,
        0.03120,
        0.01 * 0.03120,
        "the published RMS with solved apertures",
    );
}

#[test]
fn the_tutorial_glasses_are_the_dispersive_presets() {
    // The tutorial names "SK16" for the crown and ("F2", "schott") for the
    // flint; `presets()` resolves SK16 to the Schott N-SK16 fit and F2 to
    // Schott's, so the table's chromatic spread (0.03072 … 0.03341 on axis) is a
    // property of the glass model and not of a constant index.
    let catalogue = common::dispersive_catalogue();
    let n_d = common::index_of(&catalogue, "SK16", 587.5618);
    let n_f = common::index_of(&catalogue, "SK16", 486.1327);
    let n_c = common::index_of(&catalogue, "SK16", 656.2725);
    let abbe = (n_d - 1.0) / (n_f - n_c);
    println!("SK16 from the presets: n_d {n_d:.6}, V_d {abbe:.3}");
    common::assert_close(n_d, 1.620_41, 2e-5, "N-SK16 n_d");
    common::assert_close(abbe, 60.32, 0.5, "N-SK16 V_d");

    // Optiland ships Schott's N-SK16 as refractiveindex.info `formula 2` with
    // exactly the coefficients `SellmeierN::n_sk16` carries.
    let shipped = SellmeierN::from_pairs([
        (1.343_177_74, 0.007_046_873_39),
        (0.241_144_399, 0.022_900_5),
        (0.994_317_969, 92.750_852_6),
    ]);
    assert_eq!(SellmeierN::n_sk16(), shipped);
}
