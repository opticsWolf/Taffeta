// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Optiland's "Tutorial 3d" Cooke triplet, checked against the numbers the
//! tutorial publishes.
//!
//! The tutorial's last cell prints RMS spot radii: 0.03072 / 0.03120 / 0.03341 mm
//! on axis at 0.486 / 0.588 / 0.656 µm, and 0.02225 / 0.04768 mm at its 0.7 and
//! 1.0 relative fields at 0.588 µm. Reproducing the primary wavelength's
//! 0.03120 mm is the gate here, and the assumption set that does it is written
//! down in `MILESTONE.md` §2.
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
//!   carries a `semi_diameter` in that model — so nothing vignettes the beam.

mod common;

use taffeta_core::material::MaterialLibrary;
use taffeta_seq::aiming::Launcher;
use taffeta_seq::analysis::{PupilPattern, SpotDiagram};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::Field;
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

    // The 0.7 and 1.0 fields do not reproduce: the published 0.02225 / 0.04768 mm
    // are two to three times smaller than the same trace gives, at every
    // wavelength and on both sides of the field. Recorded, not asserted; see
    // `MILESTONE.md` §2 for the numbers and for what they do and do not imply.
    for (field_deg, published) in PUBLISHED_OFF_AXIS {
        let (rms, used, total) =
            rms_about_chief(&resolved, Field::angle_y(field_deg), TUTORIAL_PRIMARY_NM);
        println!(
            "  field {field_deg}° at 587.6 nm: rms {rms:.9} mm (published {published}), {used}/{total} rays"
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
