// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The design generators: every kind returns designs that meet what was asked for.
//!
//! The blur limits are well above what the generators reach today, so a better search or a new
//! catalogue lens does not break them, but a broken trace does.
//!
//! Most of them search the whole catalogue and run in optimised builds only:
//! `cargo test --release -p taffeta --test generators`.

use std::path::Path;
use std::sync::OnceLock;

use taffeta::document::assembly_system;
use taffeta::generators::{
    AnamorphicSpec, CameraSpec, Design, DesignLibrary, EndoscopeKind, EndoscopeSpec, Eyepiece, EyepieceSpec, Format,
    ObjectiveKind, ObjectiveSpec, PREFERRED_MAKERS, PatentAge, Patents, Probe, ProjectionSpec, Purpose, RelaySpec,
    TelescopeKind, TelescopeSpec, ZoomSpec, anamorphic_lenses, camera_lenses, endoscope, evaluate, eyepieces,
    objectives, projection_lenses, relays, scale_assembly, telescope, zoom_lenses,
};

/// The catalogues of this checkout, read once for all tests.
fn library() -> &'static DesignLibrary {
    static LIBRARY: OnceLock<DesignLibrary> = OnceLock::new();
    LIBRARY.get_or_init(|| {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        DesignLibrary::open(
            &root.join("data/lenses"),
            &root.join("crates/taffeta-materials/data/glass"),
        )
        .expect("the catalogues load")
    })
}

fn assert_near(value: f64, target: f64, fraction: f64, what: &str) {
    assert!(
        (value / target - 1.0).abs() <= fraction,
        "{what} is {value}, wanted {target} to {} %",
        100.0 * fraction
    );
}

/// Focal length, f-number and blur of a design.
fn assert_meets(design: &Design, focal_mm: f64, f_number: f64, most_blur_mm: f64) {
    let name = &design.name;
    assert_near(design.efl_mm, focal_mm, 0.02, &format!("focal length of {name}"));
    assert_near(design.f_number, f_number, 0.02, &format!("f-number of {name}"));
    assert_blur(design, most_blur_mm);
}

/// The numbers printed on a camera lens: the real ones are up to 5 % larger.
fn assert_marked(design: &Design, focal_mm: f64, f_number: f64) {
    for (value, marked) in [(design.efl_mm, focal_mm), (design.f_number, f_number)] {
        assert!(
            (0.98 * marked..=1.06 * marked).contains(&value),
            "{} has {value} for a marked {marked}",
            design.name
        );
    }
}

fn assert_blur(design: &Design, most_mm: f64) {
    let blur = design.performance.mean_spot_mm();
    assert!(
        blur > 0.0 && blur < most_mm,
        "blur of {} is {blur} mm, limit {most_mm} mm",
        design.name
    );
}

fn camera(focal_length_mm: f64, f_number: f64, purpose: Purpose) -> CameraSpec {
    CameraSpec {
        focal_length_mm,
        f_number,
        format: Format::FullFrame,
        purpose,
        patents: Patents::Expired,
    }
}

#[test]
fn scaling_a_lens_scales_its_focal_length_and_blur() {
    const FACTOR: f64 = 2.5;
    let entry = library()
        .lenses
        .entries()
        .iter()
        .find(|entry| entry.file == "eyepiece/us4747675-ex2-077f509d.json")
        .expect("the eyepiece is in the catalogue");
    let measure = |factor: f64| {
        let document = scale_assembly(&entry.document, factor).expect("the lens scales");
        let system = assembly_system(&document, &|_| None, &library().materials)
            .expect("the lens builds")
            .system;
        Design::measure("scaled", &system, &Probe::visible(10.0)).expect("the lens traces")
    };
    let (one, scaled) = (measure(1.0), measure(FACTOR));
    assert_near(scaled.efl_mm, FACTOR * one.efl_mm, 1e-9, "focal length");
    assert_near(scaled.f_number, one.f_number, 1e-9, "f-number");
    assert_near(
        scaled.performance.mean_spot_mm(),
        FACTOR * one.performance.mean_spot_mm(),
        1e-4,
        "blur",
    );
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimisation: use --release")]
fn objectives_meet_focal_length_f_number_and_blur() {
    for (kind, focal, f_number, blur) in [
        (ObjectiveKind::CementedAchromat, 100.0, 5.0, 0.004),
        (ObjectiveKind::CementedApochromat, 300.0, 8.0, 0.005),
    ] {
        let found = objectives(library(), &ObjectiveSpec::new(focal, f_number, kind)).expect("glasses fit");
        assert!(!found.is_empty());
        for design in &found {
            assert_near(design.efl_mm, focal, 1e-6, "solved focal length");
            assert_meets(design, focal, f_number, blur);
        }
    }
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimisation: use --release")]
fn calculated_objectives_use_the_preferred_makers() {
    let found = objectives(
        library(),
        &ObjectiveSpec::new(100.0, 5.0, ObjectiveKind::CementedAchromat),
    )
    .expect("glasses fit");
    for design in &found {
        let (_, glasses) = design.name.split_once(", ").expect("the name lists the glasses");
        for glass in glasses.split(" + ") {
            assert!(
                PREFERRED_MAKERS.iter().any(|maker| glass.starts_with(maker)),
                "{glass} in {}",
                design.name
            );
        }
    }
}

#[test]
fn mirror_telescopes_are_sharp_and_bright_to_the_edge() {
    // The meniscus of the Maksutov is as wide as the beam on the axis, so its edge is darker.
    for (kind, f_number, light, blur) in [
        (TelescopeKind::Newtonian, 5.0, 0.9, 0.012),
        (TelescopeKind::Cassegrain, 10.0, 0.95, 0.008),
        (TelescopeKind::RitcheyChretien, 10.0, 0.95, 0.006),
        (TelescopeKind::SchmidtCassegrain, 10.0, 0.95, 0.025),
        (TelescopeKind::MaksutovCassegrain, 10.0, 0.6, 0.012),
    ] {
        let made = telescope(library(), &TelescopeSpec::new(kind, 200.0, f_number)).expect("the telescope solves");
        let design = &made.objectives[0];
        assert_near(design.efl_mm, 200.0 * f_number, 1e-6, &design.name);
        assert_meets(design, 200.0 * f_number, f_number, blur);
        let transmitted = design.performance.transmitted();
        assert!(transmitted >= light, "{} passes {transmitted}", design.name);
    }
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimisation: use --release")]
fn a_relay_is_sharp() {
    let found = relays(
        library(),
        &RelaySpec {
            length_mm: 60.0,
            diameter_mm: 5.0,
            image_radius_mm: 1.5,
            f_number: 6.0,
            // One maker keeps the search short.
            vendors: vec!["SCHOTT".to_string()],
            count: 1,
        },
    )
    .expect("the relay solves");
    assert_blur(&found[0].design, 0.008);
    assert!(found[0].design.performance.transmitted() > 0.8);
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimisation: use --release")]
fn a_camera_lens_meets_its_limits_and_lists_new_glasses() {
    let found = camera_lenses(library(), &camera(35.0, 2.8, Purpose::Reflex)).expect("the search runs");
    assert!(!found.designs.is_empty(), "{:?}", found.nearest);
    let mut replaced = 0;
    for design in &found.designs {
        assert_marked(design, 35.0, 2.8);
        assert_blur(design, 0.03);
        assert!(design.rear_space_mm() >= 38.0, "no room for the mirror");
        assert!(design.performance.distortion_percent() <= 5.0);
        // Every exchange in the notes is in the lens file too.
        let document = design.document(&library().materials).expect("the lens exports");
        let document = serde_json::to_string(&document).expect("the lens serialises");
        for note in &design.notes {
            let Some(list) = note.strip_prefix("glasses replaced: ") else {
                continue;
            };
            for exchange in list.split(", ") {
                let (_, new) = exchange.split_once(" → ").expect("old and new glass");
                let (_, name) = new.split_once(' ').expect("maker and name");
                assert!(document.contains(&format!("\"{name}\"")), "{new} is not in the file");
                replaced += 1;
            }
        }
    }
    assert!(replaced > 0, "no glass was replaced");
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimisation: use --release")]
fn recent_patents_stay_out_unless_allowed() {
    let spec = camera(300.0, 4.0, Purpose::Telephoto);
    let old = camera_lenses(library(), &spec).expect("the search runs");
    let age = |design: &Design| design.origin.as_ref().expect("a scaled lens").patent_age;
    assert!(!old.designs.is_empty());
    assert!(old.designs.iter().all(|design| age(design) != PatentAge::Recent));
    assert!(old.rejected["patent may still be in force"] > 0);

    let mut wanted = spec.requirements();
    wanted.patents = Patents::Any;
    let all = taffeta::generators::select(library(), &wanted).expect("the search runs");
    assert!(!all.rejected.contains_key("patent may still be in force"));
    for design in all.designs.iter().filter(|design| age(design) == PatentAge::Recent) {
        assert!(design.notes.iter().any(|note| note.starts_with("patent may still")));
    }
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimisation: use --release")]
fn modern_designs_come_from_modern_patents() {
    let spec = CameraSpec {
        patents: Patents::Modern,
        ..camera(35.0, 2.0, Purpose::Mirrorless)
    };
    let found = camera_lenses(library(), &spec).expect("the search runs");
    assert!(!found.designs.is_empty(), "{:?}", found.nearest);
    assert!(found.rejected["no patent from 2002 or later"] > 0);
    let entries = library().lenses.entries();
    let ages: Vec<PatentAge> = found
        .designs
        .iter()
        .map(|design| {
            assert_marked(design, 35.0, 2.0);
            assert_blur(design, 0.03);
            let file = &design.origin.as_ref().expect("a scaled lens").file;
            let entry = entries.iter().find(|entry| entry.file == *file);
            entry.expect("a catalogue lens").design_age()
        })
        .collect();
    assert!(ages.iter().all(|age| *age >= PatentAge::Early2000s));
    // The newest come first.
    assert!(ages.windows(2).all(|pair| pair[0] >= pair[1]), "{ages:?}");
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimisation: use --release")]
fn a_modern_professional_zoom_is_found_by_its_marking() {
    let spec = ZoomSpec {
        short_mm: 24.0,
        f_numbers: [2.8, 2.8],
        patents: Patents::Modern,
        // The exchange of glasses has its own test.
        preferred_glasses: false,
        ..zoom()
    };
    let found = zoom_lenses(library(), &spec).expect("the search runs");
    for position in &found.designs.first().expect("a zoom").positions {
        assert_blur(position, 0.04);
    }
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimisation: use --release")]
fn a_lens_without_printed_diameters_gets_them() {
    let mut spec = EyepieceSpec::new(21.0, 15.0, 4.0);
    spec.patents = Patents::Modern;
    let found = eyepieces(library(), &spec).expect("the search runs");
    // These patents print no diameters.
    let bare = |eyepiece: &&Eyepiece| {
        let origin = eyepiece.design.origin.as_ref().expect("a scaled lens");
        origin.patents.iter().any(|patent| patent.number == "US9042025")
    };
    let eyepiece = found.iter().find(bare).expect("a modern eyepiece");
    // The first lens has to pass the light to the edge of the field, seen from the eye.
    let needed = 2.0 * eyepiece.eye_relief_mm * 15.0_f64.to_radians().tan();
    assert!(eyepiece.design.diameter_mm > needed, "{}", eyepiece.design.diameter_mm);
}

#[test]
fn a_cover_glass_is_no_lens() {
    let mut entries = library().lenses.entries().iter();
    let entry = entries
        .find(|entry| entry.name.contains("Nikkor Z 35mm f/1.8"))
        .expect("the lens");
    let built = assembly_system(&entry.document, &|_| None, &library().materials).expect("the lens builds");
    let design = Design::measure(
        &entry.name,
        &built.system,
        &Probe::new(vec![taffeta_seq::Field::on_axis()]),
    )
    .expect("traces");
    assert!(design.back_focus_mm() < 2.0, "{}", design.back_focus_mm());
    assert!(design.rear_space_mm() > 10.0, "{}", design.rear_space_mm());
}

#[test]
fn an_impossible_request_finds_nothing_and_says_why() {
    let found = camera_lenses(library(), &camera(50.0, 0.3, Purpose::General)).expect("the search runs");
    assert!(found.designs.is_empty());
    assert!(found.nearest.is_some());
    assert!(found.rejected["too slow"] > 0);

    let mut spec = zoom();
    spec.long_mm = 5000.0;
    let found = zoom_lenses(library(), &spec).expect("the search runs");
    assert!(found.designs.is_empty());
    assert!(found.rejected["zoom range too small"] > 0);
}

fn zoom() -> ZoomSpec {
    ZoomSpec {
        short_mm: 28.0,
        long_mm: 70.0,
        f_numbers: [4.0, 4.0],
        format: Format::FullFrame,
        patents: Patents::Any,
        max_length_mm: None,
        preferred_glasses: true,
        count: 1,
    }
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimisation: use --release")]
fn a_zoom_covers_its_range() {
    let found = zoom_lenses(library(), &zoom()).expect("the search runs");
    let positions = &found.designs.first().expect("a zoom").positions;
    // 5 % for the marking, and a little for the exchange of glasses.
    assert!(positions.len() >= 2);
    assert!((0.98 * 28.0..=1.055 * 28.0).contains(&positions[0].efl_mm));
    assert!(positions.last().expect("a long end").efl_mm >= 0.945 * 70.0);
    for position in positions {
        assert!((0.98 * 4.0..=1.06 * 4.0).contains(&position.f_number));
        assert_blur(position, 0.02);
    }
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimisation: use --release")]
fn an_eyepiece_has_its_focal_length_and_eye_relief() {
    let mut spec = EyepieceSpec::new(20.0, 25.0, 3.0);
    spec.min_eye_relief_mm = Some(10.0);
    let found = eyepieces(library(), &spec).expect("the search runs");
    let best = found.first().expect("an eyepiece");
    assert_meets(&best.design, 20.0, 20.0 / 3.0, 0.03);
    assert!(best.eye_relief_mm >= 10.0);
    assert!(best.blur_arcmin() < 5.0);
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimisation: use --release")]
fn a_rigid_endoscope_is_complete() {
    let made = endoscope(
        library(),
        &EndoscopeSpec {
            half_field_deg: 35.0,
            f_number: 6.0,
            diameter_mm: 5.0,
            kind: EndoscopeKind::Rigid {
                working_length_mm: 300.0,
                ocular_half_field_deg: None,
            },
            patents: Patents::Expired,
            vendors: vec!["SCHOTT".to_string()],
            count: 1,
        },
    )
    .expect("the endoscope solves");
    let tip = made.objectives.designs.first().expect("an objective");
    assert!(tip.performance.chief_angle_deg() <= 6.0, "the tip is not telecentric");
    assert!(tip.diameter_mm <= 5.0);
    assert_eq!(made.relay_count % 2, 1, "the image ends upside down");
    let train = made.train.expect("objective and relays together");
    assert!(train.length_mm >= 300.0);
    assert_blur(&train, 0.04);
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimisation: use --release")]
fn a_chip_endoscope_takes_a_modern_objective_and_states_its_dates() {
    let made = endoscope(
        library(),
        &EndoscopeSpec {
            half_field_deg: 40.0,
            f_number: 5.0,
            diameter_mm: 3.0,
            kind: EndoscopeKind::ChipOnTip { image_radius_mm: 0.5 },
            patents: Patents::Modern,
            vendors: Vec::new(),
            count: 2,
        },
    )
    .expect("the search runs");
    let tip = made.objectives.designs.first().expect("an objective");
    // The image is as large as the chip, with the height in proportion to the angle.
    assert_meets(tip, 0.5 / 40.0_f64.to_radians(), 5.0, 0.003);
    let origin = tip.origin.as_ref().expect("a scaled lens");
    assert!(origin.file.starts_with("endoscope/"), "{}", origin.file);
    let patent = &origin.patents[0];
    let filed = patent.filed.as_ref().expect("a filing date");
    let meta = tip.document(&library().materials).expect("it can be written").meta;
    let dates = &meta.expect("the file says where the lens is from")["patent_dates"];
    assert_eq!(dates[&patent.number]["filed"], filed.as_str());
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimisation: use --release")]
fn a_projection_lens_meets_its_limits() {
    let spec = ProjectionSpec {
        panel: Format::Size {
            width_mm: 14.0,
            height_mm: 8.0,
        },
        throw_ratio: 1.5,
        screen_width_mm: 2000.0,
        f_number: 2.4,
        shift: 0.5,
        prism_mm: 0.0,
        max_chief_angle_deg: None,
        patents: Patents::Expired,
        count: 1,
    };
    let wanted = spec.requirements().expect("a sensible lens");
    let found = projection_lenses(library(), &spec).expect("the search runs");
    let best = found.designs.first().expect("a projection lens");
    assert_meets(best, wanted.focal_length_mm, 2.4, 0.015);
    assert!(best.performance.distortion_percent() <= 2.0);
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimisation: use --release")]
fn anamorphic_lenses_come_in_both_kinds() {
    let made = anamorphic_lenses(
        library(),
        &AnamorphicSpec {
            focal_length_mm: 50.0,
            squeeze: 1.33,
            f_number: 2.8,
            format: Format::Super35,
            patents: Patents::Any,
            count: 1,
        },
    )
    .expect("the search runs");
    for design in [
        made.integrated.first().expect("a scaled anamorphic lens"),
        made.attached.first().expect("a cylinder attachment"),
    ] {
        assert_meets(design, 50.0, 2.8, 0.04);
        // The picture is squeezed: the same angle gives a smaller height across than up.
        let performance = evaluate(
            &design.system,
            &Probe::new(vec![
                taffeta_seq::Field::on_axis(),
                taffeta_seq::Field::angle(5.0, 0.0),
                taffeta_seq::Field::angle(0.0, 5.0),
            ]),
        )
        .expect("the lens traces");
        let (across, up) = (
            performance.fields[1].image_mm[0].abs(),
            performance.fields[2].image_mm[1].abs(),
        );
        assert_near(up / across, 1.33, 0.05, "squeeze");
    }
}
