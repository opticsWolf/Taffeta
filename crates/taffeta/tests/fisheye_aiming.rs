// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! In a fisheye two rays can cross the centre of the stop, one of them outside the
//! rim of the front element. The chief ray must be the one that passes.

use std::path::Path;

use taffeta::document::assembly_system;
use taffeta_core::material::lines;
use taffeta_io::document::AssemblyDocument;
use taffeta_materials::{load_glass_dir, optical_material_library};
use taffeta_seq::aiming::{AimPath, AimingMode, Launcher};
use taffeta_seq::analysis::{PupilPattern, Wavefront};
use taffeta_seq::field::{Field, Pupil};
use taffeta_seq::system::ResolvedSystem;
use taffeta_seq::trace::{BlockReason, trace};

fn fisheye() -> ResolvedSystem {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let mut materials = optical_material_library();
    let glass = load_glass_dir(&root.join("crates/taffeta-materials/data/glass")).expect("glass");
    materials.extend(glass.library);
    let file = root.join("data/lenses/camera/us7554753-ex1-73725338.json");
    let document: AssemblyDocument =
        serde_json::from_str(&std::fs::read_to_string(file).expect("reads")).expect("parses");
    let import = assembly_system(&document, &|_| None, &materials).expect("imports");
    import.system.resolve().expect("resolves")
}

#[test]
fn the_chief_ray_of_a_fisheye_is_the_one_that_passes() {
    let system = fisheye();
    let launcher = Launcher::new(&system, lines::D)
        .expect("launcher")
        .with_mode(AimingMode::RealIterative);
    let field = Field::angle_y(60.0);

    // The first solve alone finds the other ray, outside the front rim.
    let first = launcher
        .clone()
        .with_multi_start(false)
        .aim(field, Pupil::on_axis())
        .expect("aims");
    assert!(first.converged);
    let blocked = trace(&system, &first.ray).expect("traces").blocked;
    assert_eq!(blocked, Some(BlockReason::Aperture { surface: 0 }));

    let chief = launcher.aim(field, Pupil::on_axis()).expect("aims");
    assert!(
        chief.converged && matches!(chief.path, AimPath::MultiStart { .. }),
        "{chief:?}"
    );
    assert_eq!(trace(&system, &chief.ray).expect("traces").blocked, None);

    let wavefront = Wavefront::compute_with(&launcher, field, PupilPattern::hexapolar(4)).expect("wavefront");
    assert!(wavefront.used() > 0);
}

/// The chief ray moves steadily with the field, so it never changes to the other ray.
#[test]
fn the_chief_ray_of_a_fisheye_moves_steadily() {
    let system = fisheye();
    let launcher = Launcher::new(&system, lines::D)
        .expect("launcher")
        .with_mode(AimingMode::RealIterative);
    let mut previous: Option<f64> = None;
    for step in 0..=60 {
        let field = Field::angle_y(f64::from(step));
        let chief = launcher.aim(field, Pupil::on_axis()).expect("aims");
        assert_eq!(
            trace(&system, &chief.ray).expect("traces").blocked,
            None,
            "{step} degrees"
        );
        let y = chief.ray.origin.y;
        if let Some(previous) = previous {
            assert!((y - previous).abs() < 1.0, "{step} degrees: {previous} to {y}");
        }
        previous = Some(y);
    }
}
