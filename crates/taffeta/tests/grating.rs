// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The imported `DGRATING` surface: the grating equation it obeys, the image
//! position that follows from the geometry, and the order that cannot
//! propagate.
//!
//! Every reference number here is hand-derived from the file's own data, not
//! read back out of the tracer. `flat_transmission_grating.zmx` gives a
//! `DGRATING` surface `PARM 1 0.2` (0.2 lines per micrometre, so a 5 µm period)
//! and `PARM 2 -1` (order −1), on the back face of a 5 mm N-BK7 plate whose
//! front face is parallel to it, 30 mm in front of the image plane, at fields
//! of 0°, 10° in `y` and 10° in `x`. Two flat faces in series do not deviate a
//! ray, so Snell at the front face and the grating equation at the back one give
//! the diffracted angle in air with no need to know the glass index:
//!
//! ```text
//! n_glass · sin θ₁ = sin θ_field        (parallel plate)
//! sin θ₂ = sin θ_field + m λ / d        (grating equation, n₂ = 1)
//! ```

use std::path::{Path, PathBuf};

use taffeta::import::{self, ImportWarningKind, ImportedSystem};
use taffeta_core::InteractionKind;
use taffeta_core::types::Ray;
use taffeta_materials::presets;
use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::{BlockReason, Field, SurfaceRole, trace};

/// The directory the `taffeta-io` fixtures live in.
fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../taffeta-io/tests/fixtures")
}

/// The grating fixture, imported and ready to trace.
fn grating_system() -> ImportedSystem {
    import::from_zmx_file(fixtures().join("flat_transmission_grating.zmx"), &presets())
        .expect("the flat transmission grating imports")
}

/// The line density the fixture writes on its `DGRATING` surface, in lines per
/// micrometre (`PARM 1 0.2`).
const LINES_PER_UM: f64 = 0.2;

/// The order the fixture asks for (`PARM 2 -1`).
const ORDER: i32 = -1;

/// The distance from the grating to the image plane, the file's `DISZ 30`.
const IMAGE_GAP_MM: f64 = 30.0;

/// The grating period in mm: one line every `1 / LINES_PER_UM` micrometres.
fn period_mm() -> f64 {
    1.0e-3 / LINES_PER_UM
}

/// `m λ / d`, the right-hand side of the grating equation, for a wavelength in
/// nm and the period in mm.
fn dispersion(order: i32, wavelength_nm: f64) -> f64 {
    f64::from(order) * wavelength_nm * 1e-6 / period_mm()
}

/// The diffracted direction in air for a chief ray launched at `field_y_deg`,
/// from the parallel plate and the grating equation.
fn hand_derived_sin_theta2(field_y_deg: f64, wavelength_nm: f64) -> f64 {
    field_y_deg.to_radians().sin() + dispersion(ORDER, wavelength_nm)
}

/// The image height a direction with that sine leaves on the image plane, from
/// its tangent: `y = (gap) · tan θ₂`, written without the trigonometric
/// functions so the test shares no library call with the tracer.
fn image_height_mm(sin_theta2: f64) -> f64 {
    IMAGE_GAP_MM * sin_theta2 / (1.0 - sin_theta2 * sin_theta2).sqrt()
}

/// The chief ray of `field` at `wavelength_nm`, aimed at the stop the way an
/// analysis launches it.
fn chief_ray(imported: &ImportedSystem, field: Field, wavelength_nm: f64) -> Ray {
    let resolved = imported.system.resolve().expect("the system resolves");
    let launcher = Launcher::new(&resolved, wavelength_nm)
        .expect("the launcher builds")
        .with_mode(AimingMode::RealIterative);
    launcher
        .launch(field, taffeta_seq::Pupil::on_axis())
        .expect("the chief ray launches")
}

#[test]
fn the_grating_fixture_imports_as_a_diffractive_row() {
    let imported = grating_system();
    assert_eq!(imported.system.len(), 4, "the object plus three rows");
    let resolved = imported.system.resolve().expect("the system resolves");
    // Row 2 is the file's `SURF 3`: the `DGRATING` surface, and the stop.
    let grating = resolved
        .surfaces()
        .iter()
        .find(|surface| surface.kind() == InteractionKind::Diffract)
        .expect("one diffractive row");
    assert_eq!(grating.index, 2);
    assert_eq!(grating.role, SurfaceRole::Stop);
    // A linear grating phase has no paraxial power, and the substrate is a
    // plane, so the row is first-order neutral: the file's own words.
    assert!(grating.paraxial_power(1.0, 1.0, 587.0).abs() < 1e-15);
    // The image plane is the file's last surface, `IMAGE_GAP_MM` behind the
    // grating.
    assert_eq!(resolved.image_index(), Some(3));
    assert!(
        (resolved.surfaces()[3].vertex().z - grating.vertex().z - IMAGE_GAP_MM).abs() < 1e-12,
        "the image sits {} mm behind the grating",
        resolved.surfaces()[3].vertex().z - grating.vertex().z
    );
    // The one thing the file cannot say is reported: the orders either side of
    // the design order are not traced.
    assert!(
        imported
            .report
            .warnings
            .iter()
            .any(|finding| finding.kind == ImportWarningKind::GratingOrder && finding.surface == Some(3)),
        "the grating's single order is a finding: {}",
        imported.report
    );
    // The wavelength the file marks primary, and its fields.
    assert_eq!(imported.primary_wavelength_nm(), Some(587.0));
    assert_eq!(imported.fields.len(), 3);
}

#[test]
fn the_diffracted_direction_obeys_the_grating_equation_at_three_wavelengths() {
    let imported = grating_system();
    let resolved = imported.system.resolve().expect("the system resolves");
    // The file declares 587 nm and 550 nm; a real trace takes any wavelength,
    // so the equation is checked at three that are far apart.
    for wavelength_nm in [486.1327, 587.0, 656.2725] {
        let launcher = Launcher::new(&resolved, wavelength_nm)
            .expect("the launcher builds")
            .with_mode(AimingMode::RealIterative);
        for field in imported.fields.fields() {
            let ray = launcher
                .launch(*field, taffeta_seq::Pupil::on_axis())
                .expect("the chief ray launches");
            let result = trace::trace(&resolved, &ray).expect("the chief ray traces");
            assert!(result.blocked.is_none(), "the chief ray reaches the image: {result:?}");
            // Every frame in this file is the identity (it has no coordinate
            // break), so a record's global vectors are the surface's local
            // ones. The grating vector is along local +y, which is where the
            // equation below is written.
            let grating = result.record(2).expect("the grating is reached");
            let n1_sin_t1 = grating.n_before * grating.incoming.y;
            let n2_sin_t2 = grating.n_after * grating.direction.y;
            let rhs = dispersion(ORDER, wavelength_nm);
            assert!(
                (n2_sin_t2 - n1_sin_t1 - rhs).abs() <= 1e-12,
                "λ = {wavelength_nm} nm, field {:?}: n₂ sin θ₂ − n₁ sin θ₁ = {:e}, m λ / d = {rhs:e}",
                field.angles_deg(),
                n2_sin_t2 - n1_sin_t1
            );
        }
    }
}

#[test]
fn the_image_position_is_the_grating_equation_and_the_geometry() {
    let wavelength_nm = 587.0;
    let imported = grating_system();
    let resolved = imported.system.resolve().expect("the system resolves");

    // The axial chief ray runs along the axis, so it meets the grating at its
    // vertex (y = 0) and lands at `gap · tan θ₂`.
    let ray = chief_ray(&imported, Field::on_axis(), wavelength_nm);
    let result = trace::trace(&resolved, &ray).expect("the axial chief ray traces");
    let grating = result.record(2).expect("the grating is reached");
    assert!(
        grating.point.y.abs() < 1e-15,
        "the axis meets the grating at y = 0: {grating:?}"
    );
    let sin_theta2 = hand_derived_sin_theta2(0.0, wavelength_nm);
    let image = result.record(3).expect("the image plane is reached");
    assert!(
        (image.point.y - image_height_mm(sin_theta2)).abs() <= 1e-12,
        "the axial image lands at {} mm, the hand-derived {:.15} mm",
        image.point.y,
        image_height_mm(sin_theta2)
    );
    assert!(image.point.x.abs() < 1e-15, "the grating does not disperse in x");

    // The 10° field in y: the same equation with the field's own sine in it.
    // The aimer solves for a launch that meets the stop at its centre within
    // its 1e-9 mm tolerance, and that residual is what the landing point is
    // compared to here.
    let ray = chief_ray(&imported, Field::angle_y(10.0), wavelength_nm);
    let result = trace::trace(&resolved, &ray).expect("the 10° chief ray traces");
    let grating = result.record(2).expect("the grating is reached");
    assert!(
        (grating.direction.y - hand_derived_sin_theta2(10.0, wavelength_nm)).abs() <= 1e-12,
        "the diffracted direction is {}, the hand-derived sine {}",
        grating.direction.y,
        hand_derived_sin_theta2(10.0, wavelength_nm)
    );
    let image = result.record(3).expect("the image plane is reached");
    assert!(
        (image.point.y - image_height_mm(hand_derived_sin_theta2(10.0, wavelength_nm))).abs() <= 1e-8,
        "the 10° image lands at {} mm, the hand-derived {:.15} mm",
        image.point.y,
        image_height_mm(hand_derived_sin_theta2(10.0, wavelength_nm))
    );
}

#[test]
fn an_order_that_cannot_propagate_is_a_reported_failure() {
    // The fixture's plate turned into air and its density raised to 2 lines per
    // micrometre: a 0.5 µm period needs n sin θ = 1.174 at 587 nm from a medium
    // of index 1, so no order leaves the grating, in either medium.
    let text = "\
MODE SEQ
UNIT MM
WAVM 1 0.587 1
SURF 0
  TYPE STANDARD
  CURV 0
  DISZ INFINITY
SURF 1
  TYPE STANDARD
  CURV 0
  DISZ 10
  DIAM 10
SURF 2
  STOP
  TYPE DGRATING
  CURV 0
  PARM 1 2
  PARM 2 -1
  DISZ 30
  DIAM 7.5
SURF 3
  TYPE STANDARD
  CURV 0
  DISZ 0
  DIAM 13.3
";
    let imported = import::from_zmx(text, &presets()).expect("the system imports");
    let resolved = imported.system.resolve().expect("the system resolves");
    let launcher = Launcher::new(&resolved, 587.0).expect("the launcher builds");
    let ray = launcher
        .launch(Field::on_axis(), taffeta_seq::Pupil::on_axis())
        .expect("the chief ray launches");

    let result = trace::trace(&resolved, &ray).expect("the trace runs");
    assert_eq!(
        result.blocked,
        Some(BlockReason::Evanescent { surface: 1 }),
        "the grating is row 1 and no order propagates there"
    );
    assert_eq!(result.reached(), 2, "the trace stops at the grating");
    assert_eq!(result.kind_at(1), None, "the grating emitted nothing");

    // Reported, not dropped: a caller that insists on a complete path is told
    // which surface and what happened.
    let error = trace::trace_through(&resolved, &ray).expect_err("the ray stops short");
    let message = error.to_string();
    assert!(message.contains("surface 1"), "{message}");
    assert!(message.contains("evanescent"), "{message}");
}
