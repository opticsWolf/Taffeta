// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Total internal reflection: it reflects, it is counted, and it keeps the
//! medium.
//!
//! The collected OpticsLab loop returned `Err(TotalInternalReflection)` and
//! abandoned the ray. Here TIR is a branch: the ray reflects, the count rises,
//! and the optical path stays in the glass.
//!
//! One limitation is worth stating plainly, because it is a property of a
//! frame-resolved sequential model rather than of this trace loop: the frames
//! are resolved assuming the primary branch *crosses* the surface, so a TIR
//! inside a refracting face does not move the following vertices. A prism whose
//! TIR face has to redirect the rest of the prescription is written the way
//! sequential prism models are written — that face declares `Reflective` (see
//! `tests/mirrors.rs` for the fold), and the trace then reports `Reflected`
//! rather than `TotalInternalReflection`.

mod common;

use std::sync::Arc;

use taffeta_core::material::{Constant, Material, Vacuum};
use taffeta_core::types::{Ray, Vec3};
use taffeta_core::{Aperture, Conic, CoordinateBreak, Surface, interaction};
use taffeta_seq::system::{SeqSurface, SequentialSystem};
use taffeta_seq::trace;

/// An entrance face at z = 0 into glass, then a 45° hypotenuse 10 mm later.
fn prism(glass_index: f64) -> SequentialSystem {
    let glass: Arc<dyn Material> = Arc::new(Constant::real("glass", glass_index));
    let mut system = SequentialSystem::vacuum();
    system.push(SeqSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::Refractive::default()))
            .with_aperture(Aperture::circular(15.0)),
        Arc::clone(&glass),
        10.0,
    ));
    system.push(
        SeqSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::Refractive::default()))
                .with_aperture(Aperture::circular(20.0)),
            Arc::new(Vacuum),
            0.0,
        )
        .with_break(CoordinateBreak::new(Vec3::zeros(), Vec3::new(45.0, 0.0, 0.0))),
    );
    system
}

#[test]
fn a_prism_reflects_at_its_hypotenuse_and_counts_one_tir() {
    let resolved = prism(1.5).resolve().expect("the prism resolves");
    let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), common::D_LINE, 1.0).expect("the launch ray");
    let result = trace::trace(&resolved, &ray).expect("the trace runs");

    assert!(result.blocked.is_none(), "{:?}", result.blocked);
    assert_eq!(result.total_internal_reflections, 1, "one TIR must be counted");
    assert_eq!(result.records.len(), 2);

    let entrance = result.record(0).expect("the entrance hit");
    assert_eq!(entrance.kind, Some(taffeta_core::BranchKind::Refracted));
    common::assert_close(entrance.n_after, 1.5, 0.0, "the entrance face enters the glass");

    // 45° of incidence on n = 1.5 is past the 41.8° critical angle.
    let hypotenuse = result.record(1).expect("the hypotenuse hit");
    assert_eq!(hypotenuse.kind, Some(taffeta_core::BranchKind::TotalInternalReflection));
    common::assert_close(hypotenuse.incident_angle_deg, 45.0, 1e-9, "the incidence angle");
    common::assert_close(hypotenuse.n_before, 1.5, 0.0, "the index before");
    common::assert_close(hypotenuse.n_after, 1.5, 0.0, "TIR stays in the glass");
    common::assert_close(hypotenuse.point.z, 10.0, 1e-12, "the hypotenuse vertex");
    // The reflection is not the refraction the axis was resolved for: it goes
    // to +y.
    common::assert_close(hypotenuse.direction.y, 1.0, 1e-12, "reflected into +y");
    common::assert_close(hypotenuse.direction.z, 0.0, 1e-12, "with no forward component");

    // 5 mm in air to the entrance face, 10 mm in glass to the hypotenuse.
    common::assert_close(result.opl_mm, 5.0 + 1.5 * 10.0, 1e-12, "n·t stays in the glass");
    common::assert_close(result.path_mm, 15.0, 1e-12, "the geometric path");
    for record in &result.records {
        common::assert_close(record.opl_mm, record.n_before * record.segment_mm, 1e-12, "n·t");
    }
}

#[test]
fn the_same_hypotenuse_transmits_when_the_glass_is_not_dense_enough() {
    // With n = 1.2 the critical angle is 56.4°, so 45° refracts out: no TIR.
    let resolved = prism(1.2).resolve().expect("resolves");
    let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), common::D_LINE, 1.0).expect("the ray");
    let result = trace::trace(&resolved, &ray).expect("the trace runs");
    assert_eq!(result.total_internal_reflections, 0);
    let hypotenuse = result.record(1).expect("the hypotenuse hit");
    assert_eq!(hypotenuse.kind, Some(taffeta_core::BranchKind::Refracted));
    common::assert_close(hypotenuse.n_after, 1.0, 0.0, "the ray leaves into air");
    assert!(hypotenuse.direction.z > 0.0, "the ray keeps going forward");
}

#[test]
fn a_vignetted_ray_keeps_its_partial_path_and_a_reason() {
    // The same prism with a 2 mm entrance aperture: the axial ray passes, an
    // off-axis ray is recorded as blocked at surface 0 with the path so far.
    let mut system = prism(1.5);
    system.surfaces[0].surface = system.surfaces[0]
        .surface
        .clone()
        .with_aperture(Aperture::circular(2.0));
    let resolved = system.resolve().expect("resolves");
    let ray = Ray::new(Vec3::new(0.0, 5.0, -5.0), Vec3::z(), common::D_LINE, 1.0).expect("the ray");
    let result = trace::trace(&resolved, &ray).expect("the trace runs");
    assert_eq!(result.blocked, Some(taffeta_seq::BlockReason::Aperture { surface: 0 }));
    assert_eq!(result.records.len(), 1, "the partial path is kept");
    let record = result.records[0];
    assert!(record.vignetted);
    common::assert_close(record.point.y, 5.0, 1e-12, "the recorded hit");
    common::assert_close(result.opl_mm, 5.0, 1e-12, "the partial optical path");
}
