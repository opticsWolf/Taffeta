// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Rigid motions of several rows: the rows land at `M·F`, the others stay, and
//! the first-order model sees the axial part.

use std::sync::Arc;

use taffeta_core::material::{Constant, Vacuum};
use taffeta_core::types::Vec3;
use taffeta_core::{Conic, CoordinateBreak, Frame, Surface, interaction};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::perturbation::SurfacePerturbation;
use taffeta_seq::system::{AxisConvention, Conjugate, SeqSurface, SequentialSystem};

const D_LINE: f64 = 587.561_8;

fn glass() -> Arc<Constant> {
    Arc::new(Constant::real("glass", 1.5))
}

fn refracting(radius_mm: f64, thickness_mm: f64, into_glass: bool) -> SeqSurface {
    let surface = Surface::new(
        Arc::new(Conic::sphere(radius_mm).unwrap()),
        Arc::new(interaction::Refractive::default()),
    );
    if into_glass {
        SeqSurface::new(surface, glass(), thickness_mm)
    } else {
        SeqSurface::new(surface, Arc::new(Vacuum), thickness_mm)
    }
}

fn mirror(thickness_mm: f64) -> SeqSurface {
    SeqSurface::new(
        Surface::new(
            Arc::new(Conic::sphere(-300.0).unwrap()),
            Arc::new(interaction::Reflective::default()),
        ),
        Arc::new(Vacuum),
        thickness_mm,
    )
}

/// Two lenses and an image plane.
fn two_lenses(conjugate: Conjugate) -> SequentialSystem {
    SequentialSystem::vacuum()
        .with_conjugate(conjugate)
        .with(refracting(60.0, 4.0, true))
        .with(refracting(-60.0, 10.0, false))
        .with(refracting(80.0, 3.0, true))
        .with(refracting(-90.0, 30.0, false))
        .with_image_plane(30.0, None)
        .unwrap()
}

/// A tilt and decenter about a point on the axis.
fn motion(pivot_z: f64) -> Frame {
    let datum = Frame::translation(Vec3::new(0.0, 0.0, pivot_z)).unwrap();
    let step = Frame::from_tilts_deg(Vec3::new(0.05, -0.02, 0.1), 0.2, -0.1, 3.0).unwrap();
    datum.then(&step).then(&datum.inverse())
}

fn assert_frames(got: &Frame, want: &Frame, what: &str) {
    let origin = (got.origin() - want.origin()).norm();
    let turn = (got.rotation_matrix() - want.rotation_matrix()).norm();
    assert!(origin < 1e-11 && turn < 1e-13, "{what}: {origin:e} mm, {turn:e}");
}

/// Moves `rows` and checks every frame of the result.
fn check(system: &SequentialSystem, rows: &[usize], motion: Frame) -> SequentialSystem {
    let entries: Vec<_> = rows
        .iter()
        .map(|&row| SurfacePerturbation::new(row).with_rigid_motion(motion))
        .collect();
    let moved = system.try_perturbed(&entries).unwrap();
    let (before, after) = (system.frames().unwrap(), moved.frames().unwrap());
    for (row, (old, new)) in before.iter().zip(&after).enumerate() {
        let want = if rows.contains(&row) { motion.then(old) } else { *old };
        assert_frames(new, &want, &format!("row {row}"));
    }
    let infallible = system.perturbed(&entries).frames().unwrap();
    assert_eq!(infallible, after, "both entry points agree");
    moved
}

#[test]
fn a_moved_lens_lands_at_the_motion_of_its_frames_and_the_rest_stays() {
    let system = two_lenses(Conjugate::Infinite);
    check(&system, &[0, 1], motion(2.0));
    check(&system, &[2, 3], motion(15.5));
    check(&system, &[0, 1, 2, 3], motion(8.0));
}

#[test]
fn a_motion_carries_the_errors_the_surfaces_have() {
    let system = two_lenses(Conjugate::Infinite);
    let tilt = CoordinateBreak::new(Vec3::new(0.01, 0.0, 0.0), Vec3::new(0.0, 0.3, 0.0));
    let with_tilt = system.perturbed(&[SurfacePerturbation::new(3).with_local_break(tilt)]);
    let motion = motion(14.0);
    let one_call = system
        .try_perturbed(&[
            SurfacePerturbation::new(2).with_rigid_motion(motion),
            SurfacePerturbation::new(3)
                .with_local_break(tilt)
                .with_rigid_motion(motion),
        ])
        .unwrap();
    let two_calls = check(&with_tilt, &[2, 3], motion);
    assert_eq!(one_call.frames().unwrap(), two_calls.frames().unwrap());
    // A tilted surface that does not move keeps its break, digit for digit.
    let other = check(&with_tilt, &[0, 1], motion);
    assert_eq!(other.surfaces[3].local_break, Some(tilt));
}

#[test]
fn a_part_that_slides_changes_the_gaps_and_the_first_order_focus() {
    let system = two_lenses(Conjugate::Finite { distance_mm: 200.0 });
    let slide = Frame::translation(Vec3::new(0.0, 0.0, 0.25)).unwrap();

    let second = check(&system, &[2, 3], slide);
    assert!(second.surfaces.iter().all(|s| s.local_break.is_none()));
    let mut rebuilt = system.clone();
    rebuilt.surfaces[1].thickness_mm = 10.25;
    rebuilt.surfaces[3].thickness_mm = 29.75;
    let focus = |system: &SequentialSystem| ParaxialSystem::new(&system.resolve().unwrap(), D_LINE).unwrap().bfl();
    assert!((focus(&second).unwrap() - focus(&rebuilt).unwrap()).abs() < 1e-10);

    // The object stays where it is when the first lens slides away from it.
    let first = check(&system, &[0, 1], slide);
    assert_eq!(first.conjugate, Conjugate::Finite { distance_mm: 200.25 });
    assert!((first.surfaces[1].thickness_mm - 9.75).abs() < 1e-14);
}

#[test]
fn a_folded_and_a_signed_stack_move_the_same_way() {
    // A lens passed twice with a mirror behind it, once with the axis turned
    // at the mirror and once with negative gaps.
    let stack = |signed: bool| {
        let sign = if signed { -1.0 } else { 1.0 };
        // Folded frames are turned by half a turn, so radii change sign there.
        SequentialSystem::vacuum()
            .with(refracting(60.0, 4.0, true))
            .with(refracting(-60.0, 10.0, false))
            .with(mirror(sign * 10.0))
            .with(refracting(-60.0 * sign * -1.0, sign * 4.0, true))
            .with(refracting(60.0 * sign * -1.0, sign * 20.0, false))
            .with(SeqSurface::new(
                Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::PassThrough)),
                Arc::new(Vacuum),
                0.0,
            ))
    };
    for signed in [false, true] {
        let system = stack(signed);
        let folds = system.folds_at_mirrors();
        assert_eq!(folds, !signed);
        // Both passes of the lens move, the mirror stays.
        let lens = check(&system, &[0, 1, 3, 4], motion(2.0));
        assert_eq!(lens.folds_at_mirrors(), folds);
        // The mirror moves, the lens stays: both gaps grow by the slide.
        let slide = Frame::translation(Vec3::new(0.0, 0.0, 0.5)).unwrap();
        let mirror = check(&system, &[2], slide);
        assert!((mirror.surfaces[1].thickness_mm - 10.5).abs() < 1e-13);
        assert!((mirror.surfaces[2].thickness_mm.abs() - 10.5).abs() < 1e-13);
        check(&system, &[2], motion(14.0));
    }
}

#[test]
fn a_tilted_fold_mirror_keeps_the_leg_behind_it() {
    let system = SequentialSystem::vacuum()
        .with(refracting(60.0, 4.0, true))
        .with(refracting(-60.0, 10.0, false))
        .with(mirror(15.0).with_break(CoordinateBreak::new(Vec3::zeros(), Vec3::new(45.0, 0.0, 0.0))))
        .with_image_plane(15.0, None)
        .unwrap();
    check(&system, &[2], motion(14.0));
    check(&system, &[0, 1], motion(0.0));
}

#[test]
fn a_gap_that_changes_its_sign_does_not_change_how_the_stack_is_read() {
    let mut system = two_lenses(Conjugate::Infinite);
    system.surfaces[1].thickness_mm = 0.1;
    let slide = Frame::translation(Vec3::new(0.0, 0.0, -0.3)).unwrap();
    let moved = check(&system, &[2, 3], slide);
    assert!(moved.surfaces[1].thickness_mm < 0.0);
    assert_eq!(moved.axis, AxisConvention::Folded);
}

#[test]
fn no_motion_and_an_identity_motion_leave_the_system_alone() {
    let system = two_lenses(Conjugate::Infinite);
    assert!(SurfacePerturbation::new(1).is_noop());
    assert!(
        !SurfacePerturbation::new(1)
            .with_rigid_motion(Frame::identity())
            .is_noop()
    );
    let same = check(&system, &[0, 1], Frame::identity());
    for (a, b) in system.surfaces.iter().zip(&same.surfaces) {
        assert_eq!(a.thickness_mm.to_bits(), b.thickness_mm.to_bits());
        assert_eq!(a.local_break, b.local_break);
        assert_eq!(a.break_before, b.break_before);
    }
}

#[test]
fn a_motion_is_checked_like_the_other_fields() {
    let system = two_lenses(Conjugate::Infinite);
    assert!(
        system
            .try_perturbed(&[SurfacePerturbation::new(9).with_rigid_motion(motion(0.0))])
            .is_err()
    );
}
