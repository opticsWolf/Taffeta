// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! T1 tolerancing foundation: zero-perturbation identity, local break/return
//! placement, material and sag shifts, and the finite-difference check.

mod common;

use std::sync::Arc;

use taffeta_core::geometry::{Asphere, SagDelta, Zernike};
use taffeta_core::material::{Constant, Material, MaterialLibrary, ShiftedMaterial, Vacuum};
use taffeta_core::types::{Ray, Vec3, lines};
use taffeta_core::{Aperture, Conic, CoordinateBreak, Frame, Geometry, Surface, interaction};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::packet::PacketProgram;
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::perturbation::SurfacePerturbation;
use taffeta_seq::presets;
use taffeta_seq::system::{SeqSurface, SequentialSystem};
use taffeta_seq::trace::{self, SurfaceRecord, TraceResult};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// A plano-convex singlet in N-BK7 (the real dispersive preset) with the front
/// radius, centre thickness and a 95 mm back focus to an image plane.
fn singlet(catalogue: &MaterialLibrary, radius_mm: f64, thickness_mm: f64) -> SequentialSystem {
    SystemBuilder::new()
        .row(Row::new(radius_mm, thickness_mm).glass("N-BK7").semi_diameter(12.5))
        .row(Row::new(0.0, 0.0).semi_diameter(12.5))
        .build(catalogue)
        .expect("the singlet builds")
        .with_image_plane(95.0, Some(12.5))
        .expect("the image plane is added")
}

fn probe_ray() -> Ray {
    Ray::new(
        Vec3::new(0.2, 1.7, -5.0),
        Vec3::new(0.01, 0.02, 1.0),
        common::D_LINE,
        1.0,
    )
    .expect("a valid probe ray")
}

fn trace_probe(system: &SequentialSystem) -> TraceResult {
    let resolved = system.resolve().expect("the system resolves");
    trace::trace(&resolved, &probe_ray()).expect("the probe traces")
}

fn vec_bits(v: Vec3) -> [u64; 3] {
    [v.x.to_bits(), v.y.to_bits(), v.z.to_bits()]
}

fn record_bits_eq(a: &SurfaceRecord, b: &SurfaceRecord) -> bool {
    a.index == b.index
        && vec_bits(a.point) == vec_bits(b.point)
        && vec_bits(a.local) == vec_bits(b.local)
        && vec_bits(a.normal) == vec_bits(b.normal)
        && vec_bits(a.incoming) == vec_bits(b.incoming)
        && vec_bits(a.direction) == vec_bits(b.direction)
        && a.kind == b.kind
        && a.segment_mm.to_bits() == b.segment_mm.to_bits()
        && a.opl_mm.to_bits() == b.opl_mm.to_bits()
        && a.cumulative_opl_mm.to_bits() == b.cumulative_opl_mm.to_bits()
        && a.n_before.to_bits() == b.n_before.to_bits()
        && a.n_after.to_bits() == b.n_after.to_bits()
        && a.vignetted == b.vignetted
        && a.incident_angle_deg.to_bits() == b.incident_angle_deg.to_bits()
}

/// Bitwise equality of two trace results, stronger than float `==`.
fn trace_bits_eq(a: &TraceResult, b: &TraceResult) -> bool {
    vec_bits(a.start.origin) == vec_bits(b.start.origin)
        && vec_bits(a.start.direction) == vec_bits(b.start.direction)
        && a.start.wavelength_nm.to_bits() == b.start.wavelength_nm.to_bits()
        && a.start.energy.to_bits() == b.start.energy.to_bits()
        && a.blocked == b.blocked
        && a.total_internal_reflections == b.total_internal_reflections
        && vec_bits(a.exit.origin) == vec_bits(b.exit.origin)
        && vec_bits(a.exit.direction) == vec_bits(b.exit.direction)
        && a.exit.wavelength_nm.to_bits() == b.exit.wavelength_nm.to_bits()
        && a.exit.energy.to_bits() == b.exit.energy.to_bits()
        && a.opl_mm.to_bits() == b.opl_mm.to_bits()
        && a.path_mm.to_bits() == b.path_mm.to_bits()
        && a.throughput.to_bits() == b.throughput.to_bits()
        && a.records.len() == b.records.len()
        && a.records
            .iter()
            .zip(&b.records)
            .all(|(left, right)| record_bits_eq(left, right))
}

fn assert_same_trace(a: &SequentialSystem, b: &SequentialSystem, what: &str) {
    assert!(
        trace_bits_eq(&trace_probe(a), &trace_probe(b)),
        "{what}: the traces must be bit-identical"
    );
}

/// Bitwise equality of the optical outcome from `from_surface` onward: that
/// surface's record, every later record, the exit ray and the totals. A break
/// row's own local coordinate is expected to differ when the row is moved.
fn downstream_trace_bits_eq(a: &TraceResult, b: &TraceResult, from_surface: usize) -> bool {
    let records_a: Vec<&SurfaceRecord> = a.records.iter().filter(|r| r.index >= from_surface).collect();
    let records_b: Vec<&SurfaceRecord> = b.records.iter().filter(|r| r.index >= from_surface).collect();
    let records_eq = records_a.len() == records_b.len()
        && records_a
            .iter()
            .zip(&records_b)
            .all(|(left, right)| record_bits_eq(left, right));
    records_eq
        && vec_bits(a.exit.origin) == vec_bits(b.exit.origin)
        && vec_bits(a.exit.direction) == vec_bits(b.exit.direction)
        && a.exit.energy.to_bits() == b.exit.energy.to_bits()
        && a.opl_mm.to_bits() == b.opl_mm.to_bits()
        && a.path_mm.to_bits() == b.path_mm.to_bits()
        && a.throughput.to_bits() == b.throughput.to_bits()
}

fn assert_different_trace(a: &SequentialSystem, b: &SequentialSystem, what: &str) {
    assert!(
        !trace_bits_eq(&trace_probe(a), &trace_probe(b)),
        "{what}: the traces must differ"
    );
}

/// The exact bits of an origin and rotation matrix, for bit-identity checks.
fn frame_bits(frame: &Frame) -> ([u64; 3], Vec<u64>) {
    let origin = frame.origin();
    let rotation = frame.rotation_matrix();
    (
        [origin.x.to_bits(), origin.y.to_bits(), origin.z.to_bits()],
        rotation.iter().map(|value| value.to_bits()).collect(),
    )
}

fn assert_same_system_bits(a: &SequentialSystem, b: &SequentialSystem, what: &str) {
    assert_eq!(a.len(), b.len(), "{what}: surface count");
    let frames_a = a.frames().expect("a resolves");
    let frames_b = b.frames().expect("b resolves");
    for (index, (fa, fb)) in frames_a.iter().zip(&frames_b).enumerate() {
        assert_eq!(frame_bits(fa), frame_bits(fb), "{what}: frame {index}");
    }
    for (index, (sa, sb)) in a.surfaces.iter().zip(&b.surfaces).enumerate() {
        assert_eq!(sa.role, sb.role, "{what}: role {index}");
        assert_eq!(sa.clear_aperture, sb.clear_aperture, "{what}: clear aperture {index}");
        assert_eq!(
            sa.thickness_mm.to_bits(),
            sb.thickness_mm.to_bits(),
            "{what}: thickness {index}"
        );
        assert_eq!(sa.break_before, sb.break_before, "{what}: break before {index}");
        assert_eq!(sa.local_break, sb.local_break, "{what}: local break {index}");
    }
}

#[test]
fn zero_perturbation_is_bit_identical_to_nominal() -> TestResult {
    let catalogue = common::dispersive_catalogue();
    let nominal = presets::cooke_triplet_50mm(&catalogue)?.with_image_plane(43.5928, Some(20.0))?;
    let empty = nominal.perturbed(&[]);
    let noop = nominal.perturbed(&[SurfacePerturbation::new(0), SurfacePerturbation::new(3)]);

    for candidate in [&empty, &noop] {
        assert_same_system_bits(&nominal, candidate, "zero perturbation");
        for (index, (a, b)) in nominal.surfaces.iter().zip(&candidate.surfaces).enumerate() {
            assert!(
                Arc::ptr_eq(&a.surface.geometry, &b.surface.geometry),
                "geometry at {index} must be the same allocation"
            );
            assert!(
                Arc::ptr_eq(&a.medium_after, &b.medium_after),
                "medium at {index} must be the same allocation"
            );
        }
        assert_same_trace(&nominal, candidate, "zero perturbation");
        let pa = ParaxialSystem::new(&nominal.resolve()?, common::D_LINE)?;
        let pb = ParaxialSystem::new(&candidate.resolve()?, common::D_LINE)?;
        assert_eq!(pa.properties().efl_mm, pb.properties().efl_mm);
        assert_eq!(pa.properties().bfl_mm, pb.properties().bfl_mm);
    }
    // The nominal trace itself is reproducible before comparing any perturbed
    // system, so the bit assertion is not comparing two equally wrong runs.
    assert!(trace_bits_eq(&trace_probe(&nominal), &trace_probe(&nominal)));
    Ok(())
}

#[test]
fn zero_sag_delta_is_bit_identical_and_keeps_the_packet_fast_path() -> TestResult {
    let catalogue = common::dispersive_catalogue();
    let nominal = singlet(&catalogue, 51.68, 4.0);
    let base = Arc::clone(&nominal.surfaces[0].surface.geometry);
    let zero_delta: Arc<dyn taffeta_core::Geometry> = Arc::new(SagDelta::from_coefficients(
        Arc::clone(&base),
        12.5,
        vec![(5, 0.0), (6, 0.0), (11, 0.0)],
    )?);
    let zero = nominal.perturbed(&[SurfacePerturbation::new(0).with_geometry(zero_delta)]);
    assert_same_system_bits(&nominal, &zero, "zero SagDelta");
    assert_same_trace(&nominal, &zero, "zero SagDelta");
    assert!(
        PacketProgram::compile(&zero.resolve()?, common::D_LINE).is_some(),
        "a zero SagDelta must keep the radial packet program compilable"
    );

    // A non-zero departure changes the ray and falls off the radial fast path.
    let departure: Arc<dyn taffeta_core::Geometry> = Arc::new(SagDelta::from_coefficients(
        Arc::clone(&base),
        12.5,
        vec![(5, 3e-4), (11, 1e-4)],
    )?);
    let changed = nominal.perturbed(&[SurfacePerturbation::new(0).with_geometry(Arc::clone(&departure))]);
    assert_same_system_bits(&nominal, &changed, "nonzero SagDelta keeps frames");
    let changed_trace = trace_probe(&changed);
    assert!(changed_trace.blocked.is_none(), "{:?}", changed_trace.blocked);
    assert_different_trace(&nominal, &changed, "a real form error moves the ray");
    let resolved = changed.resolve()?;
    assert!(
        PacketProgram::compile(&resolved, common::D_LINE).is_none(),
        "a non-rotationally-symmetric departure must not claim the radial fast path"
    );
    // The ray lands on the departed sag, not on the nominal surface.
    let sag = resolved.surfaces()[0]
        .surface
        .geometry
        .sag(1.5, 2.0)
        .expect("the shape is defined there");
    let asphere = Asphere::from_curvature(1.0 / 51.68, 0.0, vec![])?;
    let expected = asphere.sag(1.5, 2.0).expect("base sag")
        + Zernike::delta(12.5, vec![(5, 3e-4), (11, 1e-4)])?
            .sag(1.5, 2.0)
            .expect("zernike sag");
    assert!((sag - expected).abs() < 1e-15, "sag {sag} vs {expected}");
    Ok(())
}

#[test]
fn shifted_material_is_exact_at_the_d_line_and_scales_dispersion() -> TestResult {
    let catalogue = common::dispersive_catalogue();
    let nominal = singlet(&catalogue, 51.68, 4.0);
    let base = Arc::clone(&nominal.surfaces[0].medium_after);
    let delta_n = 6e-4;
    let delta_vd_pct = 1.5;
    let shifted: Arc<dyn Material> = Arc::new(ShiftedMaterial::from_abbe_shift(
        Arc::clone(&base),
        delta_n,
        delta_vd_pct,
    )?);
    let perturbed = nominal.perturbed(&[SurfacePerturbation::new(0).with_medium_after(Arc::clone(&shifted))]);
    let resolved = perturbed.resolve()?;

    // Exact at the d line: n'_d = n_d + Δn_d.
    let want_d = base.n(lines::D) + delta_n;
    assert_eq!(
        resolved.index_after(0, lines::D)?.to_bits(),
        want_d.to_bits(),
        "d-line index must be exact"
    );
    let want_vd = (base.n(lines::D) - 1.0) / (base.n(lines::F) - base.n(lines::C)) * (1.0 + delta_vd_pct / 100.0);
    let got_vd = (resolved.index_after(0, lines::D)? - 1.0)
        / (resolved.index_after(0, lines::F)? - resolved.index_after(0, lines::C)?);
    assert!(
        (got_vd - want_vd).abs() <= 1e-11 * want_vd.abs(),
        "V_d {got_vd} vs {want_vd}"
    );

    // Zero shift is the nominal system, and a real shift changes the F-line
    // trace while leaving the d-line trace equal to the shifted d-line design.
    let zero: Arc<dyn Material> = Arc::new(ShiftedMaterial::new(Arc::clone(&base), 0.0, 0.0)?);
    let zero_system = nominal.perturbed(&[SurfacePerturbation::new(0).with_medium_after(zero)]);
    assert_same_trace(&nominal, &zero_system, "zero material shift");

    // A direct system carrying the same shifted medium reproduces the
    // perturbed system's trace at every line.
    let mut direct = nominal.clone();
    direct.surfaces[0].medium_after = Arc::clone(&shifted);
    for wavelength in [lines::F, lines::D, lines::C] {
        let ray = Ray::new(Vec3::new(0.2, 1.7, -5.0), Vec3::new(0.01, 0.02, 1.0), wavelength, 1.0)?;
        let a = trace::trace(&resolved, &ray)?;
        let b = trace::trace(&direct.resolve()?, &ray)?;
        assert!(trace_bits_eq(&a, &b), "shifted trace at {wavelength} nm");
    }
    // A real shift changes the F line but leaves the d-line design at the
    // shifted index.
    let f_ray = Ray::new(Vec3::new(0.2, 1.7, -5.0), Vec3::new(0.01, 0.02, 1.0), lines::F, 1.0)?;
    let nominal_f = trace::trace(&nominal.resolve()?, &f_ray)?;
    let shifted_f = trace::trace(&resolved, &f_ray)?;
    assert!(
        !trace_bits_eq(&nominal_f, &shifted_f),
        "the shifted glass must move the F-line ray"
    );
    Ok(())
}

#[test]
fn local_break_moves_only_its_own_surface() -> TestResult {
    let catalogue = common::dispersive_catalogue();
    let nominal = singlet(&catalogue, 51.68, 4.0);
    let local = CoordinateBreak::new(Vec3::new(0.25, -0.15, 0.0), Vec3::new(0.4, -0.2, 0.0));
    let perturbed = nominal.perturbed(&[SurfacePerturbation::new(0).with_local_break(local)]);
    let a = nominal.frames()?;
    let b = perturbed.frames()?;
    assert_ne!(
        frame_bits(&a[0]),
        frame_bits(&b[0]),
        "the perturbed surface itself moves"
    );
    for index in 1..a.len() {
        assert_eq!(
            frame_bits(&a[index]),
            frame_bits(&b[index]),
            "surface {index} is a neighbour and must not move"
        );
    }
    assert_different_trace(&nominal, &perturbed, "the moved surface bends the ray");

    // The local break is a pair with an exact identity return: no break, or a
    // zero break, is the nominal system bit for bit.
    let zero_break = CoordinateBreak::default();
    let with_zero = nominal.perturbed(&[SurfacePerturbation::new(0).with_local_break(zero_break)]);
    assert_same_system_bits(&nominal, &with_zero, "zero local break");
    assert_same_trace(&nominal, &with_zero, "zero local break");

    // A break on a middle surface leaves the surfaces on both sides nominal.
    let middle = nominal.perturbed(&[SurfacePerturbation::new(1).with_local_break(local)]);
    let c = middle.frames()?;
    assert_eq!(frame_bits(&a[0]), frame_bits(&c[0]), "neighbour before the break");
    assert_ne!(frame_bits(&a[1]), frame_bits(&c[1]), "the broken middle surface");
    assert_eq!(frame_bits(&a[2]), frame_bits(&c[2]), "neighbour after the break");
    Ok(())
}

#[test]
fn a_break_followed_by_its_return_with_no_surface_between_is_bit_identical() -> TestResult {
    // Two adjacent reference-plane rows, the first with a break and the second
    // with its return, are the identity: the following surface is placed where
    // it is in the plain stack, and a ray is not clipped by the pair. A pure
    // decenter keeps the round trip bit-exact; a general tilt/decenter return
    // restores the frame to round-off and still never clips.
    let air: Arc<dyn Material> = Arc::new(Vacuum);
    let plain = SequentialSystem::vacuum()
        .with(SeqSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::PassThrough)),
            Arc::clone(&air),
            0.0,
        ))
        .with(SeqSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::PassThrough)),
            Arc::clone(&air),
            10.0,
        ))
        .with(SeqSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::PassThrough))
                .with_aperture(Aperture::circular(10.0)),
            air,
            0.0,
        ));
    let decentered = CoordinateBreak::new(Vec3::new(0.7, -0.4, 0.0), Vec3::zeros());
    let build_broken = |break_before: CoordinateBreak| -> TestResult2 {
        Ok(SequentialSystem::vacuum()
            .with(
                SeqSurface::new(
                    Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::PassThrough)),
                    Arc::new(Vacuum),
                    0.0,
                )
                .with_break(break_before),
            )
            .with(
                SeqSurface::new(
                    Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::PassThrough)),
                    Arc::new(Vacuum),
                    10.0,
                )
                .with_break(break_before.reversed()?),
            )
            .with(SeqSurface::new(
                Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::PassThrough))
                    .with_aperture(Aperture::circular(10.0)),
                Arc::new(Vacuum),
                0.0,
            )))
    };
    // The ray passes through the break vertex, so both planes meet it at the
    // same point: this is the cleanest test of the frame's return.
    let ray = Ray::new(Vec3::new(0.7, -0.4, -5.0), Vec3::z(), lines::D, 1.0)?;
    let plain_resolved = plain.resolve()?;
    let plain_trace = trace::trace(&plain_resolved, &ray)?;
    assert!(plain_trace.blocked.is_none());

    let decenter_broken = build_broken(decentered)?;
    let decenter_resolved = decenter_broken.resolve()?;
    assert_eq!(
        frame_bits(plain_resolved.surfaces()[2].frame()),
        frame_bits(decenter_resolved.surfaces()[2].frame()),
        "a decenter return restores the frame bit for bit"
    );
    let decenter_trace = trace::trace(&decenter_resolved, &ray)?;
    assert!(
        downstream_trace_bits_eq(&plain_trace, &decenter_trace, 2),
        "the break row's own local coordinate moves; everything after its return is bit-identical"
    );

    let general = CoordinateBreak::new(Vec3::new(0.7, -0.4, 0.0), Vec3::new(5.0, 3.0, 2.0));
    let general_broken = build_broken(general)?;
    let general_resolved = general_broken.resolve()?;
    let nominal_frame = plain_resolved.surfaces()[2].frame();
    let returned_frame = general_resolved.surfaces()[2].frame();
    let origin_delta = (nominal_frame.origin() - returned_frame.origin()).norm();
    let rotation_delta = (nominal_frame.rotation_matrix() - returned_frame.rotation_matrix()).norm();
    assert!(origin_delta < 1e-14, "returned origin delta {origin_delta:e}");
    assert!(rotation_delta < 1e-14, "returned rotation delta {rotation_delta:e}");
    let general_trace = trace::trace(&general_resolved, &ray)?;
    assert!(
        general_trace.blocked.is_none(),
        "the return pair must not clip: {:?}",
        general_trace.blocked
    );
    let hit_a = plain_trace.record(2).expect("plain last hit");
    let hit_b = general_trace.record(2).expect("broken last hit");
    assert!(
        hit_a.vignetted == hit_b.vignetted && !hit_a.vignetted,
        "no vignetting change"
    );
    assert!(
        (hit_a.point - hit_b.point).norm() < 1e-13,
        "final hit delta {:e}",
        (hit_a.point - hit_b.point).norm()
    );
    assert!(
        (hit_a.direction - hit_b.direction).norm() < 1e-13,
        "final direction delta {:e}",
        (hit_a.direction - hit_b.direction).norm()
    );

    // With the local pair on a dummy row (no optical surface between break and
    // return) the next surface is exactly the nominal frame.
    let local = local_break_row_identity(&plain, &decentered)?;
    assert!(local);
    Ok(())
}

type TestResult2 = core::result::Result<SequentialSystem, Box<dyn std::error::Error>>;

fn local_break_row_identity(
    plain: &SequentialSystem,
    local: &CoordinateBreak,
) -> core::result::Result<bool, Box<dyn std::error::Error>> {
    // The row with the local pair moves, its next surface does not: that is the
    // break followed by its return with no optical surface between them.
    let decorated = plain.perturbed(&[SurfacePerturbation::new(0).with_local_break(*local)]);
    let a = plain.frames()?;
    let b = decorated.frames()?;
    if frame_bits(&a[1]) != frame_bits(&b[1]) || frame_bits(&a[2]) != frame_bits(&b[2]) {
        return Ok(false);
    }
    let ray = Ray::new(Vec3::new(0.1, -0.2, -5.0), Vec3::z(), lines::D, 1.0)?;
    let ta = trace::trace(&plain.resolve()?, &ray)?;
    let tb = trace::trace(&decorated.resolve()?, &ray)?;
    Ok(ta.blocked.is_none()
        && tb.blocked.is_none()
        && ta.record(2).map(|r| r.vignetted) == tb.record(2).map(|r| r.vignetted))
}

#[test]
fn a_sphere_tilted_by_sigma_equals_its_centre_offset() -> TestResult {
    let radius = 50.0_f64;
    let sigma_deg = 0.01_f64;
    let surface = |medium: Arc<dyn Material>| {
        SeqSurface::new(
            Surface::new(
                Arc::new(Conic::sphere(radius).expect("a sphere")),
                Arc::new(interaction::Refractive::default()),
            )
            .with_aperture(Aperture::circular(12.5)),
            medium,
            8.0,
        )
    };
    let image = || {
        SeqSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::PassThrough)),
            Arc::new(Vacuum),
            0.0,
        )
    };
    let glass: Arc<dyn Material> = Arc::new(Constant::real("glass", 1.5));
    let base = SequentialSystem::vacuum()
        .with(surface(Arc::clone(&glass)))
        .with(image());
    let tilt_break = CoordinateBreak::new(Vec3::zeros(), Vec3::new(sigma_deg, 0.0, 0.0));
    let tilted = base
        .perturbed(&[SurfacePerturbation::new(0).with_local_break(tilt_break)])
        .resolve()?;
    let axis = tilted.surfaces()[0].frame().axis();
    let tilted_centre = tilted.surfaces()[0].vertex() + axis * radius;

    // Tilt about the vertex sends the centre of curvature to origin + R·axis.
    // The equivalent unrotated sphere sits with its vertex offset by R·(axis − z),
    // whose transverse part is R·sin σ and whose axial part is R·(cos σ − 1).
    let exact_offset = Vec3::new(0.0, axis.y * radius, (axis.z - 1.0) * radius);
    let translated_exact = base
        .perturbed(&[SurfacePerturbation::new(0).with_local_break(CoordinateBreak::new(exact_offset, Vec3::zeros()))])
        .resolve()?;
    let centre_exact = translated_exact.surfaces()[0].vertex() + Vec3::z() * radius;
    assert!((tilted_centre - centre_exact).norm() < 1e-12, "exact centre match");

    let ray = Ray::new(Vec3::new(0.4, 2.0, -5.0), Vec3::new(0.01, 0.02, 1.0), lines::D, 1.0)?;
    let a = trace::trace(&tilted, &ray)?;
    let b = trace::trace(&translated_exact, &ray)?;
    assert!(a.blocked.is_none() && b.blocked.is_none());
    let image_a = a.record(1).expect("tilted image hit");
    let image_b = b.record(1).expect("translated image hit");
    assert!(
        (image_a.point - image_b.point).norm() < 1e-11,
        "sphere tilt and exact centre offset must trace the same: {:e}",
        (image_a.point - image_b.point).norm()
    );

    // The lateral-only R·sin σ decenter omits the O(σ²) axial term; the
    // difference is bounded by that term.
    let lateral_offset = Vec3::new(0.0, axis.y * radius, 0.0);
    let translated_lateral = base
        .perturbed(&[SurfacePerturbation::new(0).with_local_break(CoordinateBreak::new(lateral_offset, Vec3::zeros()))])
        .resolve()?;
    let c = trace::trace(&translated_lateral, &ray)?;
    let image_c = c.record(1).expect("lateral image hit");
    let residual = (image_a.point - image_c.point).norm();
    let omitted_axial = (radius * (axis.z - 1.0)).abs();
    println!("T1 sphere tilt/decenter: lateral residual {residual:.3e} mm, axial term {omitted_axial:.3e} mm");
    assert!(
        residual < 100.0 * omitted_axial + 1e-12,
        "lateral residual {residual:e} exceeds the O(σ²) axial term {omitted_axial:e}"
    );
    Ok(())
}

#[test]
fn a_single_perturbation_matches_a_finite_difference_sensitivity() -> TestResult {
    let catalogue = common::dispersive_catalogue();
    let nominal = singlet(&catalogue, 51.68, 4.0);
    let ray = probe_ray();
    let metric = |system: &SequentialSystem| -> f64 {
        let resolved = system.resolve().expect("resolves");
        let result = trace::trace(&resolved, &ray).expect("traces");
        assert!(result.blocked.is_none(), "{:?}", result.blocked);
        let image = result.record(2).expect("image record");
        // A single scalar observable: the transverse image height.
        image.point.y
    };
    let at_nominal = metric(&nominal);

    // Finite-difference sensitivity of the centre thickness through the
    // ordinary row builder, with no perturbation code on the path.
    let h = 1e-5;
    let plus = singlet(&catalogue, 51.68, 4.0 + h);
    let minus = singlet(&catalogue, 51.68, 4.0 - h);
    let derivative = (metric(&plus) - metric(&minus)) / (2.0 * h);

    // The same single perturbation through `perturbed`.
    let perturbed_plus = nominal.perturbed(&[SurfacePerturbation::new(0).with_thickness_mm(4.0 + h)]);
    let perturbed_minus = nominal.perturbed(&[SurfacePerturbation::new(0).with_thickness_mm(4.0 - h)]);
    assert_same_trace(
        &perturbed_plus,
        &plus,
        "the perturbed thickness matches a directly built row",
    );
    let actual_slope = (metric(&perturbed_plus) - metric(&perturbed_minus)) / (2.0 * h);
    println!("T1 thickness sensitivity: perturbed {actual_slope:.12e}, direct {derivative:.12e}");
    assert!(
        (actual_slope - derivative).abs() <= 1e-12 * derivative.abs().max(1.0),
        "finite-difference slopes differ: perturbed {actual_slope}, direct {derivative}"
    );
    // The forward difference from the nominal system approaches the central
    // derivative with an O(h) truncation term, as a sanity bound on the scale.
    let forward = (metric(&perturbed_plus) - at_nominal) / h;
    assert!(
        (forward - derivative).abs() <= 1e-2 * derivative.abs().max(1.0),
        "forward {forward} against central {derivative}"
    );

    // Geometry-swap radius perturbation against a direct builder at R ± h.
    let base = Arc::clone(&nominal.surfaces[0].surface.geometry);
    let radius = 51.68_f64;
    let convex = |r: f64| -> Arc<dyn taffeta_core::Geometry> { Arc::new(Conic::from_radius(r, 0.0).expect("conic")) };
    let plus_r = nominal.perturbed(&[SurfacePerturbation::new(0).with_geometry(convex(radius + h))]);
    let minus_r = nominal.perturbed(&[SurfacePerturbation::new(0).with_geometry(convex(radius - h))]);
    let direct_plus = singlet(&catalogue, radius + h, 4.0);
    let direct_minus = singlet(&catalogue, radius - h, 4.0);
    assert_same_trace(
        &plus_r,
        &direct_plus,
        "the perturbed radius matches a directly built row",
    );
    assert_same_trace(
        &minus_r,
        &direct_minus,
        "the perturbed radius matches a directly built row",
    );
    let radius_derivative = (metric(&plus_r) - metric(&minus_r)) / (2.0 * h);
    let radius_direct = (metric(&direct_plus) - metric(&direct_minus)) / (2.0 * h);
    println!("T1 radius sensitivity: perturbed {radius_derivative:.12e}, direct {radius_direct:.12e}");
    assert!(
        (radius_derivative - radius_direct).abs() <= 1e-12 * radius_direct.abs().max(1.0),
        "radius slopes differ: {radius_derivative} vs {radius_direct}"
    );
    // Sanity: the base geometry is still available and unchanged in the nominal.
    assert!(base.paraxial_curvature() > 0.0);
    assert!(
        ParaxialSystem::new(&nominal.resolve()?, common::D_LINE)?
            .properties()
            .efl_mm
            .is_some()
    );
    Ok(())
}

#[test]
fn an_error_on_the_first_surface_does_not_move_the_object() -> TestResult {
    use taffeta_seq::aiming::{AimingMode, Launcher};
    use taffeta_seq::{Field, Pupil};

    let nominal = singlet(&common::catalogue(), 50.0, 4.0).with_stop(0)?;
    let tilted = nominal.try_perturbed(&[SurfacePerturbation::new(0)
        .with_local_break(CoordinateBreak::new(Vec3::new(0.1, 0.0, 0.0), Vec3::new(0.0, 0.5, 0.0)))])?;
    let (nominal, tilted) = (nominal.resolve()?, tilted.resolve()?);
    assert!(nominal.surfaces()[0].frame().axis() != tilted.surfaces()[0].frame().axis());
    let ray = |system: &taffeta_seq::ResolvedSystem| -> taffeta_seq::Result<Ray> {
        Launcher::new(system, common::D_LINE)?
            .with_mode(AimingMode::Paraxial)
            .launch(Field::angle(1.0, 3.0), Pupil::new(0.4, -0.6))
    };
    let (before, after) = (ray(&nominal)?, ray(&tilted)?);
    assert_eq!(vec_bits(before.origin), vec_bits(after.origin));
    assert_eq!(vec_bits(before.direction), vec_bits(after.direction));
    Ok(())
}
