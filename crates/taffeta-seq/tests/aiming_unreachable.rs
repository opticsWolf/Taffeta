// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! With `AimingMode::RealIterative`, a pupil point that no ray can reach must
//! count as blocked with `BlockReason::Unreachable`, never as a substitute ray.

mod common;

use taffeta_core::material::MaterialLibrary;
use taffeta_core::polarization::JonesVector;
use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::analysis::irradiance::{DifferentialSamples, IrradianceSamples, IrradianceSurface};
use taffeta_seq::analysis::{Mtf, PolarizedPupilMap, PupilPattern, SampledMtf, Sequence, SpotDiagram, Wavefront};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::error::SeqError;
use taffeta_seq::field::{Field, Pupil};
use taffeta_seq::footprint::FOOTPRINT_RING_SAMPLES;
use taffeta_seq::system::{ClearAperture, Conjugate, ResolvedSystem, SequentialSystem};
use taffeta_seq::trace::{BlockReason, trace};

const PATTERN: PupilPattern = PupilPattern::Sobol { points: 128, seed: 0 };
const STOP: usize = 3;

fn triplet_system(element_mm: f64, with_stop: bool) -> SequentialSystem {
    let (crown, flint) = (1.62041, 1.62004);
    let builder = [
        Row::new(30.0189, 4.0).index(crown).semi_diameter(element_mm),
        Row::new(-63.0945, 4.21698).semi_diameter(element_mm),
        Row::new(-18.2466, 4.0).index(flint).semi_diameter(element_mm),
        Row::new(31.338, 2.17393).semi_diameter(6.0),
        Row::new(623.507, 4.0).index(crown).semi_diameter(element_mm),
        Row::new(-16.4225, 43.5928).semi_diameter(element_mm),
    ]
    .into_iter()
    .fold(SystemBuilder::new(), SystemBuilder::row)
    .with_conjugate(Conjugate::Infinite);
    let builder = if with_stop { builder.with_stop(STOP) } else { builder };
    builder
        .build(&MaterialLibrary::new())
        .expect("builds")
        .with_image_plane(42.0, None)
        .expect("image")
}

fn triplet(element_mm: f64) -> ResolvedSystem {
    triplet_system(element_mm, true).resolve().expect("resolves")
}

fn aimed(system: &ResolvedSystem) -> Launcher<'_> {
    Launcher::new(system, common::D_LINE)
        .expect("launcher")
        .with_mode(AimingMode::RealIterative)
}

#[test]
fn unreachable_pupil_points_are_blocked_across_analyses() {
    let system = triplet(12.0);
    let packet_launcher = aimed(&system);
    let scalar_launcher = packet_launcher.clone().with_scalar_bundles(true);
    let pupils = PATTERN.points();

    for (deg, expected_unreachable, expected_chief_reachable) in
        [(25.0, 29usize, true), (30.0, 68usize, false), (35.0, 104usize, false)]
    {
        let field = Field::angle_y(deg);
        let mut unreachable_mask = Vec::with_capacity(pupils.len());
        let mut reachable_passing = 0usize;
        for &pupil in &pupils {
            let outcome = packet_launcher.aim(field, pupil).expect("aims");
            let unreachable = !outcome.converged;
            unreachable_mask.push(unreachable);
            if !unreachable {
                let traced = trace(&system, &outcome.ray).expect("traces");
                if traced.blocked.is_none() && traced.record_at_image(&system).is_some() {
                    reachable_passing += 1;
                }
            }
        }
        let unreachable_count = unreachable_mask.iter().filter(|&&u| u).count();
        assert_eq!(unreachable_count, expected_unreachable, "{deg} deg unreachable count");
        assert!(reachable_passing <= pupils.len() - expected_unreachable);

        // Spot: packet and scalar agree, unreachable points are blocked and not used.
        let spot_packet = SpotDiagram::compute_with(&packet_launcher, field, PATTERN).expect("spot packet");
        let spot_scalar = SpotDiagram::compute_with(&scalar_launcher, field, PATTERN).expect("spot scalar");
        assert_eq!(spot_packet.used(), reachable_passing, "{deg} deg spot used");
        assert_eq!(
            spot_packet.points, spot_scalar.points,
            "{deg} deg spot packet vs scalar"
        );
        for (point, &is_unreachable) in spot_packet.points.iter().zip(&unreachable_mask) {
            if is_unreachable {
                assert!(point.point.is_none(), "{deg} deg unreachable spot point must be None");
                assert_eq!(
                    point.blocked,
                    Some(BlockReason::Unreachable { surface: STOP }),
                    "{deg} deg unreachable spot block reason"
                );
            }
        }

        // Wavefront: at 25 deg the chief ray converges and wavefront uses only reachable rays;
        // at 30 and 35 deg the chief ray itself is unreachable and wavefront fails clearly.
        let chief_aim = packet_launcher.aim(field, Pupil::on_axis()).expect("chief aims");
        assert_eq!(
            chief_aim.converged, expected_chief_reachable,
            "{deg} deg chief converged"
        );
        if !expected_chief_reachable {
            let err = Wavefront::compute_with(&packet_launcher, field, PATTERN)
                .expect_err("unreachable chief ray must fail wavefront");
            assert!(
                err.to_string()
                    .contains("real aiming found no ray through the centre of the stop"),
                "{deg} deg unexpected wavefront error: {err}"
            );
        } else {
            let wf_packet = Wavefront::compute_with(&packet_launcher, field, PATTERN).expect("wf packet");
            let wf_scalar = Wavefront::compute_with(&scalar_launcher, field, PATTERN).expect("wf scalar");
            assert_eq!(wf_packet.used(), reachable_passing, "{deg} deg wavefront used");
            assert_eq!(
                wf_packet.samples, wf_scalar.samples,
                "{deg} deg wavefront packet vs scalar"
            );
            for (sample, &is_unreachable) in wf_packet.samples.iter().zip(&unreachable_mask) {
                if is_unreachable {
                    assert!(sample.opd_waves.is_none(), "{deg} deg unreachable opd must be None");
                    assert!(
                        sample.image_point.is_none(),
                        "{deg} deg unreachable image_point must be None"
                    );
                    assert_eq!(
                        sample.blocked,
                        Some(BlockReason::Unreachable { surface: STOP }),
                        "{deg} deg unreachable wavefront block reason"
                    );
                }
            }
        }

        // Irradiance (RaySample and DifferentialSamples): no hit and zero energy for unreachable points.
        let irr =
            IrradianceSamples::trace(&packet_launcher, field, PATTERN, IrradianceSurface::Image).expect("irradiance");
        let irr_hits = irr.samples.iter().filter(|s| s.hit.is_some()).count();
        assert_eq!(irr_hits, reachable_passing, "{deg} deg irradiance hits");
        for (sample, &is_unreachable) in irr.samples.iter().zip(&unreachable_mask) {
            if is_unreachable {
                assert!(sample.hit.is_none(), "{deg} deg unreachable irradiance hit");
                assert_eq!(sample.energy, 0.0, "{deg} deg unreachable irradiance energy");
            }
        }
        let diff = DifferentialSamples::trace(&packet_launcher, field, PATTERN, IrradianceSurface::Image)
            .expect("differential irradiance");
        assert_eq!(diff.hits.len(), reachable_passing, "{deg} deg differential hits");

        // Sampled MTF: packet and scalar agree, unreachable rays do not count as image hits.
        let sampling = SampledMtf {
            points: 128,
            scrambles: 2,
            sequence: Sequence::Sobol,
        };
        let mtf_packet = Mtf::geometric_sampled(&packet_launcher, field, &[10.0, 30.0], &sampling).expect("mtf packet");
        let mtf_scalar = Mtf::geometric_sampled(&scalar_launcher, field, &[10.0, 30.0], &sampling).expect("mtf scalar");
        assert_eq!(
            mtf_packet.image_hits, mtf_scalar.image_hits,
            "{deg} deg mtf packet vs scalar hits"
        );
        assert_eq!(
            mtf_packet.mtf.tangential.values, mtf_scalar.mtf.tangential.values,
            "{deg} deg mtf tangential packet vs scalar"
        );
        assert_eq!(
            mtf_packet.mtf.sagittal.values, mtf_scalar.mtf.sagittal.values,
            "{deg} deg mtf sagittal packet vs scalar"
        );
        assert!(
            mtf_packet.image_hits < 256 - expected_unreachable,
            "{deg} deg sampled MTF counted unreachable rays: {}",
            mtf_packet.image_hits
        );

        // Polarized pupil map: packet and scalar agree, unreachable points have None and Unreachable.
        let pol_packet =
            PolarizedPupilMap::compute_with(&packet_launcher, field, PATTERN, JonesVector::linear_horizontal())
                .expect("polarized packet");
        let pol_scalar =
            PolarizedPupilMap::compute_with(&scalar_launcher, field, PATTERN, JonesVector::linear_horizontal())
                .expect("polarized scalar");
        assert_eq!(
            pol_packet.points.len(),
            pol_scalar.points.len(),
            "{deg} deg polarized packet vs scalar len"
        );
        for (pkt, sca) in pol_packet.points.iter().zip(&pol_scalar.points) {
            assert_eq!(pkt.pupil, sca.pupil);
            assert_eq!(pkt.blocked, sca.blocked, "{deg} deg polarized packet vs scalar blocked");
            assert_opt_close(pkt.power, sca.power, 1e-12, "power");
            assert_opt_close(pkt.scalar_power, sca.scalar_power, 1e-12, "scalar_power");
            assert_opt_close(pkt.diattenuation, sca.diattenuation, 1e-12, "diattenuation");
            assert_opt_close(pkt.retardance, sca.retardance, 1e-8, "retardance");
            assert_opt_close(pkt.signed_retardance, sca.signed_retardance, 1e-8, "signed_retardance");
        }
        assert_eq!(
            pol_packet.used(),
            pupils.len() - expected_unreachable,
            "{deg} deg polarized used"
        );
        for (point, &is_unreachable) in pol_packet.points.iter().zip(&unreachable_mask) {
            if is_unreachable {
                assert!(point.power.is_none(), "{deg} deg unreachable polarized power");
                assert!(point.scalar_power.is_none(), "{deg} deg unreachable scalar power");
                assert!(point.diattenuation.is_none(), "{deg} deg unreachable diattenuation");
                assert!(point.retardance.is_none(), "{deg} deg unreachable retardance");
                assert!(
                    point.signed_retardance.is_none(),
                    "{deg} deg unreachable signed retardance"
                );
                assert_eq!(
                    point.blocked,
                    Some(BlockReason::Unreachable { surface: STOP }),
                    "{deg} deg unreachable polarized block reason"
                );
            }
        }
    }
}

#[test]
fn footprint_counts_unreachable_rays_as_blocked_without_widening_apertures() {
    let mut system = triplet_system(12.0, true);
    for (index, surface) in system.surfaces.iter_mut().enumerate() {
        if index != STOP {
            surface.clear_aperture = ClearAperture::Solved;
        }
    }
    let field = Field::angle_y(30.0);
    let report = system
        .solve_semi_diameters(&[field], &[common::D_LINE], 1.0)
        .expect("solves semi-diameters");
    assert!(report.blocked > 0, "unreachable rays must count as blocked");

    // Verify that no solved surface was widened by an unreachable substitute ray.
    let mut open = triplet_system(12.0, true);
    for (index, surface) in open.surfaces.iter_mut().enumerate() {
        if index != STOP {
            surface.surface.aperture = None;
        }
    }
    let open_resolved = open.resolve().expect("resolves");
    let launcher = aimed(&open_resolved);
    let mut max_reachable = vec![0.0_f64; open_resolved.len()];
    // Footprint uses chief + FOOTPRINT_RING_SAMPLES rays on the stop rim.
    let mut samples = Vec::with_capacity(1 + FOOTPRINT_RING_SAMPLES);
    samples.push(Pupil::on_axis());
    let edge = 1.0 - 1e-6;
    for k in 0..FOOTPRINT_RING_SAMPLES {
        let angle = std::f64::consts::TAU * k as f64 / FOOTPRINT_RING_SAMPLES as f64;
        samples.push(Pupil::from_polar(edge, angle));
    }
    let mut expected_unreachable = 0usize;
    for pupil in samples {
        let aim = launcher.aim(field, pupil).expect("aims");
        if !aim.converged {
            expected_unreachable += 1;
            continue;
        }
        let traced = trace(&open_resolved, &aim.ray).expect("traces");
        for record in &traced.records {
            let r = record.local.x.hypot(record.local.y);
            if r > max_reachable[record.index] {
                max_reachable[record.index] = r;
            }
        }
    }
    assert!(expected_unreachable > 0, "30 deg footprint must have unreachable rays");
    assert_eq!(
        report.blocked, expected_unreachable,
        "blocked {} != unreachable {}",
        report.blocked, expected_unreachable
    );
    for (index, solved) in report.semi_diameters_mm.iter().enumerate() {
        if let Some(radius) = solved {
            assert!(
                (*radius - max_reachable[index]).abs() < 1e-5 * max_reachable[index].max(1.0),
                "surface {index}: solved {radius} != max reachable {}",
                max_reachable[index]
            );
        }
    }
}

#[test]
fn system_without_stop_index_keeps_its_results() {
    let mut seq = triplet_system(12.0, false);
    for surface in &mut seq.surfaces {
        surface.surface.aperture = None;
    }
    let system = seq.resolve().expect("resolves");
    let paraxial = Launcher::new(&system, common::D_LINE)
        .expect("launcher")
        .with_pupil_radius(5.0)
        .with_mode(AimingMode::Paraxial);
    let real = Launcher::new(&system, common::D_LINE)
        .expect("launcher")
        .with_pupil_radius(5.0)
        .with_mode(AimingMode::RealIterative);
    assert!(real.stop_index().is_none());

    let field = Field::angle_y(10.0);
    let aim = real.aim(field, Pupil::new(0.5, 0.5)).expect("aims");
    assert!(!aim.converged, "without a stop index iterate reports converged = false");
    assert_eq!(real.unreachable_reason(&aim), None, "must not be marked unreachable");

    let pattern = PupilPattern::hexapolar(3);
    let spot_paraxial = SpotDiagram::compute_with(&paraxial, field, pattern).expect("paraxial spot");
    let spot_real = SpotDiagram::compute_with(&real, field, pattern).expect("real spot");
    assert_eq!(spot_real.used(), spot_paraxial.used());
    assert_eq!(spot_real.used(), pattern.count());
    assert_eq!(spot_real.points, spot_paraxial.points);

    let irr_paraxial =
        IrradianceSamples::trace(&paraxial, field, pattern, IrradianceSurface::Image).expect("paraxial irr");
    let irr_real = IrradianceSamples::trace(&real, field, pattern, IrradianceSurface::Image).expect("real irr");
    assert_eq!(irr_real.samples, irr_paraxial.samples);

    let pol_paraxial = PolarizedPupilMap::compute_with(&paraxial, field, pattern, JonesVector::linear_horizontal())
        .expect("paraxial pol");
    let pol_real =
        PolarizedPupilMap::compute_with(&real, field, pattern, JonesVector::linear_horizontal()).expect("real pol");
    assert_eq!(pol_real.points, pol_paraxial.points);
}

#[test]
fn unreachable_chief_ray_gives_clear_error_message() {
    let system = triplet(12.0);
    let launcher = aimed(&system);
    // At 50 degrees, no ray reaches the centre of the stop.
    let field = Field::angle_y(50.0);
    let aim = launcher.aim(field, Pupil::on_axis()).expect("aims");
    assert_eq!(
        launcher.unreachable_reason(&aim),
        Some(BlockReason::Unreachable { surface: STOP }),
        "chief ray at 50 deg must be unreachable"
    );

    let err = Wavefront::compute_with(&launcher, field, PupilPattern::hexapolar(2))
        .expect_err("wavefront must fail for unreachable chief ray");
    match err {
        SeqError::Analysis(message) => {
            assert!(
                message.contains("real aiming found no ray through the centre of the stop"),
                "unexpected message: {message}"
            );
        }
        other => panic!("expected SeqError::Analysis, got {other:?}"),
    }

    let traced = launcher.trace(field, Pupil::on_axis()).expect("traces");
    assert_eq!(traced.blocked, Some(BlockReason::Unreachable { surface: STOP }));
    assert!(traced.records.is_empty());
}

fn assert_opt_close(a: Option<f64>, b: Option<f64>, tol: f64, label: &str) {
    match (a, b) {
        (Some(x), Some(y)) => assert!((x - y).abs() <= tol, "{label}: {x} vs {y}"),
        (None, None) => {}
        _ => panic!("{label}: {a:?} vs {b:?}"),
    }
}
