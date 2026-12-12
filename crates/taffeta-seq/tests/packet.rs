//! Equivalence to the scalar sequential trace and release costs.
#![allow(clippy::expect_used, clippy::unwrap_used)]

mod common;

use std::hint::black_box;
use std::sync::Arc;
use std::time::Instant;

use taffeta_coatings::{LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_core::aperture::Aperture;
use taffeta_core::coating::IdealCoating;
use taffeta_core::fresnel::Index;
use taffeta_core::geometry::{
    Asphere, Biconic, Conic, ForbesQbfs, ForbesQcon, Geometry, RadialProfile, Toroidal,
    XyPolynomial, Zernike,
};
use taffeta_core::interaction::{
    Absorbing, Coated, Diffractive, Interaction, PassThrough, Reflective, Refractive, ThinLens,
};
use taffeta_core::material::{Constant, Material, Vacuum};
use taffeta_core::phase::LinearGrating;
use taffeta_core::polarization::JonesVector;
use taffeta_core::snell::Side;
use taffeta_core::{CoordinateBreak, Hit, Ray, Surface, Vec3};
use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::analysis::{
    PupilFunction, PupilPattern, SeidelSums, SpotDiagram, Wavefront, ZernikeFit, ZernikeOrdering,
};
use taffeta_seq::{
    BlockReason, BundleOptions, BundleRay, Conjugate, Field, PacketProgram, ResolvedSystem,
    SeqSurface, SequentialSystem, SurfaceRole, trace_bundle,
};

const NM: f64 = common::D_LINE;

fn air() -> Arc<dyn Material> {
    Arc::new(Vacuum)
}

fn glass(n: f64) -> Arc<dyn Material> {
    Arc::new(Constant::real("test glass", n))
}

fn row(
    g: impl Geometry + 'static,
    i: impl Interaction + 'static,
    n: Arc<dyn Material>,
    gap: f64,
) -> SeqSurface {
    SeqSurface::new(Surface::new(Arc::new(g), Arc::new(i)), n, gap)
}

fn flat(i: impl Interaction + 'static, n: Arc<dyn Material>, gap: f64) -> SeqSurface {
    row(Conic::plane(), i, n, gap)
}

fn resolve(
    object: Arc<dyn Material>,
    rows: impl IntoIterator<Item = SeqSurface>,
) -> ResolvedSystem {
    let mut system = SequentialSystem::new(object, Conjugate::Infinite);
    for row in rows {
        system.push(row);
    }
    system.resolve().unwrap()
}

fn ray(x: f64, y: f64, z: f64, d: Vec3) -> Ray {
    Ray::new(Vec3::new(x, y, z), d, NM, 0.73).unwrap()
}

fn comparison(system: &ResolvedSystem, rays: &[Ray], reference: Option<&[f64]>) -> Vec<BundleRay> {
    if reference.is_none() {
        compare_polarized(system, rays);
    }
    let mut packet = Vec::new();
    let mut scalar = Vec::new();
    let program = PacketProgram::compile(system, NM).expect("fixture compiles");
    program
        .trace(
            rays,
            BundleOptions {
                force_scalar: false,
                reference,
            },
            &mut packet,
        )
        .unwrap();
    trace_bundle(
        system,
        rays,
        BundleOptions {
            force_scalar: true,
            reference,
        },
        &mut scalar,
    )
    .unwrap();
    assert_eq!(packet.len(), rays.len());
    for (i, (p, s)) in packet.iter().zip(scalar).enumerate() {
        let close = |a: f64, b: f64, part: &str| {
            assert!(
                (a - b).abs() <= 1e-12,
                "ray {i} {part}: {a} versus {b} (delta {})",
                a - b
            );
        };
        let check_vec = |a: Vec3, b: Vec3, part| {
            for axis in 0..3 {
                close(a[axis], b[axis], part);
            }
        };
        assert_eq!(p.summary.blocked, s.summary.blocked, "ray {i}");
        assert_eq!(p.summary.reached, s.summary.reached, "ray {i}");
        assert_eq!(
            p.summary.total_internal_reflections,
            s.summary.total_internal_reflections
        );
        close(p.summary.path_mm, s.summary.path_mm, "path");
        close(p.summary.opl_mm, s.summary.opl_mm, "OPL");
        close(p.summary.throughput, s.summary.throughput, "throughput");
        close(p.summary.exit.energy, s.summary.exit.energy, "energy");
        check_vec(p.summary.exit.origin, s.summary.exit.origin, "exit point");
        check_vec(
            p.summary.exit.direction,
            s.summary.exit.direction,
            "exit direction",
        );
        match (p.image, s.image) {
            (Some(p), Some(s)) => {
                assert_eq!(
                    (p.index, p.kind, p.vignetted),
                    (s.index, s.kind, s.vignetted)
                );
                check_vec(p.point, s.point, "image point");
                check_vec(p.local, s.local, "image local point");
                check_vec(p.direction, s.direction, "image direction");
                check_vec(p.incoming, s.incoming, "image incoming");
                check_vec(p.normal, s.normal, "image normal");
                close(p.segment_mm, s.segment_mm, "image segment");
                close(p.opl_mm, s.opl_mm, "image segment OPL");
                close(
                    p.cumulative_opl_mm,
                    s.cumulative_opl_mm,
                    "image cumulative OPL",
                );
                assert_eq!((p.n_before, p.n_after), (s.n_before, s.n_after));
            }
            (None, None) => {}
            _ => panic!("ray {i}: packet and scalar disagree on whether the image was reached"),
        }
    }
    packet
}

fn compare_polarized(system: &ResolvedSystem, rays: &[Ray]) {
    use taffeta_seq::{trace_polarized, trace_polarized_bundle, trace_polarized_field_bundle};
    let input = JonesVector::new(Index::new(0.3, 0.6), Index::new(0.2, -0.5));
    let mut packet = Vec::new();
    let mut fields = Vec::new();
    trace_polarized_bundle(system, rays, &input, false, &mut packet).unwrap();
    trace_polarized_field_bundle(system, rays, &input, false, &mut fields).unwrap();
    assert_eq!(rays.len(), packet.len());
    assert_eq!(rays.len(), fields.len());
    for (i, ((ray, p), field)) in rays.iter().zip(packet).zip(fields).enumerate() {
        let s = trace_polarized(system, ray, &input).unwrap();
        let check = |err: f64, part: &str| assert!(err <= 1e-12, "ray {i}, {part}: error {err:e}");
        assert_eq!(p.summary.blocked, s.trace.blocked, "ray {i}");
        assert_eq!(p.summary.reached, s.trace.reached(), "ray {i}");
        assert_eq!(
            p.summary.total_internal_reflections,
            s.trace.total_internal_reflections
        );
        check(
            (p.summary.exit.origin - s.trace.exit.origin).amax(),
            "exit point",
        );
        check(
            (p.summary.exit.direction - s.trace.exit.direction).amax(),
            "exit direction",
        );
        check((p.summary.opl_mm - s.trace.opl_mm).abs(), "OPL");
        check((p.summary.path_mm - s.trace.path_mm).abs(), "path");
        check(
            (p.summary.throughput - s.trace.throughput).abs(),
            "throughput",
        );
        check(
            (p.summary.exit.energy - s.trace.exit.energy).abs(),
            "energy",
        );
        check((p.power() - s.power()).abs(), "exit power");
        check((p.power_in() - s.power_in()).abs(), "launch power");
        for (p, s) in p.field.iter().zip(&s.field) {
            check((*p - s).norm(), "field");
        }
        assert_eq!(field.summary, p.summary);
        check(
            (field.power_in() - s.power_in()).abs(),
            "field-only launch power",
        );
        for (f, s) in field.field.iter().zip(&s.field) {
            check((*f - s).norm(), "field-only output");
        }
        for (p, s) in p.prt().iter().zip(&s.prt) {
            check((*p - s).norm(), "PRT");
        }
        match (p.jones(), s.jones()) {
            (Some(p), Some(s)) => {
                for (p, s) in [p.a, p.b, p.c, p.d].into_iter().zip([s.a, s.b, s.c, s.d]) {
                    check((p - s).norm(), "Jones");
                }
            }
            (None, None) => {}
            _ => panic!("ray {i}, Jones validity"),
        }
    }
}

fn cooke() -> ResolvedSystem {
    taffeta_seq::presets::cooke_triplet_50mm(&common::dispersive_catalogue())
        .unwrap()
        .resolve()
        .unwrap()
}

fn launch(system: &ResolvedSystem, field: Field, pattern: PupilPattern) -> Vec<Ray> {
    let launcher = Launcher::new(system, NM)
        .unwrap()
        .with_pupil_radius(5.0)
        .with_mode(AimingMode::Paraxial);
    let launch = launcher.for_field(field).unwrap();
    pattern
        .points()
        .into_iter()
        .map(|p| launch.launch(p).unwrap())
        .collect()
}

#[test]
fn cooke_full_bundle_tails_and_relative_opl() {
    let system = cooke();
    for field in [Field::on_axis(), Field::angle_y(8.0), Field::angle_y(16.0)] {
        let rays = launch(&system, field, PupilPattern::hexapolar(15));
        assert_eq!(rays.len(), 721);
        let chief = taffeta_seq::trace::trace(&system, &rays[0]).unwrap();
        let segments: Vec<_> = chief.records.iter().map(|r| r.segment_mm).collect();
        comparison(&system, &rays, None);
        comparison(&system, &rays, Some(&segments));
        for tail in 1..=3 {
            comparison(&system, &rays[..8 + tail], None);
        }
    }
}

#[test]
fn explicit_fresnel_uses_the_same_primary_packet_as_bare_interfaces() {
    let catalogue = common::dispersive_catalogue();
    let bare = taffeta_seq::presets::cooke_triplet_50mm(&catalogue).unwrap();
    let mut coated = bare.clone();
    for row in &mut coated.surfaces {
        row.surface.coating = Some(Arc::new(taffeta_core::coating::FresnelCoating));
    }
    let bare = bare.resolve().unwrap();
    let coated = coated.resolve().unwrap();
    let rays = launch(&bare, Field::angle_y(8.0), PupilPattern::hexapolar(6));
    assert_eq!(
        comparison(&bare, &rays, None),
        comparison(&coated, &rays, None)
    );
}

#[test]
fn cooke_analyses_match_the_forced_scalar_reference() {
    let system = cooke();
    let launcher = Launcher::new(&system, NM)
        .unwrap()
        .with_pupil_radius(5.0)
        .with_mode(AimingMode::Paraxial);
    let scalar = launcher.clone().with_scalar_bundles(true);
    let field = Field::angle_y(8.0);
    let pattern = PupilPattern::hexapolar(15);
    let p = Wavefront::compute_with(&launcher, field, pattern).unwrap();
    let s = Wavefront::compute_with(&scalar, field, pattern).unwrap();
    for (p, s) in p.samples.iter().zip(&s.samples) {
        assert_eq!(p.pupil, s.pupil);
        assert_eq!(p.blocked, s.blocked);
        assert!((p.opl_mm - s.opl_mm).abs() <= 1e-12);
        match (p.opd_mm, s.opd_mm) {
            (Some(p), Some(s)) => assert!((p - s).abs() <= 1e-12),
            (None, None) => {}
            _ => panic!("a sample changed its OPD validity"),
        }
    }
    let p = ZernikeFit::compute(&p, ZernikeOrdering::Fringe, 37).unwrap();
    let s = ZernikeFit::compute(&s, ZernikeOrdering::Fringe, 37).unwrap();
    for (p, s) in p.coefficients.iter().zip(&s.coefficients) {
        assert!((p - s).abs() <= 1e-12);
    }
    let p = SpotDiagram::compute_with(&launcher, field, pattern).unwrap();
    let s = SpotDiagram::compute_with(&scalar, field, pattern).unwrap();
    for (p, s) in p.points.iter().zip(&s.points) {
        assert_eq!(p.blocked, s.blocked);
        match (p.point, s.point) {
            (Some(p), Some(s)) => assert!((p - s).norm() <= 1e-12),
            (None, None) => {}
            _ => panic!("a sample changed its spot validity"),
        }
    }
    let p = PupilFunction::compute(&launcher, field, 32).unwrap();
    let s = PupilFunction::compute(&scalar, field, 32).unwrap();
    assert_eq!(p.transmitting, s.transmitting);
    assert!((p.bandwidth - s.bandwidth).norm() <= 1e-12);
    for (p, s) in p.samples.iter().zip(&s.samples) {
        assert!((p - s).norm() <= 1e-12);
    }
}

#[test]
fn a_bundle_keeps_each_wavelength_and_input_order() {
    let system = cooke();
    let mut rays = launch(&system, Field::on_axis(), PupilPattern::hexapolar(2));
    for (i, ray) in rays.iter_mut().enumerate() {
        if (i / 5) % 2 == 1 {
            ray.wavelength_nm = 500.0;
        }
    }
    compare_polarized(&system, &rays);
    let mut packet = Vec::new();
    let mut scalar = Vec::new();
    trace_bundle(&system, &rays, BundleOptions::default(), &mut packet).unwrap();
    trace_bundle(
        &system,
        &rays,
        BundleOptions {
            force_scalar: true,
            reference: None,
        },
        &mut scalar,
    )
    .unwrap();
    assert_eq!(packet, scalar);
    let program = PacketProgram::compile(&system, NM).unwrap();
    program
        .trace(&rays, BundleOptions::default(), &mut packet)
        .unwrap();
    assert_eq!(packet, scalar);
}

#[test]
fn asphere_with_even_and_odd_terms() {
    let asphere = Asphere::from_radius(24.0, -0.5, vec![0.001, 0.0007, 0.00002])
        .unwrap()
        .with_odd_terms(vec![0.0, -0.0002, 0.00003])
        .unwrap();
    let system = resolve(
        air(),
        [
            row(Conic::plane(), PassThrough, air(), 2.0),
            row(asphere, Refractive::default(), glass(1.62), 7.0),
            row(
                Conic::sphere(-77.0).unwrap(),
                Refractive::default(),
                air(),
                30.0,
            ),
            flat(PassThrough, air(), 0.0),
        ],
    );
    let rays: Vec<_> = (0..95)
        .map(|i| {
            let x = i as f64 * 0.15 - 7.0;
            ray(x, 0.2 * x, -10.0, Vec3::new(0.13, 0.07, 1.0))
        })
        .collect();
    let result = comparison(&system, &rays, Some(&[10.0, 3.0, 7.0, 25.0]));
    compare_polarized(&system, &rays);
    assert!(result.iter().any(|r| r.image.is_some()));
}

#[test]
fn asphere_continuation_keeps_the_earlier_path_and_index() {
    let shape = Asphere::from_curvature(0.0, 0.0, vec![0.0, 0.01]).unwrap();
    let system = resolve(
        air(),
        [
            flat(PassThrough, glass(1.5), 12.0),
            row(shape, PassThrough, air(), 6.0),
            flat(PassThrough, air(), 0.0),
        ],
    );
    let tilt = Vec3::new(0.2, 0.0, 0.96_f64.sqrt());
    let x = 1.0 - 30.0 * tilt.x / tilt.z;
    let rays = [
        ray(0.0, 0.0, -30.0, Vec3::z()),
        ray(x, 0.0, -30.0, tilt),
        ray(0.0, 0.0, -29.0, Vec3::z()),
        ray(0.0, 0.0, -28.0, Vec3::z()),
    ];
    let result = comparison(&system, &rays, Some(&[30.0, 12.0, 6.0]));
    compare_polarized(&system, &rays);
    assert!(
        result
            .iter()
            .all(|ray| ray.summary.reached == 3 && ray.image.is_some())
    );
}

#[test]
fn fold_and_cemented_interface() {
    let mirror = flat(Reflective::default(), air(), 30.0).with_break(CoordinateBreak::new(
        Vec3::new(0.23, -0.51, 0.17),
        Vec3::new(45.0, 12.0, -9.0),
    ));
    let fold = resolve(air(), [mirror, flat(PassThrough, air(), 0.0)]);
    let rays: Vec<_> = (0..17)
        .map(|i| ray(i as f64 * 0.3 - 1.0, 0.5, -12.0, Vec3::z()))
        .collect();
    let result = comparison(&fold, &rays, None);
    assert!(result.iter().all(|r| r.image.is_some()));

    let r = Refractive::default();
    let cemented = resolve(
        air(),
        [
            row(Conic::sphere(35.0).unwrap(), r, glass(1.5), 4.0),
            flat(r, glass(1.66), 0.0),
            flat(r, glass(1.6), 5.0),
            row(Conic::sphere(-40.0).unwrap(), r, air(), 24.0),
            flat(PassThrough, air(), 0.0),
        ],
    );
    let scalar = taffeta_seq::trace::trace(&cemented, &rays[0]).unwrap();
    assert_eq!(scalar.records[2].segment_mm, 0.0);
    comparison(&cemented, &rays, None);
}

#[test]
fn aperture_ranks_two_forward_conic_roots() {
    let mut near = row(
        Conic::from_curvature(0.2, -1.0).unwrap(),
        PassThrough,
        air(),
        0.0,
    );
    near.surface.aperture = Some(Aperture::circular(1.0).decentered(1.1, 0.0));
    let mut far = near.clone();
    far.surface.aperture = Some(Aperture::circular(1.0).decentered(8.9, 0.0));
    let rays = [-0.15, -0.07, 0.0, 0.07, 0.15].map(|y| ray(0.0, y, -1.0, Vec3::new(1.0, 0.0, 1.0)));
    let near = comparison(&resolve(air(), [near]), &rays, None);
    let far = comparison(&resolve(air(), [far]), &rays, None);
    for (near, far) in near.iter().zip(far) {
        assert!(near.image.unwrap().local.x < 2.0);
        assert!(far.image.unwrap().local.x > 8.0);
    }
}

#[test]
fn mixed_tir_apertures_misses_dummy_and_virtual() {
    let r = Refractive::default();
    let prism = resolve(
        glass(1.5),
        [flat(r, air(), 0.0), flat(PassThrough, air(), 0.0)],
    );
    let rays = [0.2, 0.8, 0.4, 1.1, 0.9].map(|x| ray(0.1, 0.0, -1.0, Vec3::new(x, 0.0, 0.6)));
    let result = comparison(&prism, &rays, None);
    assert_eq!(result[0].summary.total_internal_reflections, 0);
    assert_eq!(result[1].summary.total_internal_reflections, 1);

    let hypotenuse = flat(r, air(), 0.0).with_break(CoordinateBreak::new(
        Vec3::zeros(),
        Vec3::new(45.0, 0.0, 0.0),
    ));
    let prism = resolve(air(), [flat(r, glass(1.5), 10.0), hypotenuse]);
    let rays = [-0.2, 0.0, 0.2, 0.6, -0.3].map(|y| ray(0.1, 0.0, -5.0, Vec3::new(0.0, y, 1.0)));
    let result = comparison(&prism, &rays, None);
    assert_eq!(result[1].summary.total_internal_reflections, 1);
    assert!(
        result
            .iter()
            .any(|r| r.summary.total_internal_reflections == 0)
    );

    for aperture in [
        Aperture::circular(2.0),
        Aperture::annular(0.5, 2.0),
        Aperture::annular(0.5, 2.0)
            .decentered(0.1, 0.2)
            .obscuration(),
        Aperture::rectangular(2.0, 1.0),
    ] {
        let mut stop = flat(PassThrough, air(), 1.0);
        stop.role = SurfaceRole::Stop;
        stop.surface.aperture = Some(aperture);
        let system = resolve(air(), [stop, flat(PassThrough, air(), 0.0)]);
        let rays = [0.0, 0.5, 2.0 - 1e-14, 2.0, 2.0 + 1e-14, 2.1, 4.0]
            .map(|x| ray(x, 0.0, -1.0, Vec3::z()));
        let result = comparison(&system, &rays, None);
        assert!(
            result
                .iter()
                .any(|r| matches!(r.summary.blocked, Some(BlockReason::Aperture { .. })))
        );
        assert!(result.iter().any(|r| r.summary.blocked.is_none()));
    }

    let miss = resolve(
        air(),
        [row(Conic::sphere(2.0).unwrap(), r, glass(1.5), 5.0)],
    );
    let rays = [0.0, 1.9, 2.0, 2.1, 4.0].map(|x| ray(x, 0.0, -1.0, Vec3::z()));
    assert_eq!(
        comparison(&miss, &rays, None)[4].summary.blocked,
        Some(BlockReason::Miss { surface: 0 })
    );

    let mut dummy = flat(PassThrough, air(), 2.0);
    dummy.role = SurfaceRole::Dummy;
    let reference = resolve(air(), [dummy, flat(PassThrough, air(), 0.0)]);
    let rays = [-0.5, 0.5, 1.0, 2.5].map(|z| ray(0.0, 0.0, z, Vec3::z()));
    let result = comparison(&reference, &rays, None);
    assert_eq!(result[0].summary.reached, 2);
    assert_eq!(result[1].summary.reached, 1);
    assert_eq!(
        result[3].summary.blocked,
        Some(BlockReason::Miss { surface: 1 })
    );

    let absorb = resolve(air(), [flat(Absorbing, air(), 0.0)]);
    assert_eq!(
        comparison(&absorb, &rays, None)[0].summary.blocked,
        Some(BlockReason::Absorbed { surface: 0 })
    );
}

#[test]
fn surface_and_interaction_coatings() {
    let film = glass(1.38);
    let stack = LayerStack::quarter_wave_ar(NM, film.as_ref());
    let coating = Arc::new(NavetteCoating::new(
        stack,
        MaterialRegistry::new().with(film),
    ));
    let mut front = row(
        Conic::sphere(50.0).unwrap(),
        Refractive { branching: true },
        glass(1.52),
        5.0,
    );
    front.surface.coating = Some(coating);
    let mirror = Coated::new(
        Arc::new(Reflective { branching: true }),
        Arc::new(IdealCoating::splitter(0.35)),
    );
    let mut back = flat(mirror, glass(1.52), 0.0);
    back.surface.coating = Some(Arc::new(IdealCoating::splitter(0.99)));
    let system = resolve(air(), [front, back]);
    let rays: Vec<_> = (0..11)
        .map(|i| ray(i as f64 * 0.5, -0.3, -5.0, Vec3::z()))
        .collect();
    let result = comparison(&system, &rays, None);
    assert!(result.iter().all(|r| r.summary.throughput < 0.35));
}

#[test]
fn each_coated_packet_lane_calls_the_fused_door_once() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    use taffeta_core::coating::Coating;
    use taffeta_core::fresnel::{self, Amplitudes, Power};

    #[derive(Debug, Default)]
    struct CountedFilm(AtomicUsize);

    impl Coating for CountedFilm {
        fn response(&self, cos: f64, _: f64, n1: Index, n2: Index, _: bool) -> Power {
            fresnel::power(n1.re, n2, cos)
        }

        fn answer(
            &self,
            cos: f64,
            _: f64,
            n1: Index,
            n2: Index,
            _: bool,
            out: &mut Option<Amplitudes>,
        ) -> Power {
            self.0.fetch_add(1, Ordering::Relaxed);
            let (amplitudes, power) = fresnel::amplitudes_and_power(n1, n2, cos);
            *out = Some(amplitudes);
            power
        }
    }

    let film = Arc::new(CountedFilm::default());
    let mut surface = row(
        Conic::sphere(40.0).unwrap(),
        Refractive { branching: true },
        glass(1.52),
        4.0,
    );
    surface.surface.coating = Some(film.clone());
    let system = resolve(air(), [surface, flat(PassThrough, glass(1.52), 0.0)]);
    let rays = [-0.5, 0.1, 0.25, 0.75, 1.0].map(|x| ray(x, 0.3, -5.0, Vec3::z()));
    let program = PacketProgram::compile(&system, NM).unwrap();
    let mut out = Vec::new();
    program
        .trace_polarized(&rays, &JonesVector::linear_45(), &mut out)
        .unwrap();
    assert_eq!(out.len(), rays.len());
    assert_eq!(film.0.load(Ordering::Relaxed), rays.len());
    compare_polarized(&system, &rays);
}

#[derive(Debug)]
struct PartialProfile;

impl Geometry for PartialProfile {
    fn sag(&self, x: f64, y: f64) -> Option<f64> {
        Some(x * x + y * y)
    }
    fn sag_gradient(&self, x: f64, y: f64) -> Option<(f64, f64)> {
        Some((2.0 * x, 2.0 * y))
    }
    fn intersect(&self, ray: &Ray, t: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        Conic::plane().intersect(ray, t, aperture)
    }
    fn paraxial_curvature(&self) -> f64 {
        2.0
    }
    fn radial_profile(&self) -> Option<RadialProfile<'_>> {
        Some(RadialProfile::Conic(Conic::plane()))
    }
}

#[test]
fn refuses_unsupported_prescriptions_and_incomplete_description() {
    let shapes: [Arc<dyn Geometry>; 7] = [
        Arc::new(ForbesQbfs::from_curvature(0.05, 5.0, vec![0.02]).unwrap()),
        Arc::new(ForbesQcon::from_curvature(0.05, 0.0, 5.0, vec![0.02]).unwrap()),
        Arc::new(Zernike::from_curvature(0.05, 0.0, 5.0, vec![(3, 0.01)]).unwrap()),
        Arc::new(XyPolynomial::from_curvature(0.05, 0.0, vec![]).unwrap()),
        Arc::new(Biconic::from_curvature(0.05, 0.0, 0.06, 0.0).unwrap()),
        Arc::new(Toroidal::from_radii(25.0, 35.0, 0.0).unwrap()),
        Arc::new(PartialProfile),
    ];
    let rays = [-0.5, 0.0, 0.5, 1.0, 1.1].map(|x| ray(x, 0.0, -5.0, Vec3::z()));
    for shape in shapes {
        let row = SeqSurface::new(Surface::new(shape, Arc::new(PassThrough)), air(), 0.0);
        let system = resolve(air(), [row]);
        assert!(PacketProgram::compile(&system, NM).is_none());
        compare_polarized(&system, &rays);
    }
    assert!(
        PacketProgram::compile(
            &resolve(
                air(),
                [flat(
                    Diffractive::ideal(Arc::new(LinearGrating::along_x(0.001)), Side::Transmit, 1),
                    air(),
                    0.0
                ),]
            ),
            NM
        )
        .is_none()
    );
    assert!(
        PacketProgram::compile(
            &resolve(
                air(),
                [flat(
                    ThinLens {
                        focal_length_mm: 100.0
                    },
                    air(),
                    0.0
                ),]
            ),
            NM
        )
        .is_none()
    );
    let complex = Arc::new(Constant {
        name: "complex".into(),
        index: Index::new(1.5, 0.01),
    });
    assert!(
        PacketProgram::compile(
            &resolve(air(), [flat(Refractive::default(), complex, 0.0),]),
            NM
        )
        .is_none()
    );
}

fn time(repeat: usize, mut run: impl FnMut(bool)) -> (f64, f64) {
    let mut best = [f64::INFINITY; 2];
    for pass in 0..8 {
        for i in [pass % 2, (pass + 1) % 2] {
            let start = Instant::now();
            for _ in 0..repeat {
                run(i == 0);
            }
            best[i] = best[i].min(start.elapsed().as_secs_f64() / repeat as f64);
        }
    }
    (best[0], best[1])
}

#[ignore = "release timing on a quiet machine"]
#[test]
fn packet_release_cost() {
    let system = cooke();
    let field = Field::angle_y(8.0);
    let rays = launch(&system, field, PupilPattern::hexapolar(15));
    let mut out = Vec::new();
    let bundle = |force_scalar, out: &mut Vec<_>| {
        trace_bundle(
            black_box(&system),
            black_box(&rays),
            BundleOptions {
                force_scalar,
                reference: None,
            },
            out,
        )
        .unwrap();
        black_box(out);
    };
    let (scalar, packet) = time(100, |force| bundle(force, &mut out));
    println!(
        "Cooke bundle: {:.0} scalar rays/s, {:.0} packet rays/s, {:.2}x",
        721.0 / scalar,
        721.0 / packet,
        scalar / packet
    );

    let launcher = Launcher::new(&system, NM)
        .unwrap()
        .with_pupil_radius(5.0)
        .with_mode(AimingMode::Paraxial);
    let scalar_launcher = launcher.clone().with_scalar_bundles(true);
    for threads in [1, 8] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let pupil = |launcher| {
            pool.install(|| black_box(PupilFunction::compute(launcher, field, 64).unwrap()))
        };
        let select = |force| if force { &scalar_launcher } else { &launcher };
        let (scalar, packet) = time(20, |force| {
            pupil(select(force));
        });
        println!(
            "MTF pupil ({threads} threads): {:.3} ms scalar ({:.0} rays/s), {:.3} ms packet ({:.0} rays/s), {:.2}x",
            scalar * 1e3,
            4096.0 / scalar,
            packet * 1e3,
            4096.0 / packet,
            scalar / packet
        );
        let analyses = |launcher| {
            pool.install(|| {
                black_box(SeidelSums::compute_with_pupil(&system, 8.0, NM, 5.0).unwrap());
                let wave =
                    Wavefront::compute_with(launcher, field, PupilPattern::hexapolar(15)).unwrap();
                black_box(ZernikeFit::compute(&wave, ZernikeOrdering::Fringe, 37).unwrap());
            })
        };
        let (scalar, packet) = time(30, |force| analyses(select(force)));
        println!(
            "Seidel + OPD(721) + Zernike ({threads} threads): {:.3} ms scalar ({:.0} rays/s), {:.3} ms packet ({:.0} rays/s), {:.2}x",
            scalar * 1e3,
            721.0 / scalar,
            packet * 1e3,
            721.0 / packet,
            scalar / packet
        );
    }

    let forbes = resolve(
        air(),
        [
            row(
                ForbesQbfs::from_curvature(0.05, 5.0, vec![0.02]).unwrap(),
                Refractive::default(),
                glass(1.5),
                5.0,
            ),
            flat(PassThrough, glass(1.5), 0.0),
        ],
    );
    let rays: Vec<_> = PupilPattern::hexapolar(15)
        .points()
        .into_iter()
        .map(|p| ray(4.0 * p.px, 4.0 * p.py, -5.0, Vec3::z()))
        .collect();
    let (scalar, auto) = time(80, |force_scalar| {
        trace_bundle(
            black_box(&forbes),
            black_box(&rays),
            BundleOptions {
                force_scalar,
                reference: None,
            },
            &mut out,
        )
        .unwrap();
        black_box(&out);
    });
    println!(
        "Forbes refusal: {:.0} scalar rays/s, {:.0} automatic rays/s, {:.2}x",
        721.0 / scalar,
        721.0 / auto,
        scalar / auto
    );
}

#[ignore = "release timing on a quiet machine"]
#[test]
fn polarized_packet_release_cost() {
    use taffeta_core::coating::FresnelCoating;
    use taffeta_seq::{trace_polarized, trace_polarized_bundle, trace_polarized_field_bundle};

    let catalogue = common::catalogue();
    let bare = taffeta_seq::presets::cooke_triplet_50mm(&catalogue)
        .unwrap()
        .with_image_plane(43.5928, Some(20.0))
        .unwrap();
    let mut fresnel = bare.clone();
    for row in &mut fresnel.surfaces {
        row.surface.coating = Some(Arc::new(FresnelCoating));
    }
    let mut coated = bare.clone();
    let film = glass(1.38);
    let stack = LayerStack::quarter_wave_ar(NM, film.as_ref());
    coated.surfaces[0].surface.coating = Some(Arc::new(NavetteCoating::new(
        stack,
        MaterialRegistry::new().with(film),
    )));
    let state = JonesVector::linear_45();
    let rounds = 200;
    for (name, system) in [
        ("explicit Fresnel Cooke", fresnel),
        ("bare Cooke", bare),
        ("Cooke with navette entrance", coated),
    ] {
        let system = system.resolve().unwrap();
        let rays = launch(&system, Field::on_axis(), PupilPattern::hexapolar(6));
        let mut scalar = Vec::new();
        let mut polarized = Vec::new();
        let mut fields = Vec::new();
        let mut best = [f64::INFINITY; 5];
        for pass in 0..8 {
            for offset in 0..5 {
                let mode = (pass + offset) % 5;
                let start = Instant::now();
                for _ in 0..rounds {
                    match mode {
                        0 => {
                            trace_bundle(
                                &system,
                                black_box(&rays),
                                BundleOptions::default(),
                                &mut scalar,
                            )
                            .unwrap();
                            black_box(scalar.iter().map(|r| r.summary.throughput).sum::<f64>());
                        }
                        1 => {
                            trace_polarized_field_bundle(
                                &system,
                                black_box(&rays),
                                &state,
                                false,
                                &mut fields,
                            )
                            .unwrap();
                            black_box(fields.iter().map(|r| r.power()).sum::<f64>());
                        }
                        3 | 4 => {
                            trace_polarized_bundle(
                                &system,
                                black_box(&rays),
                                &state,
                                false,
                                &mut polarized,
                            )
                            .unwrap();
                            if mode == 4 {
                                for ray in &polarized {
                                    black_box(ray.prt());
                                }
                            }
                            black_box(polarized.iter().map(|r| r.power()).sum::<f64>());
                        }
                        _ => {
                            let power = rays.iter().map(|r| {
                                trace_polarized(&system, black_box(r), &state)
                                    .unwrap()
                                    .power()
                            });
                            black_box(power.sum::<f64>());
                        }
                    }
                }
                best[mode] = best[mode].min(start.elapsed().as_secs_f64());
            }
        }
        let total = (rounds * rays.len()) as f64;
        println!("{name}, {} rays per round", rays.len());
        for (stage, duration) in [
            "packet scalar",
            "packet field only",
            "scalar polarized",
            "packet with operator",
            "packet polarized + PRT",
        ]
        .into_iter()
        .zip(best)
        {
            println!(
                "  {stage:>22} {:>8.3} ms  {:>10.0} rays/s",
                duration * 1e3,
                total / duration
            );
        }
        println!(
            "  field / packet scalar {:.2}x, operator / packet scalar {:.2}x, PRT / packet scalar {:.2}x, field / scalar pol {:.2}x",
            best[1] / best[0],
            best[3] / best[0],
            best[4] / best[0],
            best[1] / best[2]
        );
    }
}
