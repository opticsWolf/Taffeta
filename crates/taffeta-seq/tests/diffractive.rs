// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Diffractive surfaces: the phase kick is applied and the design order focuses
//! where it should.
//!
//! The collected OpticsLab loop intersected and refracted but never applied the
//! phase gradient, so a `Diffractive` profile behaved like a plain plate. Here
//! the primary branch is the design order of
//! [`taffeta_core::interaction::Diffractive`], and an order that cannot
//! propagate blocks the ray with [`taffeta_seq::BlockReason::Evanescent`].

mod common;

use std::sync::Arc;

use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Diffractive, TableEfficiency};
use taffeta_core::material::Vacuum;
use taffeta_core::phase::{LinearGrating, RadialPhase};
use taffeta_core::snell::Side;
use taffeta_core::types::{Ray, Vec3};
use taffeta_core::{Aperture, Surface};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::system::{SeqSurface, SequentialSystem};
use taffeta_seq::trace;

const DESIGN_NM: f64 = 550.0;

/// A flat diffractive lens of focal length `focal_mm` at `DESIGN_NM`, with a flat
/// image plane `focal_mm` behind it.
fn diffractive_lens(focal_mm: f64) -> SequentialSystem {
    let mut system = SequentialSystem::vacuum();
    let lens = Surface::new(
        Arc::new(Conic::plane()),
        Arc::new(Diffractive::ideal(
            Arc::new(RadialPhase::lens(focal_mm, DESIGN_NM)),
            Side::Transmit,
            1,
        )),
    )
    .with_aperture(Aperture::circular(10.0));
    system.push(SeqSurface::new(lens, Arc::new(Vacuum), focal_mm));
    system.push(SeqSurface::new(
        Surface::new(
            Arc::new(Conic::plane()),
            Arc::new(taffeta_core::interaction::PassThrough),
        ),
        Arc::new(Vacuum),
        0.0,
    ));
    system
}

#[test]
fn a_diffractive_lens_focuses_at_its_design_focal_length() {
    let focal = 100.0;
    let resolved = diffractive_lens(focal).resolve().expect("the lens resolves");
    let paraxial = ParaxialSystem::new(&resolved, DESIGN_NM).expect("the paraxial model builds");
    common::assert_close(
        paraxial.efl().expect("the lens focuses"),
        focal,
        1e-9,
        "diffractive paraxial EFL",
    );

    // Real rays at several heights converge on the axis at the design focal
    // length, and the trace reports the design order. The phase profile is
    // parabolic, so a ray leaves with sin θ = r/f and reaches the plane at
    // z = f at y = r − f·tan θ: the fitted (third-order) spherical aberration of
    // a kinoform. The analytic value is checked rather than hidden.
    for height in [1.0_f64, 4.0, 8.0] {
        let ray = Ray::new(Vec3::new(0.0, height, -5.0), Vec3::z(), DESIGN_NM, 1.0).expect("the ray");
        let result = trace::trace(&resolved, &ray).expect("the trace runs");
        assert!(result.blocked.is_none(), "{:?}", result.blocked);
        let lens = result.record(0).expect("the lens hit");
        assert_eq!(
            lens.kind,
            Some(taffeta_core::BranchKind::Diffracted {
                order: 1,
                side: Side::Transmit
            })
        );
        let image = result.record(1).expect("the image hit");
        let miss = image.local.y;
        let expected = height - focal * (height / focal).asin().tan();
        common::assert_close(miss, expected, 1e-12, "the kinoform's residual");
        assert!(miss.abs() < 0.1, "height {height} misses by {miss} mm");
    }
}

#[test]
fn a_diffractive_lens_is_chromatic_by_design() {
    // A kinoform lens has the same power for its design order but the phase kick
    // depends on λ, so a 10 % wavelength error defocuses it.
    let focal = 100.0;
    let resolved = diffractive_lens(focal).resolve().expect("the lens resolves");
    let height = 5.0;
    let ray_at = |nm: f64| Ray::new(Vec3::new(0.0, height, -5.0), Vec3::z(), nm, 1.0).expect("the ray");
    let on_design = trace::trace(&resolved, &ray_at(DESIGN_NM)).expect("the trace runs");
    let off_design = trace::trace(&resolved, &ray_at(DESIGN_NM * 1.1)).expect("the trace runs");
    let focus = |result: &trace::TraceResult| result.record(1).map(|r| r.local.x.hypot(r.local.y)).unwrap_or(f64::NAN);
    // The parabolic profile's own residual at this height is ~0.017 mm, so the
    // design wavelength "focuses" to well under 0.1 mm.
    assert!(
        focus(&on_design) < 0.1,
        "the design wavelength focuses: {}",
        focus(&on_design)
    );
    assert!(
        focus(&off_design) > 0.5,
        "a 10 % wavelength error must defocus, got {}",
        focus(&off_design)
    );
}

#[test]
fn an_evanescent_design_order_follows_an_order_that_does_propagate() {
    // 1 µm grating at 500 nm: order 3 needs n·sin θ = 1.5 and cannot exist in
    // vacuum, order 1 does. The design order's silence no longer blocks the
    // ray: the trace follows the first order that propagates, at its own
    // efficiency, and the design order's power is simply not delivered.
    let mut system = SequentialSystem::vacuum();
    let grating = Surface::new(
        Arc::new(Conic::plane()),
        Arc::new(Diffractive {
            phase: Arc::new(LinearGrating::along_x(1.0e-3)),
            side: Side::Transmit,
            design_order: 3,
            orders: vec![1],
            efficiency: Some(Arc::new(TableEfficiency { orders: vec![(1, 0.5)] })),
            guided_order0: false,
        }),
    )
    .with_aperture(Aperture::circular(10.0));
    system.push(SeqSurface::new(grating, Arc::new(Vacuum), 10.0));
    system.push(SeqSurface::new(
        Surface::new(
            Arc::new(Conic::plane()),
            Arc::new(taffeta_core::interaction::PassThrough),
        ),
        Arc::new(Vacuum),
        0.0,
    ));
    let resolved = system.resolve().expect("resolves");
    let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), 500.0, 1.0).expect("the ray");
    let result = trace::trace(&resolved, &ray).expect("the trace runs");
    assert!(result.blocked.is_none(), "{:?}", result.blocked);
    assert_eq!(
        result.record(0).expect("the grating hit").kind,
        Some(taffeta_core::BranchKind::Diffracted {
            order: 1,
            side: Side::Transmit
        })
    );
    common::assert_close(result.throughput, 0.5, 1e-12, "order 1 carries its own 50 %");
    let bent = result.record(0).expect("the grating hit").direction;
    common::assert_close(bent.x, 0.5, 1e-12, "sin θ of order 1");
}

#[test]
fn an_evanescent_order_blocks_the_ray_and_says_why() {
    // A grating with a period far shorter than the wavelength has no
    // propagating first order: the trace must report an evanescent order.
    let mut system = SequentialSystem::vacuum();
    let grating = Surface::new(
        Arc::new(Conic::plane()),
        Arc::new(Diffractive::ideal(
            Arc::new(LinearGrating::along_x(0.2e-3)),
            Side::Transmit,
            1,
        )),
    )
    .with_aperture(Aperture::circular(10.0));
    system.push(SeqSurface::new(grating, Arc::new(Vacuum), 10.0));
    system.push(SeqSurface::new(
        Surface::new(
            Arc::new(Conic::plane()),
            Arc::new(taffeta_core::interaction::PassThrough),
        ),
        Arc::new(Vacuum),
        0.0,
    ));
    let resolved = system.resolve().expect("resolves");
    let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), 550.0, 1.0).expect("the ray");
    let result = trace::trace(&resolved, &ray).expect("the trace runs");
    assert_eq!(
        result.blocked,
        Some(taffeta_seq::BlockReason::Evanescent { surface: 0 })
    );
    assert_eq!(result.records.len(), 1, "the hit itself is recorded");
    assert_eq!(result.records[0].kind, None, "no branch was produced");
}

#[test]
fn the_grating_equation_bends_each_order_by_the_right_angle() {
    // A 1 µm grating at 500 nm: order m bends by sin θ = m·λ/Λ = 0.5 → 30°.
    let grating = Arc::new(LinearGrating::along_x(1.0e-3));
    for order in [0_i32, 1] {
        let mut system = SequentialSystem::vacuum();
        let surface = Surface::new(
            Arc::new(Conic::plane()),
            Arc::new(Diffractive::ideal(
                Arc::clone(&grating) as Arc<dyn taffeta_core::PhaseProfile>,
                Side::Transmit,
                order,
            )),
        )
        .with_aperture(Aperture::circular(10.0));
        system.push(SeqSurface::new(surface, Arc::new(Vacuum), 10.0));
        system.push(SeqSurface::new(
            Surface::new(
                Arc::new(Conic::plane()),
                Arc::new(taffeta_core::interaction::PassThrough),
            ),
            Arc::new(Vacuum),
            0.0,
        ));
        let resolved = system.resolve().expect("resolves");
        let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), 500.0, 1.0).expect("the ray");
        let result = trace::trace(&resolved, &ray).expect("the trace runs");
        assert!(result.blocked.is_none(), "{:?}", result.blocked);
        let bent = result.record(0).expect("the grating hit").direction;
        let expected = (order as f64 * 0.5).asin();
        common::assert_close(bent.x, expected.sin(), 1e-12, "the diffraction angle");
        common::assert_close(bent.z, expected.cos(), 1e-12, "the forward direction");
    }
}

#[test]
fn a_skew_ray_on_a_grating_keeps_its_power_in_both_polarization_states() {
    // A grating along x met by a ray tilted in y: the order turns out of the
    // plane of incidence (conical diffraction), so the hit's own ŝ is not
    // transverse to it. The efficiency has no polarization model, so both states
    // must carry exactly the scalar throughput through the next surface, which
    // projects the field onto its own transverse pair.
    let grating = Arc::new(LinearGrating::along_x(2.0e-3));
    let efficiency = Arc::new(TableEfficiency {
        orders: vec![(0, 0.3), (1, 0.7)],
    });
    let mut system = SequentialSystem::vacuum();
    let surface = Surface::new(
        Arc::new(Conic::plane()),
        Arc::new(Diffractive {
            phase: grating,
            side: Side::Transmit,
            design_order: 1,
            orders: vec![0, 1],
            efficiency: Some(efficiency),
            guided_order0: false,
        }),
    )
    .with_aperture(Aperture::circular(10.0));
    system.push(SeqSurface::new(surface, Arc::new(Vacuum), 10.0));
    system.push(SeqSurface::new(
        Surface::new(
            Arc::new(Conic::plane()),
            Arc::new(taffeta_core::interaction::PassThrough),
        ),
        Arc::new(Vacuum),
        0.0,
    ));
    let resolved = system.resolve().expect("resolves");
    let direction = Vec3::new(0.0, 0.3, (1.0_f64 - 0.09).sqrt());
    let ray = Ray::new(Vec3::new(0.0, -1.5, -5.0), direction, 550.0, 1.0).expect("the ray");
    let scalar = trace::trace(&resolved, &ray).expect("the trace runs");
    let bent = scalar.record(0).expect("the grating hit").direction;
    assert!(
        bent.x.abs() > 0.1 && bent.y.abs() > 0.1,
        "the order must leave the plane of incidence: {bent:?}"
    );
    for state in taffeta_core::polarization::JonesVector::orthogonal_pair() {
        let polarized = taffeta_seq::polarized::trace_polarized(&resolved, &ray, &state).expect("the trace runs");
        common::assert_close(
            polarized.power() / polarized.power_in(),
            scalar.throughput,
            1e-12,
            "the polarized power against the scalar throughput",
        );
    }
}

#[test]
fn an_efficiency_table_splits_power_and_the_trace_follows_the_design_order() {
    let grating = Arc::new(LinearGrating::along_x(2.0e-3));
    let efficiency = Arc::new(TableEfficiency {
        orders: vec![(0, 0.3), (1, 0.7)],
    });
    let mut system = SequentialSystem::vacuum();
    let surface = Surface::new(
        Arc::new(Conic::plane()),
        Arc::new(Diffractive {
            phase: grating,
            side: Side::Transmit,
            design_order: 1,
            orders: vec![0, 1],
            efficiency: Some(efficiency),
            guided_order0: false,
        }),
    )
    .with_aperture(Aperture::circular(10.0));
    system.push(SeqSurface::new(surface, Arc::new(Vacuum), 10.0));
    system.push(SeqSurface::new(
        Surface::new(
            Arc::new(Conic::plane()),
            Arc::new(taffeta_core::interaction::PassThrough),
        ),
        Arc::new(Vacuum),
        0.0,
    ));
    let resolved = system.resolve().expect("resolves");
    let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), 550.0, 1.0).expect("the ray");
    let result = trace::trace(&resolved, &ray).expect("the trace runs");
    common::assert_close(result.throughput, 0.7, 1e-12, "the design order carries 70 %");
    assert_eq!(
        result.record(0).expect("the grating hit").kind,
        Some(taffeta_core::BranchKind::Diffracted {
            order: 1,
            side: Side::Transmit
        })
    );
}
