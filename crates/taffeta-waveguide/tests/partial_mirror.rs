//! Cascaded partial-mirror waveguides: `N` tilted embedded splitter plates.
//!
//! Two checks, one per coating family. With lossless [`IdealCoating`] mirrors
//! whose reflectances are the inverse geometric series, every out-coupled
//! beam must carry exactly `1/N` and the ledger must be exact. With real
//! [`NavetteCoating`] partial mirrors the design point is approximate and the
//! stack absorbs a little, so the requirement is only that the ledger still
//! closes with the absorption in it — which is the property an absorbing
//! coating must not be allowed to break.

mod support;

use std::sync::Arc;

use support::{air, n_glass, LAMBDA_NM};

use taffeta_coatings::{LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_core::material::Constant;
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::Absorbing;
use taffeta_core::{Aperture, Coating, Frame, Material, Ray, Surface, Vec3};
use taffeta_waveguide::{
    equal_output_reflectances, Cascade, CascadeBuilder, Error, MirrorSpec, SceneSurface, TraceConfig, Tracer,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// Plate thickness of the fixture, mm.
const THICKNESS: f64 = 20.0;
/// Where the first mirror sits and the spacing between them, mm.
const FIRST_MIRROR_Z: f64 = 2.0;
const MIRROR_PITCH_Z: f64 = 4.0;
/// Half-width of a mirror across the reflected beam, mm.
///
/// The mirrors are parallel 45° plates, so the beam one of them reflects
/// crosses the plane of its neighbour `p` mm further on at a local x of
/// `√2·p`. Keeping the strip narrower than that is what stops the cascade
/// from becoming a resonant cavity, which is exactly what a real staggered
/// row of plates achieves by geometry.
const MIRROR_HALF_WIDTH: f64 = 2.0;
/// Half-height of a mirror along y, mm.
const MIRROR_HALF_HEIGHT: f64 = 8.0;
/// Distance of the collection plane along −x, mm.
const DETECTOR_X: f64 = -50.0;

/// A cascade of `n` aligned 45° mirrors staggered along the beam.
///
/// The beam enters the bottom face straight down +z, passes through every
/// mirror in turn (the transmitted order is undeviated because both sides are
/// the plate material) and each mirror reflects its share to −x.
fn cascade(coatings: Vec<Arc<dyn Coating>>) -> core::result::Result<(Cascade, usize), Error> {
    // Ideal AR faces: these tests are about the mirrors' design, so the bare
    // faces' Fresnel reflections are switched off explicitly.
    let mut builder = CascadeBuilder::new(n_glass(1.5), air(), THICKNESS)?
        .size(20.0, 20.0)?
        .coat_faces(Arc::new(taffeta_core::coating::IdealCoating::splitter(0.0)));
    for (k, coating) in coatings.into_iter().enumerate() {
        let z = FIRST_MIRROR_Z + MIRROR_PITCH_Z * k as f64;
        builder = builder.mirror(MirrorSpec::new(
            Vec3::new(0.0, 0.0, z),
            MIRROR_HALF_WIDTH,
            MIRROR_HALF_HEIGHT,
            (0.0, 45.0, 0.0),
            coating,
        )?);
    }
    let mut cascade = builder.build()?;
    let detector = cascade.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                // Local +z along global +x: a plane facing the reflected beams.
                .with_frame(Frame::from_tilts_deg(Vec3::new(DETECTOR_X, 0.0, 0.0), 0.0, 90.0, 0.0)?)
                .with_aperture(Aperture::rectangular(40.0, 40.0)),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );
    Ok((cascade, detector))
}

fn entrance_ray() -> core::result::Result<Ray, taffeta_core::Error> {
    Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), LAMBDA_NM, 1.0)
}

/// `(R, T)` of a mirror at normal incidence inside the plate.
fn mirror_split(coating: &dyn Coating) -> (f64, f64) {
    let n = taffeta_core::fresnel::Index::new(1.5, 0.0);
    let power = coating.response(1.0, LAMBDA_NM, n, n, true);
    (power.r(), power.t())
}

#[test]
fn ideal_mirrors_designed_for_equal_output_deliver_one_over_n_each() -> TestResult {
    let n = 4;
    let reflectances = equal_output_reflectances(n);
    let coatings: Vec<Arc<dyn Coating>> = reflectances
        .iter()
        .map(|r| Arc::new(taffeta_core::coating::IdealCoating::splitter(*r)) as Arc<dyn Coating>)
        .collect();
    let (cascade, _detector) = cascade(coatings)?;
    let ray = entrance_ray()?;
    let config = TraceConfig::deterministic();
    let traced = Tracer::new(&cascade.scene, &config).trace_one(&ray, 1)?;

    assert_eq!(traced.detector_hits.len(), n);
    for hit in &traced.detector_hits {
        assert!((hit.energy - 1.0 / n as f64).abs() < 1e-12, "beam energy {}", hit.energy);
    }
    assert!((traced.delivered - 1.0).abs() < 1e-12, "delivered {}", traced.delivered);
    assert!(traced.absorbed.abs() < 1e-15, "IdealCoating absorbs nothing");
    assert!(traced.escaped.abs() < 1e-15, "the last mirror reflects all of it");
    assert!(traced.closes(1e-12), "ledger: {traced:?}");
    Ok(())
}

#[test]
fn a_flat_cascade_decays_geometrically() -> TestResult {
    let n = 4;
    let r = 0.3;
    let coatings: Vec<Arc<dyn Coating>> = (0..n)
        .map(|_| Arc::new(taffeta_core::coating::IdealCoating::splitter(r)) as Arc<dyn Coating>)
        .collect();
    let (cascade, _) = cascade(coatings)?;
    let ray = entrance_ray()?;
    let config = TraceConfig::deterministic();
    let traced = Tracer::new(&cascade.scene, &config).trace_one(&ray, 1)?;
    let expected = support::geometric_total(r, n);
    assert!((traced.delivered - expected).abs() < 1e-12, "delivered {}", traced.delivered);
    // What the cascade leaves passes the last mirror and out of the top face.
    let leftover = (1.0 - r).powi(n.cast_signed() as i32);
    assert!((traced.escaped - leftover).abs() < 1e-12, "escaped {}", traced.escaped);
    assert!(traced.closes(1e-12));
    Ok(())
}

/// The same cascade, but with an absorbing low-index film: now each mirror's
/// `R + T < 1`, and the missing share must land in the absorbed bucket rather
/// than vanishing or being redistributed.
#[test]
fn a_lossy_mirror_cascade_puts_the_deficit_in_absorbed() -> TestResult {
    let n = 4;
    let tio2: Arc<dyn Material> = Arc::new(Constant::real("TiO2", 2.35));
    let sio2: Arc<dyn Material> = Arc::new(Constant {
        name: "SiO2_lossy".to_string(),
        index: taffeta_core::fresnel::Index::new(1.46, 0.03),
    });
    let registry = Arc::new(MaterialRegistry::new().with(tio2.clone()).with(sio2.clone()));
    let mut coatings: Vec<Arc<dyn Coating>> = Vec::new();
    for target in equal_output_reflectances(n) {
        let stack =
            LayerStack::partial_mirror(LAMBDA_NM, target, 1.5, 1.5, 0.0, tio2.as_ref(), sio2.as_ref());
        coatings.push(Arc::new(NavetteCoating::new(stack, registry.clone())));
    }
    let (cascade, _) = cascade(coatings.clone())?;
    let traced = Tracer::new(&cascade.scene, &TraceConfig::deterministic()).trace_one(&entrance_ray()?, 1)?;
    let lost: f64 = coatings
        .iter()
        .map(|c| {
            let (r, t) = mirror_split(c.as_ref());
            1.0 - r - t
        })
        .fold(0.0_f64, f64::max);
    assert!(lost > 1e-6, "the stack must actually absorb, loss {lost:.3e}");
    assert!(traced.absorbed > 0.0, "absorbed {}", traced.absorbed);
    assert!(traced.closes(1e-12), "ledger: {traced:?}");
    assert!((traced.delivered + traced.absorbed + traced.escaped - 1.0).abs() < 1e-12);
    Ok(())
}

#[test]
fn navette_partial_mirrors_close_the_ledger_with_absorption() -> TestResult {
    let n = 4;
    let tio2: Arc<dyn Material> = Arc::new(Constant::real("TiO2", 2.35));
    let sio2: Arc<dyn Material> = Arc::new(Constant::real("SiO2", 1.46));
    let registry = Arc::new(
        MaterialRegistry::new().with(tio2.clone()).with(sio2.clone()),
    );
    let reflectances = equal_output_reflectances(n);
    let mut coatings: Vec<Arc<dyn Coating>> = Vec::new();
    for target in &reflectances {
        let stack = LayerStack::partial_mirror(
            LAMBDA_NM,
            *target,
            1.5,
            1.5,
            0.0,
            tio2.as_ref(),
            sio2.as_ref(),
        );
        assert!(!stack.is_empty(), "target {target} produced no films");
        coatings.push(Arc::new(NavetteCoating::new(stack, registry.clone())));
    }
    let (cascade, _) = cascade(coatings.clone())?;
    let ray = entrance_ray()?;
    let config = TraceConfig::deterministic();
    let traced = Tracer::new(&cascade.scene, &config).trace_one(&ray, 1)?;

    // Every mirror's own split must satisfy R + T ≤ 1 at the design point.
    for (k, coating) in coatings.iter().enumerate() {
        let (r, t) = mirror_split(coating.as_ref());
        assert!(r + t <= 1.0 + 1e-9, "mirror {k}: R + T = {} exceeds unity", r + t);
        assert!(r + t > 0.9, "mirror {k}: R + T = {} is implausibly lossy", r + t);
    }
    assert_eq!(traced.detector_hits.len(), n, "every mirror reflects");
    // These oxide stacks are lossless at their design point, so absorption is
    // zero; what matters is that R + T = 1 never becomes R + T > 1 and that
    // the tracer does not invent the difference.
    assert!(traced.absorbed < 1e-12, "absorbed {}", traced.absorbed);
    // The ledger closes with the stacks' absorption in the absorbed bucket.
    assert!(traced.closes(1e-12), "ledger: {traced:?}");
    assert!(traced.absorbed >= 0.0);
    assert!(
        (traced.delivered + traced.absorbed + traced.escaped - 1.0).abs() < 1e-12
    );
    assert!(traced.delivered > 0.5, "delivered {}", traced.delivered);
    assert!(traced.absorbed < 0.5, "absorbed {}", traced.absorbed);
    Ok(())
}
