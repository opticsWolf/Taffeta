// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The ledgers, bit for bit.
//!
//! The tracer keeps its pending stack in reused buffers and carries a
//! recorded path as a link into an arena rather than as a heap vector per
//! child; none of that may move a single bit of a trace. Each fixture below
//! folds every ray's five ledger buckets — and, for the polarized run, its
//! field, its accumulated matrix, its Stokes parameters and its detector hits
//! — into a digest, and the digest is the one the pre-rewrite tracer produced
//! (commit `0963484`, recorded with the `wg-alloc` counter used for §9 of the
//! milestone report).
//!
//! A digest is a fingerprint, not a proof: it fails loudly if an energy, a
//! field or a matrix entry changes, and it says nothing about which one did.
//! That is the trade the exactness of the hot loop is worth here.
//!
//! Other platforms round `sin` and `cos` differently, so there the weighted sums
//! of the same numbers are compared instead (`support/fingerprint.rs`).

mod support;

use std::sync::Arc;

use support::fingerprint::Fingerprint;
use support::{LAMBDA_NM, air, n_glass, table};

use taffeta_core::geometry::Conic;
use taffeta_core::interaction::Absorbing;
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Aperture, Frame, Ray, Surface, Vec3};
use taffeta_waveguide::{
    CascadeBuilder, EdgeWalls, MirrorSpec, PupilGrid, Rng, Scene, SceneSurface, SlabBuilder, TraceConfig, Tracer,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// The fingerprint of the ledgers, one word per bucket, in ray order.
fn digest(results: &[taffeta_waveguide::TraceResult]) -> (Fingerprint<5>, u64) {
    let mut acc = Fingerprint::new();
    let mut interactions = 0;
    for result in results {
        let buckets = [
            result.delivered,
            result.absorbed,
            result.edge,
            result.escaped,
            result.cutoff,
        ];
        for (word, value) in buckets.into_iter().enumerate() {
            acc.mix(word, value);
        }
        interactions += u64::from(result.interactions);
    }
    (acc, interactions)
}

fn expansion_batch() -> core::result::Result<Vec<Ray>, Box<dyn std::error::Error>> {
    let source = support::expansion_source()?.with_pupil(PupilGrid::square(1.0, 1.0, 8, 8)?)?;
    Ok(source.rays()?.iter().map(|r| r.ray).collect())
}

/// The uncoated slab of `tests/fresnel_slab.rs`, trimmed to 2 000 rays.
fn sub_critical_batch() -> core::result::Result<(taffeta_waveguide::Plate, Vec<Ray>), Box<dyn std::error::Error>> {
    let plate = SlabBuilder::new(n_glass(1.5), air(), 1.0)?
        .size(20.0, 20.0)?
        .walls(EdgeWalls::open())
        .build()?;
    let n = 2000_usize;
    let rays = (0..n)
        .map(|i| {
            let t = (5.0 + 30.0 * (i as f64) / (n as f64)).to_radians();
            let phi = (i as f64) * 2.399_963;
            Ray::new(
                Vec3::new(0.0, 0.0, 0.5),
                Vec3::new(t.sin() * phi.cos(), t.sin() * phi.sin(), t.cos()),
                LAMBDA_NM,
                1.0,
            )
        })
        .collect::<Result<_, _>>()?;
    Ok((plate, rays))
}

/// The 40-mirror cascade of `tests/broad_phase.rs`.
fn cascade_batch() -> core::result::Result<(Scene, Vec<Ray>), Box<dyn std::error::Error>> {
    let splitter: Arc<dyn taffeta_core::Coating> = Arc::new(taffeta_core::coating::IdealCoating::splitter(0.25));
    let mirrors = 40_usize;
    let mut builder = CascadeBuilder::new(n_glass(1.5), air(), 4.0 * mirrors as f64 + 10.0)?
        .size(20.0, 20.0)?
        .coat_faces(Arc::new(taffeta_core::coating::IdealCoating::splitter(0.0)));
    for k in 0..mirrors {
        builder = builder.mirror(MirrorSpec::new(
            Vec3::new(0.0, 0.0, 2.0 + 4.0 * k as f64),
            2.0,
            8.0,
            (0.0, 45.0, 0.0),
            splitter.clone(),
        )?);
    }
    let mut cascade = builder.build()?;
    cascade.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::from_tilts_deg(Vec3::new(-50.0, 0.0, 0.0), 0.0, 90.0, 0.0)?)
                .with_aperture(Aperture::rectangular(40.0, 40.0)),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );
    let mut rng = Rng::new(21);
    let mut rays = Vec::with_capacity(2000);
    for _ in 0..2000 {
        let x = (rng.next_f64() * 2.0 - 1.0) * 1.8;
        let y = (rng.next_f64() * 2.0 - 1.0) * 7.0;
        rays.push(Ray::new(Vec3::new(x, y, 0.5), Vec3::z(), LAMBDA_NM, 1.0)?);
    }
    Ok((cascade.scene, rays))
}

/// The light pipe of `tests/light_pipe.rs`: grazing rays that bounce along a
/// 20.5 mm plate and leave through the end.
fn pipe_batch() -> core::result::Result<(taffeta_waveguide::Plate, Vec<Ray>), Box<dyn std::error::Error>> {
    let mut plate = SlabBuilder::new(n_glass(1.5), air(), support::THICKNESS)?
        .size(20.5, 5.0)?
        .walls(EdgeWalls::open())
        .build()?;
    plate.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::from_tilts_deg(Vec3::new(20.5, 0.0, 0.0), 0.0, 90.0, 0.0)?)
                .with_aperture(Aperture::rectangular(20.0, 5.0)),
            air(),
            air(),
        )
        .detector()
        .named("end"),
    );
    let mut rays = Vec::with_capacity(200);
    for i in 0..200 {
        let angle = (20.0 + 20.0 * f64::from(i) / 200.0).to_radians();
        rays.push(Ray::new(
            Vec3::new(-20.5, 0.0, support::THICKNESS / 2.0),
            Vec3::new(angle.cos(), 0.0, angle.sin()),
            LAMBDA_NM,
            1.0,
        )?);
    }
    Ok((plate, rays))
}

#[test]
fn the_scalar_ledgers_are_bit_identical_to_the_recorded_ones() -> TestResult {
    let config = TraceConfig::deterministic();

    let (plate, _) = support::expansion_plate(table(vec![(-1, 0.3)]))?;
    let rays = expansion_batch()?;
    let (acc, interactions) = digest(&Tracer::new(&plate.scene, &config).trace(&rays)?);
    assert_eq!(interactions, 776, "expansion interactions");
    acc.check(
        [
            0xdeb6_1d39_94a3_9625,
            0x18f2_3f3a_46fd_0825,
            0xb9b2_3f3a_46fd_0825,
            0x7ba9_d3d8_68cf_c5a5,
            0xc1be_5783_7e28_8f85,
        ],
        [
            0.379691879303961,
            2.7736719743811903e-17,
            0.0,
            0.6196287663116986,
            6.030181874403566e-12,
        ],
        "expansion ledger",
    );

    let (rimmed, _) = support::expansion_plate_with_rim(table(vec![(-1, 0.3)]), EdgeWalls::absorbing())?;
    let (acc, interactions) = digest(&Tracer::new(&rimmed.scene, &config).trace(&rays)?);
    assert_eq!(interactions, 808, "rimmed expansion interactions");
    acc.check(
        [
            0xdeb6_1d39_94a3_9625,
            0x18f2_3f3a_46fd_0825,
            0x7d16_3698_89bd_fe25,
            0x7c34_d22d_5bfd_0ba5,
            0xc1be_5783_7e28_8f85,
        ],
        [
            0.379691879303961,
            2.7736719743811903e-17,
            0.11996844350688377,
            0.49966032280481476,
            6.030181874403566e-12,
        ],
        "rimmed expansion ledger",
    );

    let (plate, rays) = sub_critical_batch()?;
    let (acc, interactions) = digest(&Tracer::new(&plate.scene, &config).trace(&rays)?);
    assert_eq!(interactions, 18_840, "fresnel slab interactions");
    acc.check(
        [
            0x79b4_da79_586c_df65,
            0x5c23_e7b8_03c8_bf65,
            0x79b4_da79_586c_df65,
            0x747c_a471_f1b6_7a40,
            0x3eef_3c80_a026_417e,
        ],
        [
            0.0,
            1.3181934981928175e-13,
            0.0,
            1999.943511039211,
            6.998016612391317e-10,
        ],
        "fresnel slab ledger",
    );

    let (scene, rays) = cascade_batch()?;
    let (acc, interactions) = digest(&Tracer::new(&scene, &config).trace(&rays)?);
    assert_eq!(interactions, 80_050, "cascade interactions");
    acc.check(
        [
            0xf13a_72ab_586c_df65,
            0x79b4_da79_586c_df65,
            0x79b4_da79_586c_df65,
            0x2536_d899_586c_df65,
            0x79b4_da79_586c_df65,
        ],
        [1472.7492889175917, 0.0, 0.0, 527.1942221223208, 0.0],
        "cascade ledger",
    );

    let (plate, rays) = pipe_batch()?;
    let (acc, interactions) = digest(&Tracer::new(&plate.scene, &config).trace(&rays)?);
    assert_eq!(interactions, 4988, "light pipe interactions");
    acc.check(
        [
            0xec42_7190_f725_c8c5,
            0x3702_7190_f725_c8c5,
            0x3702_7190_f725_c8c5,
            0x3702_7190_f725_c8c5,
            0x3702_7190_f725_c8c5,
        ],
        [199.87637612290857, 0.0, 0.0, 0.0, 0.0],
        "light pipe ledger",
    );
    Ok(())
}

#[test]
fn the_polarized_trace_is_bit_identical_to_the_recorded_one() -> TestResult {
    let (plate, _) = support::expansion_plate(table(vec![(-1, 0.3)]))?;
    let rays = expansion_batch()?;
    let config = TraceConfig::deterministic();
    let state = JonesVector::orthogonal_pair()[0];
    let results = Tracer::new(&plate.scene, &config).trace_polarized(&rays, &state)?;

    // Five words: the Stokes parameters of every detector hit, the hits' own
    // energies and points plus the readout pair, the accumulated 3×3 operators,
    // the resolved fields, and the ledger buckets plus the resolved powers.
    //
    // One word moved when the readout pair became the one carried along the beam
    // (`BeamFrame`) instead of the last hit's own: word 1, the only one the pair
    // enters (`PolarizedTraceResult::basis`, folded in as `ŝ.x` and `p̂.y`). It
    // was `0x075b_631b_7881_30e5`; the other four words, the detector hit
    // energies and points in word 1 included, are unchanged — with the per-hit
    // pair restored in the tracer this test passes against the old value, which
    // is what says so. The physics is bit-identical; the pair the matrix is read
    // back in is not, and that is the point of the change.
    //
    // All five words moved at 2026-12-11 (E2), and the interaction count did
    // not: the amplitudes behind a grating's order are the order's efficiency,
    // not the Fresnel reflectivity of the face it rides. A regional face
    // answered [`InteractionKind::Composite`] for the whole face, so the guided
    // order 0 of the expansion plate's out-coupler was given coherent Fresnel
    // amplitudes — `|r| = 1` through the total internal reflection it rides —
    // instead of its `1 − η` weight, and the polarized ledger booked 35 % more
    // energy than it started with at `η = 0.3`. `Interaction::kind_at` gives the
    // tracer the kind of the region the hit fell in; the ledger now closes on
    // that fixture to 1e-15, and this is the trace it produces instead.
    //
    // All five words moved again in the Phase F review (2026-12-11), and the
    // interaction count did not: a diffraction order that leaves the hit's
    // plane of incidence — every order at normal incidence, where `ŝ` is only a
    // fallback axis — was given an operator in the hit's own pair, so `ŝ` was not
    // transverse to the child and the next hit's projection dropped up to 60 %
    // of the field as `absorbed`. Such a branch is now written in the plane the
    // light turns in (`turning_pair` in the tracer), and
    // `both_states_deliver_the_scalar_ledger_on_the_expansion_plate` pins the
    // result per ray.
    let mut acc = Fingerprint::<5>::new();
    let mut interactions = 0;
    for result in &results {
        let buckets = [
            result.trace.delivered,
            result.trace.absorbed,
            result.trace.edge,
            result.trace.escaped,
            result.trace.cutoff,
        ];
        for (word, value) in buckets.into_iter().enumerate() {
            acc.mix(word, value);
        }
        interactions += u64::from(result.trace.interactions);
        acc.mix(4, result.power());
        for value in &result.field {
            acc.mix(3, value.re);
            acc.mix(3, value.im);
        }
        for i in 0..3 {
            for j in 0..3 {
                acc.mix(2, result.prt[(i, j)].re);
                acc.mix(2, result.prt[(i, j)].im);
            }
        }
        for hit in &result.trace.detector_hits {
            acc.mix(1, hit.energy);
            acc.mix(1, hit.point.x);
            if let Some(stokes) = hit.stokes {
                for word in [stokes.s0, stokes.s1, stokes.s2, stokes.s3] {
                    acc.mix(0, word);
                }
            }
        }
        if let Some((s_hat, p_hat)) = result.basis {
            acc.mix(1, s_hat.x);
            acc.mix(1, p_hat.y);
        }
    }
    assert_eq!(interactions, 776, "polarized expansion interactions");
    acc.check(
        [
            0x9cc3_b792_af2d_f6e5,
            0xab04_664d_81b0_f985,
            0xbdbe_6b50_1d54_b855,
            0xb2cd_ace0_53ef_7e25,
            0xcfe2_8ad4_f15f_80e5,
        ],
        [
            1.2409171931054,
            810.0756134381115,
            69.09761132444551,
            3.5839743895314498,
            0.5372393807982861,
        ],
        "polarized expansion: fields, operators, Stokes and ledger",
    );
    Ok(())
}

#[test]
fn both_states_deliver_the_scalar_ledger_on_the_expansion_plate() -> TestResult {
    // The expansion plate has gratings (a power split with no polarization
    // model) and bare faces met only by total internal reflection (`|r| = 1` on
    // both channels), so nothing on it can tell s from p apart in power: every
    // ray, in either state, books exactly the scalar ledger. The in-coupler is
    // met at normal incidence, where the hit's `ŝ` is a fallback axis along the
    // grating vector — the case that once lost 60 % of one state as `absorbed`.
    let (plate, _) = support::expansion_plate(table(vec![(-1, 0.3)]))?;
    let rays = expansion_batch()?;
    let config = TraceConfig::deterministic();
    let tracer = Tracer::new(&plate.scene, &config);
    let scalar = tracer.trace(&rays)?;
    for state in JonesVector::orthogonal_pair() {
        let polarized = tracer.trace_polarized(&rays, &state)?;
        for (s, p) in scalar.iter().zip(&polarized) {
            let p = &p.trace;
            for (name, a, b) in [
                ("delivered", s.delivered, p.delivered),
                ("absorbed", s.absorbed, p.absorbed),
                ("escaped", s.escaped, p.escaped),
                ("edge", s.edge, p.edge),
                ("cutoff", s.cutoff, p.cutoff),
            ] {
                assert!((a - b).abs() < 1e-12, "{name}: scalar {a} against polarized {b}");
            }
        }
    }
    Ok(())
}

/// The one thing a digest cannot say: that a path was recorded at all.
///
/// Recording reads the same arena the tracer now links into, so the steps of a
/// recorded path are checked against the surfaces the ray really met.
#[test]
fn recorded_paths_survive_the_arena() -> TestResult {
    let (plate, _) = support::expansion_plate(table(vec![(-1, 0.3)]))?;
    let rays = expansion_batch()?;
    let config = TraceConfig::deterministic().recording(8);
    let results = Tracer::new(&plate.scene, &config).trace(&rays)?;
    let recorded: usize = results.iter().map(|r| r.paths.len()).sum();
    assert!(recorded > 0, "nothing was recorded");
    for result in &results {
        assert!(result.paths.len() <= 8, "more paths than the limit asked for");
        for path in &result.paths {
            assert!(!path.is_empty(), "a recorded path has its steps");
            assert!(path.surface_ids().all(|id| id < plate.scene.len()));
            assert!(path.final_energy() > 0.0, "a recorded path carries energy");
            // The scalar trace records no fields.
            assert_eq!(path.polarized_steps(), 0);
        }
    }
    Ok(())
}
