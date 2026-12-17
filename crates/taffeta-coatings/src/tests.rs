//! The tests: golden values, the reference-TMM cross-check, the fallback and
//! the cache.

use std::sync::Arc;
use std::time::Instant;

use navette::structure::providers::MaterialProvider;
use taffeta_core::coating::{Coating, FresnelCoating};
use taffeta_core::fresnel::{self, Index, Power};
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{BranchKind, Reflective};
use taffeta_core::material::{Constant, Material};
use taffeta_core::{Ray, Surface, Vec3};

use crate::oracle::{Film, film_power};
use crate::{CoatingError, CoatingLut, LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

fn re(n: f64) -> Index {
    Index::new(n, 0.0)
}

fn cplx(n: f64, k: f64) -> Index {
    Index::new(n, k)
}

fn tio2() -> Arc<Constant> {
    Arc::new(Constant::real("TiO2", 2.35))
}

fn sio2() -> Arc<Constant> {
    Arc::new(Constant::real("SiO2", 1.46))
}

fn mgf2() -> Arc<Constant> {
    Arc::new(Constant::real("MgF2", 1.38))
}

fn two_oxide_registry() -> MaterialRegistry {
    MaterialRegistry::new().with(tio2()).with(sio2())
}

fn cos_of_deg(deg: f64) -> f64 {
    deg.to_radians().cos()
}

/// The bare-interface split of the two media, which is the documented fallback.
fn fresnel_of(cos_i: f64, n1: Index, n2: Index) -> Power {
    fresnel::power(n1.re, n2, cos_i)
}

#[test]
fn coating_is_send_and_sync() {
    fn assert_send_sync<T: Send + Sync>() {}
    assert_send_sync::<NavetteCoating>();
    assert_send_sync::<MaterialRegistry>();
    assert_send_sync::<LayerStack>();
}

#[test]
fn empty_stack_matches_fresnel_coating() -> TestResult {
    let coating = NavetteCoating::new(LayerStack::empty(), MaterialRegistry::new());
    let fresh = FresnelCoating;
    for (n1, n2) in [(1.0, 1.52), (1.52, 1.0), (1.0, 1.78), (1.52, 1.52)] {
        for deg in [0.0, 15.0, 30.0, 40.0, 60.0, 75.0, 89.0] {
            let cos_i = cos_of_deg(deg);
            for front in [true, false] {
                let got = coating.response(cos_i, 550.0, re(n1), re(n2), front);
                let want = fresh.response(cos_i, 550.0, re(n1), re(n2), front);
                assert!(
                    (got.rs - want.rs).abs() < 1e-10
                        && (got.rp - want.rp).abs() < 1e-10
                        && (got.ts - want.ts).abs() < 1e-10
                        && (got.tp - want.tp).abs() < 1e-10,
                    "n1={n1} n2={n2} {deg} deg front={front}: {got:?} vs {want:?}"
                );
            }
        }
    }
    assert_eq!(coating.errors(), 0);
    Ok(())
}

#[test]
fn quarter_wave_mgf2_on_glass_is_1_26_percent() -> TestResult {
    let stack = LayerStack::quarter_wave_ar(550.0, mgf2().as_ref());
    let registry = MaterialRegistry::new().with(mgf2());
    let coating = NavetteCoating::new(stack, registry);
    let sample = coating.sample(1.0, 550.0, re(1.0), re(1.52), true)?;

    // ((n_s − n_f²)/(n_s + n_f²))², the single quarter-wave layer.
    let (n_s, n_f) = (1.52_f64, 1.38_f64);
    let analytic = ((n_s - n_f * n_f) / (n_s + n_f * n_f)).powi(2);
    assert!((analytic - 0.012_600).abs() < 1e-6, "analytic {analytic}");
    assert!((sample.rs - analytic).abs() < 1e-12, "rs {} vs {analytic}", sample.rs);
    assert!((sample.rp - analytic).abs() < 1e-12);
    assert!((sample.absorptance()).abs() < 1e-12);
    Ok(())
}

#[test]
fn bragg_mirror_of_ten_pairs_is_over_999() -> TestResult {
    let stack = LayerStack::bragg_mirror(550.0, tio2().as_ref(), sio2().as_ref(), 10);
    assert_eq!(stack.len(), 20);
    let coating = NavetteCoating::new(stack, two_oxide_registry());
    let sample = coating.sample(1.0, 550.0, re(1.0), re(1.52), true)?;
    assert!(sample.rs > 0.999, "rs = {}", sample.rs);
    assert!(sample.rp > 0.999, "rp = {}", sample.rp);
    // Off the design wavelength the mirror leaks, so the value is not a
    // constant imposed by the constructor.
    let off = coating.sample(1.0, 450.0, re(1.0), re(1.52), true)?;
    assert!(off.rs < sample.rs, "off-design {} vs design {}", off.rs, sample.rs);
    Ok(())
}

#[test]
fn lossless_stack_conserves_power() -> TestResult {
    let stack = LayerStack::new(vec![
        LayerSpec::new("TiO2", 60.0),
        LayerSpec::new("SiO2", 95.0),
        LayerSpec::new("TiO2", 30.0),
    ]);
    let coating = NavetteCoating::new(stack, two_oxide_registry());
    for deg in [0.0, 20.0, 45.0, 70.0] {
        for front in [true, false] {
            let p = coating.response(cos_of_deg(deg), 550.0, re(1.52), re(1.52), front);
            assert!((p.rs + p.ts - 1.0).abs() < 1e-12, "s at {deg}: {p:?}");
            assert!((p.rp + p.tp - 1.0).abs() < 1e-12, "p at {deg}: {p:?}");
        }
    }
    Ok(())
}

#[test]
fn absorbing_layer_loses_power() -> TestResult {
    let mut registry = two_oxide_registry();
    registry.insert(Arc::new(Constant {
        name: "absorber".to_string(),
        index: cplx(2.0, 0.5),
    }));
    let stack = LayerStack::new(vec![LayerSpec::new("TiO2", 60.0), LayerSpec::new("absorber", 100.0)]);
    let coating = NavetteCoating::new(stack, registry);
    for deg in [0.0, 30.0, 60.0] {
        let p = coating.response(cos_of_deg(deg), 550.0, re(1.0), re(1.52), true);
        assert!(p.rs + p.ts < 1.0 - 1e-3, "s at {deg} does not absorb: {p:?}");
        assert!(p.rp + p.tp < 1.0 - 1e-3, "p at {deg} does not absorb: {p:?}");
        assert!(p.rs + p.ts > 0.0 && p.rp + p.tp > 0.0);
    }
    Ok(())
}

#[test]
fn reversing_a_lossless_stack_keeps_r_but_an_absorbing_one_changes() -> TestResult {
    let mut registry = two_oxide_registry();
    registry.insert(Arc::new(Constant {
        name: "absorber".to_string(),
        index: cplx(2.0, 0.3),
    }));

    // Asymmetric but lossless: reciprocity says the two sides agree.
    let lossless = NavetteCoating::new(
        LayerStack::new(vec![
            LayerSpec::new("TiO2", 60.0),
            LayerSpec::new("SiO2", 95.0),
            LayerSpec::new("TiO2", 30.0),
        ]),
        registry.clone(),
    );
    let f = lossless.response(1.0, 550.0, re(1.52), re(1.52), true);
    let b = lossless.response(1.0, 550.0, re(1.52), re(1.52), false);
    assert!((f.rs - b.rs).abs() < 1e-12, "{} vs {}", f.rs, b.rs);
    assert!((f.rp - b.rp).abs() < 1e-12);

    // The same stack with the absorber outermost: which side it sits on now
    // matters, because the light is gone before it reaches the far side.
    let absorbing = NavetteCoating::new(
        LayerStack::new(vec![
            LayerSpec::new("absorber", 30.0),
            LayerSpec::new("SiO2", 95.0),
            LayerSpec::new("TiO2", 30.0),
        ]),
        registry,
    );
    let f = absorbing.response(1.0, 550.0, re(1.52), re(1.52), true);
    let b = absorbing.response(1.0, 550.0, re(1.52), re(1.52), false);
    assert!((f.rs - b.rs).abs() > 1e-3, "front {} back {}", f.rs, b.rs);
    Ok(())
}

#[test]
fn navette_matches_the_reference_tmm_at_three_angles() -> TestResult {
    // A five-layer stack with nothing special about it: four interfaces, one
    // resonance, both polarizations well inside a single quarter-wave lobe.
    let layers = vec![
        LayerSpec::new("TiO2", 60.0),
        LayerSpec::new("SiO2", 95.0),
        LayerSpec::new("TiO2", 70.0),
        LayerSpec::new("SiO2", 85.0),
        LayerSpec::new("TiO2", 110.0),
    ];
    let coating = NavetteCoating::new(LayerStack::new(layers.clone()), two_oxide_registry());
    let oracle_layers: Vec<Film> = layers
        .iter()
        .map(|l| Film {
            n: if l.material == "TiO2" { re(2.35) } else { re(1.46) },
            thickness_nm: l.thickness_nm,
        })
        .collect();

    let (n1, n2) = (1.0, 1.52);
    for deg in [0.0, 30.0, 60.0] {
        let cos_i = cos_of_deg(deg);
        let mine = coating.sample(cos_i, 550.0, re(n1), re(n2), true)?;
        let want = film_power(&oracle_layers, n1, re(n2), deg.to_radians(), 550.0);
        for (label, got, want) in [
            ("Rs", mine.rs, want.r_s),
            ("Rp", mine.rp, want.r_p),
            ("Ts", mine.ts, want.t_s),
            ("Tp", mine.tp, want.t_p),
        ] {
            assert!(
                (got - want).abs() < 1e-8,
                "{label} at {deg} deg: navette {got}, TMM {want}"
            );
        }
    }
    Ok(())
}

#[test]
fn amplitudes_are_the_field_coefficients() -> TestResult {
    let stack = LayerStack::new(vec![LayerSpec::new("TiO2", 60.0), LayerSpec::new("SiO2", 95.0)]);
    let coating = NavetteCoating::new(stack, two_oxide_registry());
    for deg in [0.0, 25.0, 55.0] {
        let cos_i = cos_of_deg(deg);
        let (rs, rp, ts, tp) = coating.amplitudes(cos_i, 550.0, re(1.0), re(1.52), true);
        let p = coating.response(cos_i, 550.0, re(1.0), re(1.52), true);
        assert!((rs.norm_sqr() - p.rs).abs() < 1e-12, "|rs|² vs Rs at {deg}");
        assert!((rp.norm_sqr() - p.rp).abs() < 1e-12, "|rp|² vs Rp at {deg}");
        // The reflection pair is already what a Jones operator wants; the p
        // transmission is the tangential-field ratio, so the matrix carries the
        // cosine conversion and only then do the two polarizations share their
        // flux factor — which is the whole point of the conversion.
        let cos_t = (1.0 - (deg.to_radians().sin() / 1.52).powi(2)).sqrt();
        let flux = 1.52 * cos_t / cos_i;
        let jones = taffeta_core::polarization::JonesMatrix::from_coating_amplitudes(
            (rs, rp, ts, tp),
            cos_i,
            re(1.0),
            re(1.52),
            taffeta_core::snell::Side::Transmit,
        );
        assert!(
            (jones.a.norm_sqr() * flux - p.ts).abs() < 1e-12,
            "|ts|²·f vs Ts at {deg}"
        );
        assert!(
            (jones.d.norm_sqr() * flux - p.tp).abs() < 1e-12,
            "|tp|²·f vs Tp at {deg}"
        );
        // The bare-interface amplitudes of the same two media, when the stack
        // is empty, are taffeta_core's Fresnel ones — with t_p in the
        // tangential meaning the rest of this crate uses.
        let bare = NavetteCoating::new(LayerStack::empty(), two_oxide_registry());
        let (brs, brp, bts, btp) = bare.amplitudes(cos_i, 550.0, re(1.0), re(1.52), true);
        let want = fresnel::amplitudes(re(1.0), re(1.52), cos_i);
        let want_tp = want.tp * want.cos_t.re / cos_i;
        for (label, got, want) in [
            ("rs", brs, want.rs),
            ("rp", brp, want.rp),
            ("ts", bts, want.ts),
            ("tp", btp, want_tp),
        ] {
            assert!(
                (got - want).norm() < 1e-12,
                "bare {label} at {deg} deg: {got} vs {want}"
            );
        }
    }
    Ok(())
}

#[test]
fn the_bare_interface_fallback_agrees_with_a_solve_at_grazing_and_at_the_critical_angle() {
    // `bare_amplitudes` is what a refused solve answers with, and it claims to
    // be what a solve of the empty stack returns. The two endpoints of the
    // incidence range are where that claim is easy to get wrong: at cos θ = 0
    // the tangential t_p has the finite limit 2 (the field ratio is 0 over a 0
    // cosine), and at the critical angle it is 0 while the reflection pair
    // keeps |r| = 1.
    let bare = NavetteCoating::new(LayerStack::empty(), MaterialRegistry::new());
    let critical = (1.0 - (1.0_f64 / 1.52).powi(2)).sqrt();
    let media = [(re(1.52), re(1.0), false), (re(1.0), re(1.52), true)];
    for (n1, n2, front) in media {
        for cos_i in [0.0, critical, 0.9, 0.5, 0.1] {
            let want = bare.amplitudes(cos_i, 550.0, n1, n2, front);
            let got = crate::coating::bare_amplitudes(cos_i, n1, n2);
            for (label, got, want) in [
                ("rs", got.0, want.0),
                ("rp", got.1, want.1),
                ("ts", got.2, want.2),
                ("tp", got.3, want.3),
            ] {
                assert!(
                    got.re.is_finite() && got.im.is_finite(),
                    "bare {label} at cos = {cos_i}: {got:?}"
                );
                assert!(
                    (got - want).norm() < 1e-10,
                    "bare {label} at cos = {cos_i}: {got:?} vs {want:?}"
                );
            }
        }
    }
}

#[test]
fn absorbing_incident_medium_falls_back_to_fresnel() {
    let registry = two_oxide_registry();
    let coating = NavetteCoating::new(
        LayerStack::bragg_mirror(550.0, tio2().as_ref(), sio2().as_ref(), 3),
        registry,
    );
    let (n1, n2) = (cplx(1.5, 0.01), re(1.5));
    let err = coating.sample(1.0, 550.0, n1, n2, true).err();
    assert_eq!(err, Some(CoatingError::AbsorbingIncidentMedium { k: 0.01 }));

    let got = coating.response(1.0, 550.0, n1, n2, true);
    let want = fresnel_of(1.0, n1, n2);
    assert!((got.rs - want.rs).abs() < 1e-12 && (got.ts - want.ts).abs() < 1e-12);
    assert_eq!(coating.errors(), 1);
    assert_eq!(
        coating.last_error(),
        Some(CoatingError::AbsorbingIncidentMedium { k: 0.01 })
    );
}

#[test]
fn gain_medium_is_refused_on_either_side() {
    let coating = NavetteCoating::new(LayerStack::empty(), two_oxide_registry());
    assert_eq!(
        coating.sample(1.0, 550.0, cplx(1.5, -0.01), re(1.0), true).err(),
        Some(CoatingError::GainMedium { k: -0.01 })
    );
    assert_eq!(
        coating.sample(1.0, 550.0, re(1.0), cplx(1.5, -0.02), true).err(),
        Some(CoatingError::GainMedium { k: -0.02 })
    );
    // The trait door answers anyway, and counts one failure per call.
    let _ = coating.response(1.0, 550.0, re(1.0), cplx(1.5, -0.02), true);
    assert_eq!(coating.errors(), 1);
}

#[test]
fn unregistered_material_falls_back() {
    let coating = NavetteCoating::new(
        LayerStack::new(vec![LayerSpec::new("unobtainium", 80.0)]),
        two_oxide_registry(),
    );
    assert_eq!(
        coating.sample(1.0, 550.0, re(1.0), re(1.5), true).err(),
        Some(CoatingError::UnknownMaterial {
            name: "unobtainium".to_string()
        })
    );
    let got = coating.response(1.0, 550.0, re(1.0), re(1.5), true);
    assert!((got.rs - 0.04).abs() < 1e-12);
    // The amplitude accessor falls back the same way.
    let (rs, _, _, _) = coating.amplitudes(1.0, 550.0, re(1.0), re(1.5), true);
    assert!((rs.re + 0.2).abs() < 1e-12 && rs.im.abs() < 1e-12);
    assert_eq!(coating.errors(), 2);
}

#[test]
fn non_finite_wavelength_is_refused() {
    let coating = NavetteCoating::new(LayerStack::empty(), MaterialRegistry::new());
    assert_eq!(
        coating.sample(1.0, f64::NAN, re(1.0), re(1.5), true).err(),
        Some(CoatingError::NonFinite {
            what: "wavelength, angle or index"
        })
    );
}

#[test]
fn cache_hits_repeat_the_solve_exactly() -> TestResult {
    let stack = LayerStack::bragg_mirror(550.0, tio2().as_ref(), sio2().as_ref(), 4);
    let warm = NavetteCoating::new(stack.clone(), two_oxide_registry());
    let cold = NavetteCoating::new(stack, two_oxide_registry()).with_cache_capacity(0);
    for i in 0..8 {
        let cos_i = 1.0 - 0.02 * f64::from(i);
        let a = warm.sample(cos_i, 550.0, re(1.0), re(1.52), true)?;
        let b = warm.sample(cos_i, 550.0, re(1.0), re(1.52), true)?;
        assert_eq!(a, b);
        assert_eq!(Some(a), cold.sample(cos_i, 550.0, re(1.0), re(1.52), true).ok());
    }
    assert_eq!(warm.cache_len(), 8);
    warm.clear_cache();
    assert_eq!(warm.cache_len(), 0);
    Ok(())
}

#[test]
fn quantized_angle_shares_samples_between_neighbouring_rays() -> TestResult {
    let stack = LayerStack::new(vec![LayerSpec::new("TiO2", 60.0)]);
    let registry = two_oxide_registry();
    let exact = NavetteCoating::new(stack.clone(), registry.clone());
    let coarse = NavetteCoating::new(stack, registry).with_angle_quantum(1e-6);
    let mut worst = 0.0_f64;
    for i in 0..50 {
        let cos_i = 0.8 - 1e-10 * f64::from(i);
        let a = exact.sample(cos_i, 550.0, re(1.0), re(1.52), true)?;
        let b = coarse.sample(cos_i, 550.0, re(1.0), re(1.52), true)?;
        worst = worst.max((a.rs - b.rs).abs());
    }
    assert_eq!(
        coarse.cache_len(),
        1,
        "the quantum should collapse the cone to one entry"
    );
    assert!(worst < 1e-8, "worst error from a 1e-6 angle quantum: {worst}");
    Ok(())
}

#[test]
fn cache_speedup_is_measured() -> TestResult {
    const POINTS: usize = 128;
    const REPS: usize = 64;
    let stack = LayerStack::bragg_mirror(550.0, tio2().as_ref(), sio2().as_ref(), 6);
    let registry = two_oxide_registry();
    let cold = NavetteCoating::new(stack.clone(), registry.clone()).with_cache_capacity(0);
    let warm = NavetteCoating::new(stack, registry);

    let run = |coating: &NavetteCoating| -> f64 {
        let start = Instant::now();
        for _ in 0..REPS {
            for i in 0..POINTS {
                let cos_i = 0.6 + 0.4 * i as f64 / POINTS as f64;
                let _ = coating.sample(cos_i, 550.0, re(1.0), re(1.52), true);
            }
        }
        start.elapsed().as_secs_f64()
    };

    let cold_seconds = run(&cold);
    let warm_seconds = run(&warm);
    let queries = REPS * POINTS;
    let speedup = cold_seconds / warm_seconds.max(f64::MIN_POSITIVE);
    println!(
        "cache: {queries} queries over {POINTS} points — {:.3} ms uncached, {:.3} ms cached, {speedup:.1}x",
        cold_seconds * 1e3,
        warm_seconds * 1e3
    );
    assert_eq!(cold.cache_len(), 0);
    assert_eq!(warm.cache_len(), POINTS);
    assert!(speedup > 2.0, "cached tracing must be faster, got {speedup:.2}x");
    Ok(())
}

#[test]
fn partial_mirror_hits_its_target_and_splits_a_ray() -> TestResult {
    let stack = LayerStack::partial_mirror(550.0, 0.5, 1.5, 1.5, 0.0, tio2().as_ref(), sio2().as_ref());
    let registry = two_oxide_registry();
    let achieved = stack.reflectance_at(550.0, 0.0, 1.5, 1.5, &registry);
    assert!(achieved.is_some(), "the design point must solve");
    let achieved = achieved.unwrap_or_default();
    assert!((achieved - 0.5).abs() < 1e-3, "design reflectance {achieved}");

    // End to end through the surface: a Reflective with branching is a beam
    // splitter, and the two rays carry the coating's R and T.
    let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Reflective { branching: true }))
        .with_coating(Arc::new(NavetteCoating::new(stack, registry)));
    let ray = Ray::new(Vec3::new(0.0, 0.0, -1.0), Vec3::z(), 550.0, 1.0)?;
    let mut out = Vec::new();
    let hit = surface.trace(&ray, 1e-9, re(1.5), re(1.5), &mut out)?;
    assert!(hit.is_some());
    assert_eq!(out.len(), 2);
    assert_eq!(out[0].kind, BranchKind::Reflected);
    assert_eq!(out[1].kind, BranchKind::Refracted);
    assert!(
        (out[0].ray.energy - 0.5).abs() < 1e-2,
        "reflected {}",
        out[0].ray.energy
    );
    assert!(
        (out[1].ray.energy - 0.5).abs() < 1e-2,
        "transmitted {}",
        out[1].ray.energy
    );
    assert!((out[0].ray.energy + out[1].ray.energy - 1.0).abs() < 1e-3);
    Ok(())
}

#[test]
fn partial_mirror_tracks_other_targets_and_media() -> TestResult {
    let registry = two_oxide_registry();
    // (target, n_incident, n_substrate, design nm, angle deg). 0.5 in air onto
    // glass is the case whose best sample sits at the end of the scan.
    for (target, n_in, n_out, design_nm, deg) in [
        (0.8, 1.0, 1.52, 632.8, 0.0),
        (0.5, 1.0, 1.52, 550.0, 0.0),
        (0.3, 1.0, 1.52, 550.0, 0.0),
        (0.95, 1.0, 1.52, 550.0, 0.0),
        (0.5, 1.5, 1.5, 550.0, 0.0),
        (0.6, 1.0, 1.52, 550.0, 30.0),
    ] {
        let stack = LayerStack::partial_mirror(design_nm, target, n_in, n_out, deg, tio2().as_ref(), sio2().as_ref());
        assert!(!stack.is_empty(), "target {target} produced no films");
        let achieved = stack
            .reflectance_at(design_nm, deg, n_in, n_out, &registry)
            .unwrap_or(f64::NAN);
        assert!(
            (achieved - target).abs() < 1e-3,
            "target {target} at {deg} deg gave {achieved}"
        );
    }
    Ok(())
}

#[test]
fn registry_serves_the_solver() -> TestResult {
    let registry = two_oxide_registry();
    assert_eq!(
        MaterialProvider::names(&registry),
        vec!["SiO2".to_string(), "TiO2".to_string()]
    );
    let nk = MaterialProvider::nk(&registry, "TiO2", &[550.0])?;
    assert!((nk[0].re - 2.35).abs() < 1e-15);
    Ok(())
}

/// A registry with one absorbing film, for the side-of-the-stack tests.
fn lossy_registry() -> MaterialRegistry {
    let mut registry = two_oxide_registry();
    registry.insert(Arc::new(Constant {
        name: "absorber".to_string(),
        index: cplx(1.9, 0.35),
    }));
    registry
}

/// The stack these tests use: three films that are not their own reverse, with an
/// absorbing one in the middle, written first layer first.
fn one_sided_stack() -> LayerStack {
    LayerStack::new(vec![
        LayerSpec::new("SiO2", 120.0),
        LayerSpec::new("absorber", 40.0),
        LayerSpec::new("TiO2", 60.0),
    ])
}

#[test]
fn the_back_port_is_the_reversed_stack_listed_from_its_front() -> TestResult {
    // `front = false` means the *far* side of the same structure: the films seen
    // in reverse and the two media swapped, with the ray's own medium as the new
    // incident one. That is exactly the reversed stack listed from its front with
    // `n1` the arrival medium — which is the statement a tracer relies on when it
    // passes the medium it arrives from.
    let registry = lossy_registry();
    let stack = one_sided_stack();
    let forward = NavetteCoating::new(stack.clone(), registry.clone());
    let flipped = NavetteCoating::new(stack.reversed(), registry.clone());
    let (air, glass) = (re(1.0), re(1.5));
    let mut asymmetry = 0.0_f64;
    for cos in [1.0, 0.95, 0.87, 0.71, 0.5] {
        let back = forward.response(cos, 550.0, glass, air, false);
        let want = flipped.response(cos, 550.0, glass, air, true);
        assert_eq!(back, want, "cos = {cos}: the back port is not the reversed stack");
        // The same, in the field: the four amplitudes and the exit cosine. The
        // trait's door is the field a tracer sees, in the field normalization,
        // rather than the inherent one, which is navette's tangential `t_p`.
        let got =
            Coating::amplitudes(&forward, cos, 550.0, glass, air, false).ok_or("a solved stack has amplitudes")?;
        let other =
            Coating::amplitudes(&flipped, cos, 550.0, glass, air, true).ok_or("a solved stack has amplitudes")?;
        for (name, a, b) in [
            ("rs", got.rs, other.rs),
            ("rp", got.rp, other.rp),
            ("ts", got.ts, other.ts),
            ("tp", got.tp, other.tp),
            ("cos_t", got.cos_t, other.cos_t),
        ] {
            assert!((a - b).norm() < 1e-15, "cos = {cos}, {name}: {a} against {b}");
        }
        assert!((got.rs.norm_sqr() - back.rs).abs() < 1e-12);
        asymmetry = asymmetry.max((back.r() - forward.response(cos, 550.0, air, glass, true).r()).abs());
    }
    assert!(
        asymmetry > 0.02,
        "the stack must be visibly one-sided, got {asymmetry:.4}"
    );
    Ok(())
}

#[test]
fn a_lossy_stack_transmits_alike_both_ways_at_snell_related_angles() -> TestResult {
    // The exact statement, with different media on the two sides and absorption in
    // the stack: **power** transmittance — the `Re(n cos θ)` flux factor already in
    // it — is the same for the same ray taken either way round, while reflectance
    // is not. The catch is the angle: a ray is the same ray when the two
    // incidences are Snell-related, `n_a sin θ_a = n_b sin θ_b`, so comparing
    // `front` and `back` at one cosine compares two different rays and shows a
    // difference that is geometry, not physics.
    let registry = lossy_registry();
    let coating = NavetteCoating::new(one_sided_stack(), registry);
    let bare: Arc<dyn Coating> = Arc::new(FresnelCoating);
    let (air, glass) = (1.0_f64, 1.5_f64);
    let mut least_asymmetry = f64::INFINITY;
    for deg in [0.0_f64, 10.0, 20.0, 30.0, 38.0] {
        let (sin_a, cos_a) = (deg.to_radians().sin(), deg.to_radians().cos());
        let sin_b = air * sin_a / glass;
        let cos_b = (1.0 - sin_b * sin_b).sqrt();
        let forward = coating.response(cos_a, 550.0, re(air), re(glass), true);
        let backward = coating.response(cos_b, 550.0, re(glass), re(air), false);
        for (name, a, b) in [
            ("ts", forward.ts, backward.ts),
            ("tp", forward.tp, backward.tp),
            ("t", forward.t(), backward.t()),
        ] {
            assert!(
                (a - b).abs() < 1e-12,
                "air {deg}°: {name} {a} forward against {b} backward is not reciprocal"
            );
        }
        // Lossy, and one-sided: the absorber sits between two different films.
        least_asymmetry = least_asymmetry.min((forward.r() - backward.r()).abs());
        assert!(forward.r() + forward.t() < 1.0 - 1e-3, "air {deg}°: the stack absorbs");
        // The bare interface of the same two media *is* reciprocal at these
        // angles — Fresnel's two reflection coefficients differ only in sign and
        // their moduli agree — so the difference above is the stack's.
        let bare_forward = bare.response(cos_a, 550.0, re(air), re(glass), true);
        let bare_backward = bare.response(cos_b, 550.0, re(glass), re(air), false);
        assert!(
            (bare_forward.r() - bare_backward.r()).abs() < 1e-15,
            "air {deg}°: the bare interface's R is reciprocal, {} against {}",
            bare_forward.r(),
            bare_backward.r()
        );
        assert!((bare_forward.t() - bare_backward.t()).abs() < 1e-15);
    }
    assert!(
        least_asymmetry > 0.05,
        "the lossy stack must reflect visibly unequally, got {least_asymmetry:.4}"
    );
    Ok(())
}

#[test]
fn the_lut_back_side_is_the_back_port() -> TestResult {
    // The table is built with its two sides solved separately, side 1 being
    // `n_back → n_front`. This checks that its back side is the back port the
    // exact path answers, to the error the build measured, and that it lands on
    // the reversed stack's front side too.
    let registry = Arc::new(lossy_registry());
    let stack = one_sided_stack();
    let air: Arc<dyn Material> = Arc::new(Constant::real("air", 1.0));
    let glass: Arc<dyn Material> = Arc::new(Constant::real("glass", 1.5));
    let lut = CoatingLut::builder(stack.clone(), Arc::clone(&registry), air.as_ref(), glass.as_ref())
        .target_error(2e-3)
        .build()?;
    let exact = NavetteCoating::new(stack.clone(), Arc::clone(&registry));
    let flipped = NavetteCoating::new(stack.reversed(), Arc::clone(&registry));
    let (n_air, n_glass) = (re(1.0), re(1.5));
    let tolerance = lut.max_power_error().max(1e-3);
    let mut compared = 0;
    // Above the critical cosine of glass into air (0.745), where a wave still
    // propagates out of the stack on both sides.
    for cos in [0.99, 0.94, 0.86, 0.78] {
        for nm in [500.0, 550.0, 600.0] {
            let table = lut
                .lookup(cos, nm, n_glass, n_air, false)
                .ok_or_else(|| format!("the table must cover cos = {cos}, λ = {nm} nm"))?;
            let want = exact.response(cos, nm, n_glass, n_air, false);
            let other = flipped.response(cos, nm, n_glass, n_air, true);
            for (name, table, want) in [
                ("rs", table.rs, want.rs),
                ("rp", table.rp, want.rp),
                ("ts", table.ts, want.ts),
                ("tp", table.tp, want.tp),
            ] {
                assert!(
                    (table - want).abs() <= tolerance,
                    "cos = {cos}, λ = {nm}, {name}: the table says {table}, the solve {want}"
                );
            }
            // And the swapped-media front side of the reversed stack is the same
            // number the table's back side carries.
            assert!((want.r() - other.r()).abs() < 1e-15);
            compared += 1;
        }
    }
    assert_eq!(compared, 12, "every query must have been compared");
    let _ = n_air;
    Ok(())
}
