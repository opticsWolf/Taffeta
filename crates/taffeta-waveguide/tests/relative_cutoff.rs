#![allow(clippy::unwrap_used, clippy::expect_used, clippy::cast_precision_loss)]
//! The energy cutoff measured against the launch weight
//! ([`CutoffReference::Launch`]).
//!
//! The independent checks are a closed form for a plane-parallel plate, the
//! absolute cutoff at the value `ε · P` for a launch of power `P`, and single
//! wavelength traces of the light a split hero bundle carries.

use std::sync::Arc;

use taffeta_coatings::{LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_color::{Observer, illuminant_d65};
use taffeta_core::coating::{Coating, IdealCoating};
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, Refractive};
use taffeta_core::material::{Constant, Material};
use taffeta_core::polarization::JonesVector;
use taffeta_core::sampling::{HeroWavelengths, Sequence, SpectralLine, SpectralSource, Spectrum};
use taffeta_core::{Aperture, Frame, Ray, Surface, Vec3};
use taffeta_materials::presets;
use taffeta_waveguide::{
    BeamAdjointImportance, BeamConfig, BeamLaunch, CascadeBuilder, CutoffPolicy, CutoffReference, DispersionPolicy,
    FieldDomain, HeroConfig, HeroDensity, HeroImportance, HeroRay, HeroTraceResult, MirrorSpec, PupilDomain, Scene,
    SceneSurface, StochasticSource, SurfaceRole, TraceConfig, TraceMode, Tracer, WavelengthDomain, WeightWindowConfig,
};

fn air() -> Arc<dyn Material> {
    Arc::new(Constant::real("air", 1.0))
}

fn plane(z: f64, interaction_absorbs: bool) -> Surface {
    let interaction: Arc<dyn taffeta_core::interaction::Interaction> = if interaction_absorbs {
        Arc::new(Absorbing)
    } else {
        Arc::new(Refractive { branching: true })
    };
    Surface::new(Arc::new(Conic::plane()), interaction)
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z)).unwrap())
        .with_aperture(Aperture::rectangular(400.0, 400.0))
}

/// A plate between `z = 0` and `z = 5` with a detector at `z = 10`.
fn plate(glass: Arc<dyn Material>) -> Scene {
    let mut scene = Scene::new();
    scene.push(SceneSurface::new(plane(0.0, false), air(), glass.clone()));
    scene.push(SceneSurface::new(plane(5.0, false), glass, air()));
    scene.push(SceneSurface::new(plane(10.0, true), air(), air()).with_role(SurfaceRole::Detector));
    scene
}

/// The four-mirror coated cascade of the hero tests and of the F7 bench.
fn coated_cascade() -> Scene {
    let glass: Arc<dyn Material> = presets().get("N-BK7").unwrap();
    let tio2: Arc<dyn Material> = Arc::new(Constant::real("TiO2", 2.35));
    let registry = Arc::new(MaterialRegistry::new().with(tio2).with(glass.clone()));
    let mut builder = CascadeBuilder::new(glass, air(), 2.0)
        .unwrap()
        .size(20.0, 6.0)
        .unwrap()
        .coat_faces(Arc::new(IdealCoating::splitter(0.0)));
    for (i, &thickness) in [35.0, 48.0, 62.0, 78.0].iter().enumerate() {
        let stack = LayerStack::new(vec![LayerSpec::new("TiO2", thickness)]);
        let coating: Arc<dyn Coating> = Arc::new(NavetteCoating::new(stack, registry.clone()));
        let x = -6.0 + 4.0 * i as f64;
        builder =
            builder.mirror(MirrorSpec::new(Vec3::new(x, 0.0, 1.0), 1.4, 5.0, (0.0, -45.0, 0.0), coating).unwrap());
    }
    let mut cascade = builder.build().unwrap();
    let detector = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 6.0)).unwrap())
        .with_aperture(Aperture::rectangular(16.0, 6.0));
    cascade
        .scene
        .push(SceneSurface::new(detector, air(), air()).with_role(SurfaceRole::Detector));
    cascade.scene
}

fn d65_domain() -> WavelengthDomain {
    let (wl, spd) = illuminant_d65();
    let pairs: Vec<(f64, f64)> = wl.iter().copied().zip(spd.iter().copied()).collect();
    let line = SpectralLine::tabulated(Spectrum::new(&pairs).unwrap(), 1.0).unwrap();
    WavelengthDomain::Spectral(SpectralSource::single(line).unwrap())
}

/// The colour product density of the hero report and the F7 bench.
const COLOUR: HeroDensity = HeroDensity::Color {
    observer: Observer::Cie1931_2deg,
};

fn importance(density: HeroDensity) -> HeroImportance {
    HeroImportance::new(&d65_domain(), &density).unwrap()
}

fn cascade_source(total_flux: f64) -> StochasticSource {
    StochasticSource::with_axes(Vec3::new(-12.0, 0.0, 1.0), Vec3::x(), Vec3::y(), 550.0)
        .unwrap()
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: 0.4,
            half_y_mm: 0.4,
        })
        .unwrap()
        .with_field(FieldDomain::Cone {
            half_angle_rad: 2.0_f64.to_radians(),
        })
        .unwrap()
        .with_wavelength(d65_domain())
        .unwrap()
        .with_sequence(Sequence::Sobol)
        .with_total_flux(total_flux)
        .unwrap()
}

/// Bundles per batch. The total flux is scaled so each bundle carries the
/// weight it has in the F7 bench (8192 bundles of unit total flux).
const BUNDLES: usize = 256;
const FLUX: f64 = BUNDLES as f64 / 8192.0;

struct Shares {
    cutoff: f64,
    delivered: f64,
    y: f64,
}

/// Traces one batch and returns its shares of the input, after checking that
/// every bundle's ledger closes.
fn shares<const N: usize>(scene: &Scene, config: &TraceConfig, density: &HeroDensity, flux: f64, seed: u64) -> Shares {
    let batch = cascade_source(flux)
        .sample_hero_batch::<N>(BUNDLES, seed, &importance(density.clone()))
        .unwrap();
    let results = Tracer::new(scene, config)
        .trace_hero(&batch, &HeroConfig::for_colour())
        .unwrap();
    let (mut input, mut cutoff, mut delivered, mut y) = (0.0, 0.0, 0.0, 0.0);
    for r in &results {
        assert_closed(r);
        input += r.input.iter().sum::<f64>();
        cutoff += r.cutoff.iter().sum::<f64>();
        delivered += r.total_delivered();
        y += r.total_xyz(Observer::Cie1931_2deg)[1];
    }
    Shares {
        cutoff: cutoff / input,
        delivered: delivered / input,
        y: y / input,
    }
}

fn assert_closed<const N: usize>(r: &HeroTraceResult<N>) {
    for k in 0..N {
        let out = r.delivered[k] + r.absorbed[k] + r.edge[k] + r.cutoff[k] + r.escaped[k] + r.roulette_adjustment[k];
        assert!(
            (out - r.input[k]).abs() <= 1e-12 * r.input[k].max(1e-300) + 1e-18,
            "slot {k}: {out} against {}",
            r.input[k]
        );
    }
}

/// Mean and standard error over source seeds.
fn mean_se(values: &[f64]) -> (f64, f64) {
    let n = values.len() as f64;
    let mean = values.iter().sum::<f64>() / n;
    let var = values.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / (n - 1.0);
    (mean, (var / n).sqrt())
}

const SEEDS: u64 = 8;

fn config(cutoff: f64) -> TraceConfig {
    TraceConfig::deterministic()
        .with_max_depth(16)
        .with_energy_cutoff(cutoff)
}

fn over_seeds<const N: usize>(scene: &Scene, cfg: &TraceConfig, density: &HeroDensity) -> [(f64, f64); 3] {
    let all: Vec<Shares> = (0..SEEDS)
        .map(|s| shares::<N>(scene, cfg, density, FLUX, 4242 + s))
        .collect();
    [
        mean_se(&all.iter().map(|s| s.cutoff).collect::<Vec<_>>()),
        mean_se(&all.iter().map(|s| s.delivered).collect::<Vec<_>>()),
        mean_se(&all.iter().map(|s| s.y).collect::<Vec<_>>()),
    ]
}

/// The reported loss: with the colour density, 8192-bundle weights and an
/// absolute `1e-6`, the dropped share is small at `N = 4` and large at `N = 8`,
/// where `Y` is far too low.
#[test]
fn absolute_cutoff_drops_more_from_wider_bundles() {
    let scene = coated_cascade();
    let absolute = config(1e-6);
    let a = [
        over_seeds::<1>(&scene, &absolute, &COLOUR),
        over_seeds::<4>(&scene, &absolute, &COLOUR),
        over_seeds::<8>(&scene, &absolute, &COLOUR),
    ];
    for (n, a) in [1, 4, 8].iter().zip(&a) {
        println!(
            "absolute N={n} cutoff={:.5}+-{:.5} delivered={:.5}+-{:.5} Y={:.5}+-{:.5}",
            a[0].0, a[0].1, a[1].0, a[1].1, a[2].0, a[2].1
        );
    }
    assert!(a[0][0].0 < a[1][0].0);
    assert!(a[1][0].0 > 0.004 && a[1][0].0 < 0.02, "N=4 {}", a[1][0].0);
    assert!(a[2][0].0 > 0.08, "N=8 {}", a[2][0].0);
    assert!(a[2][2].0 < 0.75 * a[1][2].0, "Y {} against {}", a[2][2].0, a[1][2].0);
}

/// The relative cutoff drops the same share at every width.
///
/// The radiometric density gives every slot the same weight, so the shares are
/// free of the heavy-tailed weights of the colour density and their standard
/// errors can be trusted. The three widths place their wavelengths differently,
/// so they are three estimates, not one number.
#[test]
fn relative_cutoff_drops_the_same_share_at_every_width() {
    let scene = coated_cascade();
    for epsilon in [0.06, 0.1] {
        let relative = config(epsilon).with_relative_cutoff();
        let density = HeroDensity::Radiometry;
        let r = [
            over_seeds::<1>(&scene, &relative, &density),
            over_seeds::<4>(&scene, &relative, &density),
            over_seeds::<8>(&scene, &relative, &density),
        ];
        for (n, r) in [1, 4, 8].iter().zip(&r) {
            println!(
                "relative {epsilon} N={n} cutoff={:.5}+-{:.5} delivered={:.5}+-{:.5} Y={:.3e}+-{:.1e}",
                r[0].0, r[0].1, r[1].0, r[1].1, r[2].0, r[2].1
            );
        }
        assert!(r[0][0].0 > 0.002, "the cutoff must cut something: {}", r[0][0].0);
        for (i, j) in [(0, 1), (0, 2), (1, 2)] {
            for q in 0..3 {
                let se = r[i][q].1.hypot(r[j][q].1);
                assert!(
                    (r[i][q].0 - r[j][q].0).abs() <= 3.0 * se,
                    "eps {epsilon} quantity {q}: {} against {} (se {se})",
                    r[i][q].0,
                    r[j][q].0
                );
            }
        }
    }
}

/// Scaling the source power changes no share under the relative cutoff, and
/// does under the absolute one.
#[test]
fn relative_cutoff_is_invariant_to_source_power() {
    let scene = coated_cascade();
    let relative = config(0.1).with_relative_cutoff();
    let base = shares::<4>(&scene, &relative, &COLOUR, FLUX, 4242);
    assert!(base.cutoff > 0.02);
    for scale in [1.0 / 1024.0, 1024.0, 3.7] {
        let s = shares::<4>(&scene, &relative, &COLOUR, FLUX * scale, 4242);
        assert!((s.cutoff - base.cutoff).abs() < 1e-12, "{} {}", s.cutoff, base.cutoff);
        assert!((s.delivered - base.delivered).abs() < 1e-12);
        assert!((s.y - base.y).abs() < 1e-12 * base.y);
    }
    let absolute = config(1e-6);
    let one = shares::<4>(&scene, &absolute, &COLOUR, FLUX, 4242);
    let weak = shares::<4>(&scene, &absolute, &COLOUR, FLUX / 8.0, 4242);
    assert!(weak.cutoff > 4.0 * one.cutoff, "{} {}", weak.cutoff, one.cutoff);
}

/// A plane-parallel plate at normal incidence, `R = ((n - 1) / (n + 1))²`.
///
/// Every child is tested against the cutoff, the ones leaving the plate too.
/// The front face sends `R` back and `T` in. Inside, the branch of weight
/// `T R^m` sends `T² R^m` out (far face for even `m`, near face for odd `m`)
/// and keeps `T R^(m+1)`, until that falls below `ε`.
#[test]
fn relative_cutoff_on_a_plate_matches_the_closed_form() {
    let scene = plate(Arc::new(Constant::real("glass", 2.0)));
    let r = 1.0_f64 / 9.0;
    let t = 1.0 - r;
    for epsilon in [0.5, 0.05, 3e-3, 1e-5] {
        let (mut forward, mut back, mut cut) = (0.0, 0.0, 0.0);
        let mut book = |weight: f64, side: &mut f64| {
            if weight < epsilon {
                cut += weight;
            } else {
                *side += weight;
            }
        };
        book(r, &mut back);
        let mut inside = t;
        let mut m = 0;
        while inside >= epsilon {
            book(inside * t, if m % 2 == 0 { &mut forward } else { &mut back });
            inside *= r;
            m += 1;
        }
        cut += inside;

        for power in [1e-7, 1.0, 250.0] {
            let cfg = TraceConfig::deterministic()
                .with_energy_cutoff(epsilon)
                .with_relative_cutoff();
            let ray = Ray::new(Vec3::new(0.0, 0.0, -1.0), Vec3::z(), 550.0, power).unwrap();
            let got = Tracer::new(&scene, &cfg).trace_one(&ray, 1).unwrap();
            assert!((got.delivered / power - forward).abs() < 1e-13, "eps {epsilon}");
            assert!((got.cutoff / power - cut).abs() < 1e-13, "eps {epsilon}");
            assert!((got.escaped / power - back).abs() < 1e-13, "eps {epsilon}");
        }
    }
}

/// For one launch of power `P`, the relative `ε` is the absolute `ε · P`, bit
/// for bit, in every tracer. With `P = 1` it is the default rule.
#[test]
fn relative_cutoff_equals_the_absolute_one_at_the_scaled_value() {
    let scene = coated_cascade();
    let power = 0.25; // Exact in binary, so `ε · P` is the same number.
    let epsilon = 0.15;
    let rays = cascade_source(64.0 * power).sample_batch(64, 7).unwrap();
    assert!(rays.iter().all(|r| r.energy.to_bits() == power.to_bits()));
    let jones = JonesVector::orthogonal_pair()[0];
    for base in [
        TraceConfig::deterministic(),
        TraceConfig::roulette(5),
        TraceConfig::roulette(5).with_cutoff_policy(CutoffPolicy::Truncate),
    ] {
        let base = base.with_max_depth(16);
        let relative = base.clone().with_energy_cutoff(epsilon).with_relative_cutoff();
        let absolute = base.clone().with_energy_cutoff(epsilon * power);
        let (rel, abs) = (Tracer::new(&scene, &relative), Tracer::new(&scene, &absolute));
        assert_eq!(rel.trace(&rays).unwrap(), abs.trace(&rays).unwrap());
        let a = rel.trace_polarized(&rays, &jones).unwrap();
        let b = abs.trace_polarized(&rays, &jones).unwrap();
        assert_eq!(a, b);
        if relative.mode == TraceMode::Deterministic {
            assert!(a.iter().any(|x| x.trace.cutoff > 0.0), "the cutoff must bite");
        }
        assert!(a.iter().all(|x| x.trace.closes(1e-12)));
        let a = rel.trace_cv(&rays, &jones).unwrap();
        let b = abs.trace_cv(&rays, &jones).unwrap();
        assert_eq!(a, b);
    }
}

/// The same identity with ray differentials carried, and with weight windows,
/// whose copies keep the reference of the launch.
#[test]
fn relative_cutoff_holds_with_differentials_and_weight_windows() {
    let scene = coated_cascade();
    let detector = scene.surfaces().len() - 1;
    let power = 0.25;
    let rays = cascade_source(64.0 * power).sample_batch(64, 7).unwrap();
    let launch = BeamLaunch::new(
        vec![
            Vec3::new(-12.0, -0.5, 0.5),
            Vec3::new(-12.0, 0.5, 0.5),
            Vec3::new(-12.0, 0.5, 1.5),
            Vec3::new(-12.0, -0.5, 1.5),
        ],
        Vec3::x(),
        550.0,
        1.0,
    )
    .unwrap();
    let beam = BeamConfig::default().with_eyebox(detector).with_energy_cutoff(1e-6);
    let importance_map = Arc::new(BeamAdjointImportance::from_launch(&scene, &beam, &launch, detector).unwrap());
    let window = WeightWindowConfig::new(importance_map);
    let base = TraceConfig::roulette(11)
        .with_max_depth(16)
        .with_cutoff_policy(CutoffPolicy::Truncate);
    let relative = base.clone().with_energy_cutoff(0.15).with_relative_cutoff();
    let absolute = base.with_energy_cutoff(0.15 * power);

    let rel = Tracer::new(&scene, &relative).with_weight_window(&window);
    let abs = Tracer::new(&scene, &absolute).with_weight_window(&window);
    let got = rel.trace(&rays).unwrap();
    assert_eq!(got, abs.trace(&rays).unwrap());
    assert!(got.iter().any(|r| r.cutoff > 0.0), "the cutoff must bite");

    let rel = Tracer::new(&scene, &relative).with_differential_cell_area(0.01);
    let abs = Tracer::new(&scene, &absolute).with_differential_cell_area(0.01);
    assert_eq!(rel.trace(&rays).unwrap(), abs.trace(&rays).unwrap());
}

/// The default configuration is the absolute rule.
#[test]
fn absolute_is_the_default() {
    assert_eq!(TraceConfig::default().cutoff_reference, CutoffReference::Absolute);
    assert_eq!(TraceConfig::roulette(3).cutoff_reference, CutoffReference::Absolute);
}

/// After a dispersive entry each split child follows the rule of a single
/// wavelength trace of the same light, so the two agree wavelength by
/// wavelength. Under `Terminate` the hero carries `N` times its slot, and its
/// reference goes with it.
#[test]
fn split_children_follow_the_single_wavelength_rule() {
    let scene = plate(presets().get("N-SF11").unwrap());
    let direction = Vec3::new(0.5, 0.0, 0.866).normalize();
    let origin = Vec3::new(0.0, 0.0, -1.0);
    let wavelengths = HeroWavelengths::<4> {
        wavelengths_nm: [450.0, 520.0, 590.0, 660.0],
        inv_pdf: [1.0; 4],
        terminated: false,
    };
    let weights = [0.4, 0.05, 0.003, 0.2];
    let cfg = TraceConfig::deterministic()
        .with_energy_cutoff(2e-3)
        .with_relative_cutoff();
    let tracer = Tracer::new(&scene, &cfg);
    let ray = HeroRay::new(origin, direction, wavelengths, weights).unwrap();
    let jones = JonesVector::orthogonal_pair()[1];

    for polarized in [false, true] {
        for policy in [DispersionPolicy::Split, DispersionPolicy::Terminate] {
            let hero_cfg = HeroConfig::for_colour().with_policy(policy);
            let hero = if polarized {
                tracer.trace_one_hero_polarized(&ray, &jones, &hero_cfg, 1).unwrap()
            } else {
                tracer.trace_one_hero(&ray, &hero_cfg, 1).unwrap()
            };
            assert_closed(&hero);
            let slots: &[usize] = match policy {
                DispersionPolicy::Split => &[0, 1, 2, 3],
                DispersionPolicy::Terminate => &[0],
            };
            for &k in slots {
                let scale = match policy {
                    DispersionPolicy::Split => 1.0,
                    DispersionPolicy::Terminate => 4.0,
                };
                let single = Ray::new(origin, direction, wavelengths.wavelengths_nm[k], weights[k]).unwrap();
                let single = if polarized {
                    tracer.trace_one_polarized(&single, &jones, 1).unwrap().trace
                } else {
                    tracer.trace_one(&single, 1).unwrap()
                };
                assert!(single.cutoff > 0.0, "{polarized} {policy:?} {k} {single:?}");
                // The reflection off the front face happens before the bundle
                // splits, so it is not scaled.
                let near = |a: f64, b: f64| assert!((a - b).abs() < 1e-12 * weights[k], "{k}: {a} {b}");
                near(hero.delivered[k], scale * single.delivered);
                near(hero.cutoff[k], scale * single.cutoff);
            }
        }
    }
}

/// Roulette at a coarse relative cutoff stays unbiased; truncation does not.
#[test]
fn roulette_at_the_relative_cutoff_is_unbiased() {
    let scene = coated_cascade();
    let batch = cascade_source(FLUX)
        .sample_hero_batch::<4>(BUNDLES, 4242, &importance(COLOUR))
        .unwrap();
    let delivered = |cfg: &TraceConfig| -> f64 {
        let results = Tracer::new(&scene, cfg)
            .trace_hero(&batch, &HeroConfig::for_colour())
            .unwrap();
        results.iter().for_each(assert_closed);
        results.iter().map(HeroTraceResult::total_delivered).sum::<f64>() / FLUX
    };
    let reference = delivered(&config(1e-9).with_relative_cutoff());
    let truncated = delivered(&config(0.1).with_relative_cutoff());
    let drawn: Vec<f64> = (0..96)
        .map(|seed| {
            let cfg = TraceConfig::roulette(seed)
                .with_max_depth(16)
                .with_energy_cutoff(0.1)
                .with_relative_cutoff();
            delivered(&cfg)
        })
        .collect();
    let (mean, se) = mean_se(&drawn);
    println!("reference {reference:.5} truncated {truncated:.5} roulette {mean:.5}+-{se:.5}");
    assert!((mean - reference).abs() <= 4.0 * se, "{mean} {reference} {se}");
    assert!(reference - truncated > 6.0 * se, "{truncated} {reference}");
}
