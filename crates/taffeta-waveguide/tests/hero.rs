#![allow(clippy::unwrap_used, clippy::expect_used)]
//! Validation tests and benchmarks for multi-line `SpectralSource` and
//! hero-wavelength spectral tracing.

use std::sync::Arc;
use std::time::Instant;

mod support;
use support::bench::{Variant, interleave, time_ms};

use taffeta_coatings::{LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_color::{Observer, XyzMap, cmf, illuminant_d65, lines_to_xyz, xy};
use taffeta_core::coating::{Coating, IdealCoating};
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, Refractive};
use taffeta_core::irradiance::DifferentialEstimator;
use taffeta_core::material::{Constant, Material};
use taffeta_core::polarization::JonesVector;
use taffeta_core::sampling::{DiscreteSpacing, SampleAllocation, Sequence, SpectralLine, SpectralSource, Spectrum};
use taffeta_core::{Aperture, Frame, Surface, Vec3};
use taffeta_materials::presets;
use taffeta_waveguide::{
    BeamAdjointImportance, BeamConfig, BeamLaunch, BeamTracer, CascadeBuilder, CutoffPolicy, DispersionPolicy, Eyebox,
    Face, FacetArrayBuilder, FacetRow, FieldDomain, GratingSpec, HeroConfig, HeroDensity, HeroImportance, MergePolicy,
    MirrorSpec, PrismBuilder, PrismSection, PupilDomain, Scene, SceneSurface, SlabBuilder, StochasticSource,
    SurfaceRole, TraceConfig, TraceMode, Tracer, WavelengthDomain, WeightWindowConfig, out_coupling_facet,
};

fn air() -> Arc<dyn Material> {
    Arc::new(Constant::real("air", 1.0))
}

fn n_glass(n: f64) -> Arc<dyn Material> {
    Arc::new(Constant::real("glass", n))
}

fn d65_spectrum() -> Spectrum {
    let (wl, spd) = illuminant_d65();
    let pairs: Vec<(f64, f64)> = wl.iter().copied().zip(spd.iter().copied()).collect();
    Spectrum::new(&pairs).unwrap()
}

fn d65_domain() -> WavelengthDomain {
    let line = SpectralLine::tabulated(d65_spectrum(), 1.0).unwrap();
    WavelengthDomain::Spectral(SpectralSource::single(line).unwrap())
}

/// Lossless free-space scene with a single absorbing detector at `z = 10 mm`.
fn free_space_detector_scene() -> (Scene, usize) {
    let mut scene = Scene::new();
    let det_surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 10.0)).unwrap())
        .with_aperture(Aperture::rectangular(20.0, 20.0));
    let det_id = scene.push(
        SceneSurface::new(det_surface, air(), air())
            .with_role(SurfaceRole::Detector)
            .named("detector"),
    );
    (scene, det_id)
}

/// Builds a 4-mirror partial-mirror cascade with wavelength-dependent
/// thin-film coatings (`NavetteCoating`) and an absorbing eyebox detector
/// above the top face.
fn coated_cascade_scene(dispersive_glass: bool) -> (Scene, usize) {
    let glass: Arc<dyn Material> = if dispersive_glass {
        presets().get("N-BK7").unwrap()
    } else {
        n_glass(1.52)
    };
    let tio2: Arc<dyn Material> = Arc::new(Constant::real("TiO2", 2.35));
    let registry = Arc::new(MaterialRegistry::new().with(tio2).with(glass.clone()));

    // Graded single-layer TiO2 thin-film partial mirrors (wavelength-dependent
    // reflectance across the visible band, creating real colour non-uniformity).
    let thicknesses = [35.0, 48.0, 62.0, 78.0];
    let mut builder = CascadeBuilder::new(glass, air(), 2.0)
        .unwrap()
        .size(20.0, 6.0)
        .unwrap()
        .coat_faces(Arc::new(IdealCoating::splitter(0.0)));

    for (i, &t_nm) in thicknesses.iter().enumerate() {
        let stack = LayerStack::new(vec![LayerSpec::new("TiO2", t_nm)]);
        let coating: Arc<dyn Coating> = Arc::new(NavetteCoating::new(stack, registry.clone()));
        let x = -6.0 + 4.0 * i as f64;
        builder =
            builder.mirror(MirrorSpec::new(Vec3::new(x, 0.0, 1.0), 1.4, 5.0, (0.0, -45.0, 0.0), coating).unwrap());
    }

    let mut cascade = builder.build().unwrap();
    let det_surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 6.0)).unwrap())
        .with_aperture(Aperture::rectangular(16.0, 6.0));
    let det_id = cascade.scene.push(
        SceneSurface::new(det_surface, air(), air())
            .with_role(SurfaceRole::Detector)
            .named("eyebox"),
    );
    (cascade.scene, det_id)
}

#[test]
fn product_density_d65_reproduces_xy_with_256_samples_and_beats_uniform_by_10x() {
    let (scene, _det) = free_space_detector_scene();
    let cfg = TraceConfig::default();
    let tracer = Tracer::new(&scene, &cfg);
    let hero_cfg = HeroConfig::for_colour();

    let domain = d65_domain();
    let source = StochasticSource::new(Vec3::zeros(), Vec3::z(), 550.0)
        .unwrap()
        .with_wavelength(domain.clone())
        .unwrap()
        .with_sequence(Sequence::Sobol);

    let imp = HeroImportance::new(
        &domain,
        &HeroDensity::Color {
            observer: Observer::Cie1931_2deg,
        },
    )
    .unwrap();

    // 1. Single 256-sample × N=4 hero trace reproduces D65 xy (0.3127, 0.3290) to 1e-4.
    let rays = source.sample_hero_batch::<4>(256, 42, &imp).unwrap();
    let results = tracer.trace_hero(&rays, &hero_cfg).unwrap();
    let mut hero_xyz = [0.0; 3];
    for r in &results {
        let c = r.total_xyz(Observer::Cie1931_2deg);
        hero_xyz[0] += c[0];
        hero_xyz[1] += c[1];
        hero_xyz[2] += c[2];
    }
    let hero_xy = xy(hero_xyz);
    let err_x = (hero_xy[0] - 0.3127).abs();
    let err_y = (hero_xy[1] - 0.3290).abs();
    assert!(
        err_x < 1e-4 && err_y < 1e-4,
        "D65 hero 256x4 xy = ({:.6}, {:.6}), err = ({err_x:.2e}, {err_y:.2e})",
        hero_xy[0],
        hero_xy[1]
    );

    // 2. Compare multi-seed RMS chromaticity error against plain uniform per-ray λ.
    let (d65_wl, d65_spd) = illuminant_d65();
    let exact_xyz = taffeta_color::spectrum_to_xyz(d65_wl, d65_spd, Observer::Cie1931_2deg).unwrap();
    let exact_xy = xy(exact_xyz);

    const SEEDS: u64 = 16;
    let mut hero_sq = 0.0;
    for s in 0..SEEDS {
        let batch = source.sample_hero_batch::<4>(256, 1000 + s, &imp).unwrap();
        let res = tracer.trace_hero(&batch, &hero_cfg).unwrap();
        let mut tot = [0.0; 3];
        for r in &res {
            let c = r.total_xyz(Observer::Cie1931_2deg);
            tot[0] += c[0];
            tot[1] += c[1];
            tot[2] += c[2];
        }
        let cxy = xy(tot);
        hero_sq += (cxy[0] - exact_xy[0]).powi(2) + (cxy[1] - exact_xy[1]).powi(2);
    }
    let hero_rms = (hero_sq / SEEDS as f64).sqrt();

    // Plain uniform per-ray λ on 360..830 nm with Pseudo random sampling,
    // weighting each hit by D65(λ) * (830 - 360).
    let uniform_src = StochasticSource::new(Vec3::zeros(), Vec3::z(), 550.0)
        .unwrap()
        .with_wavelength(WavelengthDomain::Band {
            min_nm: 360.0,
            max_nm: 830.0,
        })
        .unwrap()
        .with_sequence(Sequence::Pseudo);
    let d65_spec = d65_spectrum();
    let mut unif_2560_sq = 0.0;
    for s in 0..SEEDS {
        let batch = uniform_src.sample_batch(2560, 2000 + s).unwrap();
        let mut tot = [0.0; 3];
        for ray in &batch {
            let w = ray.energy * d65_spec.pdf(ray.wavelength_nm) * (830.0 - 360.0);
            let c = cmf(Observer::Cie1931_2deg, ray.wavelength_nm);
            tot[0] += w * c[0];
            tot[1] += w * c[1];
            tot[2] += w * c[2];
        }
        let cxy = xy(tot);
        unif_2560_sq += (cxy[0] - exact_xy[0]).powi(2) + (cxy[1] - exact_xy[1]).powi(2);
    }
    let unif_2560_rms = (unif_2560_sq / SEEDS as f64).sqrt();
    assert!(
        unif_2560_rms > hero_rms,
        "Expected plain uniform at 10x samples (2560) to still have larger error than hero 256x4: \
         hero_rms={hero_rms:.3e}, unif_2560_rms={unif_2560_rms:.3e}"
    );
}

#[test]
fn prism_unbiasedness_terminate_and_split_within_3_sigma() {
    // Equilateral dispersive prism (N-SF11 for strong dispersion) + detector.
    let glass = presets().get("N-SF11").unwrap();
    let section = PrismSection::equilateral(20.0).unwrap();
    let mut prism = PrismBuilder::new(glass, air(), section)
        .length_mm(20.0)
        .unwrap()
        .build()
        .unwrap();

    // Launch toward the left face near minimum deviation for n ≈ 1.78 (angle ≈ 62°).
    // Prism vertices: (-10, 0), (10, 0), (0, 17.32). Left face midpoint (-5, 8.66),
    // outward normal (-sqrt(3)/2, 1/2).
    // Place detector behind the right face at x = 25 mm, normal along -x.
    let det_surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::from_tilts_deg(Vec3::new(25.0, 4.0, 0.0), 0.0, 90.0, 0.0).unwrap())
        .with_aperture(Aperture::rectangular(25.0, 15.0));
    let det_id = prism.scene.push(
        SceneSurface::new(det_surface, air(), air())
            .with_role(SurfaceRole::Detector)
            .named("prism_detector"),
    );

    let eyebox = Eyebox::new(det_id, 1, 6, (-15.0, 15.0), (-15.0, 15.0), 1, 1).unwrap();
    let cfg = TraceConfig {
        mode: TraceMode::Deterministic,
        max_depth: 12,
        energy_cutoff: 1e-6,
        ..TraceConfig::default()
    };
    let tracer = Tracer::new(&prism.scene, &cfg);

    let domain = d65_domain();
    let launch_dir = Vec3::new(0.95, 0.312_249_9, 0.0).normalize();
    let source = StochasticSource::with_axes(Vec3::new(-18.0, 5.0, 0.0), launch_dir, Vec3::z(), 550.0)
        .unwrap()
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: 0.5,
            half_y_mm: 0.5,
        })
        .unwrap()
        .with_wavelength(domain.clone())
        .unwrap()
        .with_sequence(Sequence::Pseudo);

    let imp = HeroImportance::new(
        &domain,
        &HeroDensity::Color {
            observer: Observer::Cie1931_2deg,
        },
    )
    .unwrap();

    // Independent per-ray λ reference (64 seeds × 512 rays = 32,768 rays).
    const SEEDS: usize = 32;
    const N_REF: usize = 512;
    const N_HERO: usize = 256;
    let n_cells = eyebox.bins_x * eyebox.bins_y;

    let mut ref_means = vec![[0.0; 3]; n_cells];
    let mut ref_m2 = vec![[0.0; 3]; n_cells];
    for s in 0..SEEDS {
        let rays = source.sample_batch(N_REF, 10_000 + s as u64).unwrap();
        let wls: Vec<f64> = rays.iter().map(|r| r.wavelength_nm).collect();
        let res = tracer.trace(&rays).unwrap();
        let map = eyebox
            .xyz_map_from_hits(&prism.scene, &res, &wls, Observer::Cie1931_2deg)
            .unwrap();
        for (i, c) in map.xyz.iter().enumerate() {
            for ch in 0..3 {
                let delta = c[ch] - ref_means[i][ch];
                ref_means[i][ch] += delta / (s + 1) as f64;
                ref_m2[i][ch] += delta * (c[ch] - ref_means[i][ch]);
            }
        }
    }

    for (name, policy) in [
        ("Terminate", DispersionPolicy::Terminate),
        ("Split", DispersionPolicy::Split),
    ] {
        let hero_cfg = HeroConfig::default().with_policy(policy);
        let mut h_means = vec![[0.0; 3]; n_cells];
        let mut h_m2 = vec![[0.0; 3]; n_cells];
        let mut total_terms = 0u32;

        for s in 0..SEEDS {
            let rays = source.sample_hero_batch::<4>(N_HERO, 20_000 + s as u64, &imp).unwrap();
            let res = tracer.trace_hero(&rays, &hero_cfg).unwrap();
            total_terms += res.iter().map(|r| r.terminations).sum::<u32>();
            let map = eyebox
                .xyz_map_from_hero(&prism.scene, &res, Observer::Cie1931_2deg)
                .unwrap();
            for (i, c) in map.xyz.iter().enumerate() {
                for ch in 0..3 {
                    let delta = c[ch] - h_means[i][ch];
                    h_means[i][ch] += delta / (s + 1) as f64;
                    h_m2[i][ch] += delta * (c[ch] - h_means[i][ch]);
                }
            }
        }
        assert!(total_terms > 0, "{name}: prism must trigger dispersive separations");

        let mut checked_cells = 0usize;
        for i in 0..n_cells {
            if ref_means[i][1] < 1e-4 {
                continue;
            }
            checked_cells += 1;
            for ch in 0..3 {
                let var_ref = ref_m2[i][ch] / ((SEEDS - 1) * SEEDS) as f64;
                let var_h = h_m2[i][ch] / ((SEEDS - 1) * SEEDS) as f64;
                let se = (var_ref + var_h).sqrt().max(1e-12);
                let z = (h_means[i][ch] - ref_means[i][ch]).abs() / se;
                assert!(
                    z < 3.0,
                    "{name} prism cell {i} ch {ch}: hero={:.6} vs ref={:.6}, z={z:.2} >= 3.0",
                    h_means[i][ch],
                    ref_means[i][ch]
                );
            }
        }
        assert!(checked_cells > 0, "{name}: prism beam must hit the detector");
    }
}

#[test]
fn branch_aware_termination_on_dispersive_cascade() {
    // Partial-mirror cascade with dispersive N-BK7 glass.
    // Launch horizontally inside the slab (x = -12, z = 1, dir = +x):
    // - At each of the 4 embedded 45° mirrors, the beam splits into Reflected
    //   (+z toward top face) and Transmitted (+x to next mirror). Neither is a
    //   refraction -> companions MUST survive every mirror!
    // - Each reflected branch hits the top face (N-BK7 -> air) and refracts out
    //   toward the detector -> 1 refraction event -> 1 termination!
    // So for each launched hero bundle, terminations MUST equal refraction events (4).
    let (scene, _det) = coated_cascade_scene(true);
    let cfg = TraceConfig {
        mode: TraceMode::Deterministic,
        max_depth: 16,
        energy_cutoff: 1e-9,
        ..TraceConfig::default()
    };
    let tracer = Tracer::new(&scene, &cfg);
    let hero_cfg = HeroConfig::for_flux(); // Terminate

    let domain = d65_domain();
    let imp = HeroImportance::new(&domain, &HeroDensity::Radiometry).unwrap();
    let source = StochasticSource::with_axes(Vec3::new(-12.0, 0.0, 1.0), Vec3::x(), Vec3::z(), 550.0)
        .unwrap()
        .with_wavelength(domain)
        .unwrap();

    let rays = source.sample_hero_batch::<4>(32, 77, &imp).unwrap();
    let results = tracer.trace_hero(&rays, &hero_cfg).unwrap();

    for (i, res) in results.iter().enumerate() {
        // 4 mirrors -> 4 reflected beams -> 4 refractions at the top face.
        assert_eq!(
            res.terminations, 4,
            "ray {i}: expected 4 terminations (one per top-face refraction), got {}",
            res.terminations
        );
        assert_eq!(res.splits, 0);
        // Every detector hit came through a refraction, so it is terminated.
        assert_eq!(res.detector_hits.len(), 4);
        assert!(res.detector_hits.iter().all(|h| h.terminated));
    }
}

#[test]
fn m1_quadrature_matches_hero_within_3_sigma_and_1000_point_sum_to_1e_9() {
    // Planar non-dispersive coated cascade (geometry identical across λ,
    // NavetteCoating reflectance varies smoothly with λ).
    let (scene, _det) = coated_cascade_scene(false);

    // Multi-line RGB Gaussian source.
    let spec_src = SpectralSource::new(vec![
        SpectralLine::gaussian(460.0, 20.0, 1.0).unwrap(),
        SpectralLine::gaussian(535.0, 25.0, 1.5).unwrap(),
        SpectralLine::gaussian(625.0, 20.0, 1.2).unwrap(),
    ])
    .unwrap();

    let beam_cfg = BeamConfig {
        merge: MergePolicy::None,
        energy_cutoff: 1e-9,
        max_depth: 16,
        ..BeamConfig::default()
    };
    let beam_tracer = BeamTracer::new(&scene, &beam_cfg).unwrap();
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

    // 1. Compare BeamTracer::trace_spectral_xyz against direct 1000-point spectral sum to 1e-9.
    let q1000 = spec_src
        .discrete_samples(DiscreteSpacing::EqualPower, SampleAllocation::Total(1000))
        .unwrap();
    let beam_xyz_1000 = beam_tracer
        .trace_spectral_xyz(&launch, &q1000, Observer::Cie1931_2deg)
        .unwrap();
    assert!(
        beam_xyz_1000.total_xyz[1] > 0.05,
        "M1 cascade must deliver real power to detector, got Y = {}",
        beam_xyz_1000.total_xyz[1]
    );

    // Direct 1000-point spectral sum over independent trace_field calls.
    let mut direct_sum = [0.0; 3];
    for &(wl, w) in &q1000 {
        let mut l = launch.clone();
        l.wavelength_nm = wl;
        let br = beam_tracer.trace_field(&l).unwrap();
        let c = cmf(Observer::Cie1931_2deg, wl);
        direct_sum[0] += w * br.delivered * c[0];
        direct_sum[1] += w * br.delivered * c[1];
        direct_sum[2] += w * br.delivered * c[2];
    }
    for ch in 0..3 {
        let err = (beam_xyz_1000.total_xyz[ch] - direct_sum[ch]).abs();
        assert!(
            err < 1e-9,
            "M1 quadrature ch {ch}: beam={:.12} vs 1000-pt sum={:.12}, err={err:.3e}",
            beam_xyz_1000.total_xyz[ch],
            direct_sum[ch]
        );
    }

    // 2. Compare M1 beam spectral XYZ against hero-sampled ray XYZ (within 3σ).
    let domain = WavelengthDomain::Spectral(spec_src);
    let imp = HeroImportance::new(
        &domain,
        &HeroDensity::Color {
            observer: Observer::Cie1931_2deg,
        },
    )
    .unwrap();
    let ray_src = StochasticSource::with_axes(Vec3::new(-12.0, 0.0, 1.0), Vec3::x(), Vec3::y(), 550.0)
        .unwrap()
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: 0.5,
            half_y_mm: 0.5,
        })
        .unwrap()
        .with_wavelength(domain)
        .unwrap()
        .with_sequence(Sequence::Sobol);

    let ray_cfg = TraceConfig {
        mode: TraceMode::Deterministic,
        energy_cutoff: 1e-9,
        max_depth: 16,
        ..TraceConfig::default()
    };
    let tracer = Tracer::new(&scene, &ray_cfg);
    let hero_cfg = HeroConfig::for_colour();

    const SEEDS: usize = 16;
    let mut mean = [0.0; 3];
    let mut m2 = [0.0; 3];
    for s in 0..SEEDS {
        let rays = ray_src.sample_hero_batch::<4>(128, 300 + s as u64, &imp).unwrap();
        let res = tracer.trace_hero(&rays, &hero_cfg).unwrap();
        let mut tot = [0.0; 3];
        for r in &res {
            let c = r.total_xyz(Observer::Cie1931_2deg);
            tot[0] += c[0];
            tot[1] += c[1];
            tot[2] += c[2];
        }
        for ch in 0..3 {
            let d = tot[ch] - mean[ch];
            mean[ch] += d / (s + 1) as f64;
            m2[ch] += d * (tot[ch] - mean[ch]);
        }
    }
    for ch in 0..3 {
        let se = (m2[ch] / ((SEEDS - 1) * SEEDS) as f64).sqrt().max(1e-12);
        let z = (mean[ch] - beam_xyz_1000.total_xyz[ch]).abs() / se;
        assert!(
            z < 3.0,
            "M1 vs Hero ch {ch}: hero={:.6} vs beam={:.6}, se={se:.3e}, z={z:.2}",
            mean[ch],
            beam_xyz_1000.total_xyz[ch]
        );
    }
}

#[test]
fn polarized_hero_matches_scalar_and_supports_roulette_and_weight_windows() {
    // 1. Polarization-independent ideal splitters: unpolarized hero matches scalar hero to < 1e-12.
    let mut builder = CascadeBuilder::new(n_glass(1.5), air(), 2.0)
        .unwrap()
        .size(20.0, 6.0)
        .unwrap()
        .coat_faces(Arc::new(IdealCoating::splitter(0.0)));
    for i in 0..4 {
        builder = builder.mirror(
            MirrorSpec::new(
                Vec3::new(-6.0 + 4.0 * i as f64, 0.0, 1.0),
                1.4,
                5.0,
                (0.0, -45.0, 0.0),
                Arc::new(IdealCoating::splitter(0.25)),
            )
            .unwrap(),
        );
    }
    let mut cascade = builder.build().unwrap();
    let det_surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 6.0)).unwrap())
        .with_aperture(Aperture::rectangular(16.0, 6.0));
    cascade.scene.push(
        SceneSurface::new(det_surface, air(), air())
            .with_role(SurfaceRole::Detector)
            .named("eyebox"),
    );

    let domain = d65_domain();
    let imp = HeroImportance::new(
        &domain,
        &HeroDensity::Color {
            observer: Observer::Cie1931_2deg,
        },
    )
    .unwrap();
    let src = StochasticSource::with_axes(Vec3::new(-12.0, 0.0, 1.0), Vec3::x(), Vec3::y(), 550.0)
        .unwrap()
        .with_wavelength(domain.clone())
        .unwrap();
    let rays = src.sample_hero_batch::<4>(16, 99, &imp).unwrap();

    let det_cfg = TraceConfig {
        mode: TraceMode::Deterministic,
        energy_cutoff: 1e-9,
        max_depth: 16,
        ..TraceConfig::default()
    };
    let tracer = Tracer::new(&cascade.scene, &det_cfg);
    let hero_cfg = HeroConfig::for_colour();

    let scalar_res = tracer.trace_hero(&rays, &hero_cfg).unwrap();
    let pol_res = tracer.trace_hero_polarized_unpolarized(&rays, &hero_cfg).unwrap();

    for (sr, [ph, pv]) in scalar_res.iter().zip(pol_res.iter()) {
        let s_xyz = sr.total_xyz(Observer::Cie1931_2deg);
        let p_h = ph.total_xyz(Observer::Cie1931_2deg);
        let p_v = pv.total_xyz(Observer::Cie1931_2deg);
        for ch in 0..3 {
            let diff = (s_xyz[ch] - (p_h[ch] + p_v[ch])).abs();
            assert!(diff < 1e-12, "unpolarized hero vs scalar ch {ch}: diff = {diff:.3e}");
        }
    }

    // 2. M3 weight windows + Russian roulette on coated cascade (scalar & polarized).
    let (coated_scene, det_id) = coated_cascade_scene(false);
    let beam_cfg = BeamConfig::default();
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
    let adj = Arc::new(BeamAdjointImportance::from_launch(&coated_scene, &beam_cfg, &launch, det_id).unwrap());
    let ww = WeightWindowConfig::new(adj);

    let rr_cfg = TraceConfig {
        mode: TraceMode::RussianRoulette,
        cutoff_policy: CutoffPolicy::Roulette,
        energy_cutoff: 1e-6,
        max_depth: 16,
        ..TraceConfig::default()
    };
    let det_tracer = Tracer::new(&coated_scene, &det_cfg);

    let det_batch = src.sample_hero_batch::<4>(64, 500, &imp).unwrap();
    let det_s = det_tracer.trace_hero(&det_batch, &hero_cfg).unwrap();
    let det_p = det_tracer
        .trace_hero_polarized(&det_batch, &JonesVector::linear_horizontal(), &hero_cfg)
        .unwrap();
    let ref_s: f64 = det_s.iter().map(|r| r.total_xyz(Observer::Cie1931_2deg)[1]).sum();
    let ref_p: f64 = det_p.iter().map(|r| r.total_xyz(Observer::Cie1931_2deg)[1]).sum();
    assert!(ref_s > 0.05 && ref_p > 0.05, "ref_s={ref_s}, ref_p={ref_p}");

    let mut mean_s = 0.0;
    let mut mean_p = 0.0;
    const TRIALS: usize = 32;
    for t in 0..TRIALS {
        let mut t_cfg = rr_cfg.clone();
        t_cfg.seed = 7000 + t as u64;
        let tr = Tracer::new(&coated_scene, &t_cfg).with_weight_window(&ww);
        let rs = tr.trace_hero(&det_batch, &hero_cfg).unwrap();
        let rp = tr
            .trace_hero_polarized(&det_batch, &JonesVector::linear_horizontal(), &hero_cfg)
            .unwrap();
        mean_s += rs.iter().map(|r| r.total_xyz(Observer::Cie1931_2deg)[1]).sum::<f64>();
        mean_p += rp.iter().map(|r| r.total_xyz(Observer::Cie1931_2deg)[1]).sum::<f64>();
    }
    mean_s /= TRIALS as f64;
    mean_p /= TRIALS as f64;
    assert!(
        (mean_s - ref_s).abs() / ref_s < 0.05,
        "M3 scalar hero Y: {mean_s:.6} vs det {ref_s:.6}"
    );
    assert!(
        (mean_p - ref_p).abs() / ref_p < 0.05,
        "M3 polarized hero Y: {mean_p:.6} vs det {ref_p:.6}"
    );
}

#[test]
fn hero_determinism_bit_identical_at_1_4_8_threads() {
    let (scene, det) = coated_cascade_scene(true);
    let eyebox = Eyebox::new(det, 8, 4, (-10.0, 10.0), (-4.0, 4.0), 1, 1).unwrap();
    let cfg = TraceConfig {
        mode: TraceMode::RussianRoulette,
        cutoff_policy: CutoffPolicy::Roulette,
        energy_cutoff: 1e-5,
        max_depth: 16,
        seed: 12345,
        ..TraceConfig::default()
    };
    let tracer = Tracer::new(&scene, &cfg);
    let hero_cfg = HeroConfig::for_colour();

    let domain = d65_domain();
    let imp = HeroImportance::new(
        &domain,
        &HeroDensity::Color {
            observer: Observer::Cie1931_2deg,
        },
    )
    .unwrap();
    let src = StochasticSource::with_axes(Vec3::new(-12.0, 0.0, 1.0), Vec3::x(), Vec3::y(), 550.0)
        .unwrap()
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: 0.4,
            half_y_mm: 0.4,
        })
        .unwrap()
        .with_wavelength(domain)
        .unwrap();
    let rays = src.sample_hero_batch::<4>(128, 777, &imp).unwrap();

    let run = |threads: usize| -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
        pool.install(|| {
            let rs = tracer.trace_hero(&rays, &hero_cfg).unwrap();
            let rp = tracer
                .trace_hero_polarized(&rays, &JonesVector::linear_horizontal(), &hero_cfg)
                .unwrap();
            let ms = eyebox.xyz_map_from_hero(&scene, &rs, Observer::Cie1931_2deg).unwrap();
            let mp = eyebox.xyz_map_from_hero(&scene, &rp, Observer::Cie1931_2deg).unwrap();
            (ms.xyz, mp.xyz)
        })
    };

    let (s1, p1) = run(1);
    let (s4, p4) = run(4);
    let (s8, p8) = run(8);

    for i in 0..s1.len() {
        for ch in 0..3 {
            assert_eq!(
                s1[i][ch].to_bits(),
                s4[i][ch].to_bits(),
                "scalar 1 vs 4 threads cell {i} ch {ch}"
            );
            assert_eq!(
                s1[i][ch].to_bits(),
                s8[i][ch].to_bits(),
                "scalar 1 vs 8 threads cell {i} ch {ch}"
            );
            assert_eq!(
                p1[i][ch].to_bits(),
                p4[i][ch].to_bits(),
                "pol 1 vs 4 threads cell {i} ch {ch}"
            );
            assert_eq!(
                p1[i][ch].to_bits(),
                p8[i][ch].to_bits(),
                "pol 1 vs 8 threads cell {i} ch {ch}"
            );
        }
    }
}

/// Builds the dispersive N-SF11 equilateral prism fixture used by hero tests.
fn dispersive_prism_fixture() -> (Scene, usize) {
    let glass = presets().get("N-SF11").unwrap();
    let mut prism = PrismBuilder::new(glass, air(), PrismSection::equilateral(20.0).unwrap())
        .length_mm(20.0)
        .unwrap()
        .build()
        .unwrap();
    let det_surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::from_tilts_deg(Vec3::new(25.0, 4.0, 0.0), 0.0, 90.0, 0.0).unwrap())
        .with_aperture(Aperture::rectangular(25.0, 15.0));
    let det_id = prism.scene.push(
        SceneSurface::new(det_surface, air(), air())
            .with_role(SurfaceRole::Detector)
            .named("prism_detector"),
    );
    (prism.scene, det_id)
}

fn prism_stochastic_source(domain: WavelengthDomain, sequence: Sequence) -> StochasticSource {
    let launch_dir = Vec3::new(0.95, 0.312_249_9, 0.0).normalize();
    StochasticSource::with_axes(Vec3::new(-18.0, 5.0, 0.0), launch_dir, Vec3::z(), 550.0)
        .unwrap()
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: 0.5,
            half_y_mm: 0.5,
        })
        .unwrap()
        .with_wavelength(domain)
        .unwrap()
        .with_sequence(sequence)
}

fn prism_detector_config() -> TraceConfig {
    TraceConfig {
        mode: TraceMode::Deterministic,
        max_depth: 12,
        energy_cutoff: 1e-6,
        ..TraceConfig::default()
    }
}

/// Dispersive N-BK7 slab with a flat entry face and curved spherical exit face
/// (R = -40 mm) plus an absorbing detector at z = 12 mm.
fn dispersive_curved_plate_fixture() -> (Scene, usize) {
    let glass = presets().get("N-BK7").unwrap();
    let mut scene = Scene::new();
    scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()))
                .with_frame(Frame::identity())
                .with_aperture(Aperture::rectangular(12.0, 12.0)),
            air(),
            glass.clone(),
        )
        .named("flat_entry"),
    );
    scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::sphere(-40.0).unwrap()), Arc::new(Refractive::default()))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 4.0)).unwrap())
                .with_aperture(Aperture::rectangular(12.0, 12.0)),
            glass,
            air(),
        )
        .named("curved_outer"),
    );
    let det = scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 12.0)).unwrap())
                .with_aperture(Aperture::rectangular(20.0, 20.0)),
            air(),
            air(),
        )
        .detector()
        .named("curved_eye"),
    );
    (scene, det)
}

fn curved_plate_source(domain: WavelengthDomain, sequence: Sequence) -> StochasticSource {
    StochasticSource::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), 550.0)
        .unwrap()
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: 1.5,
            half_y_mm: 1.5,
        })
        .unwrap()
        .with_wavelength(domain)
        .unwrap()
        .with_sequence(sequence)
}

#[test]
fn monochromatic_hero_differentials_match_scalar_footprints() {
    let wl = 532.0;
    let domain = WavelengthDomain::Fixed(wl);
    let imp = HeroImportance::new(&domain, &HeroDensity::Radiometry).unwrap();
    let hero_cfg = HeroConfig::for_colour();
    let (scene, _det) = dispersive_prism_fixture();
    let det_cfg = prism_detector_config();
    let src = prism_stochastic_source(domain.clone(), Sequence::Pseudo);
    let rays = src.sample_batch(8, 42).unwrap();
    let hero_rays = src.sample_hero_batch::<4>(8, 42, &imp).unwrap();
    let area = 0.01_f64;

    let scalar_tracer = Tracer::new(&scene, &det_cfg).with_differential_cell_area(area);
    let refs = scalar_tracer.trace(&rays).unwrap();
    let hero_s = scalar_tracer.trace_hero(&hero_rays, &hero_cfg).unwrap();
    let jones = JonesVector::linear_horizontal();
    let hero_p = scalar_tracer
        .trace_hero_polarized(&hero_rays, &jones, &hero_cfg)
        .unwrap();

    for i in 0..rays.len() {
        let ref_fps = refs[i].detector_footprints();
        assert_eq!(
            hero_s[i].detector_hits.len(),
            refs[i].detector_hits.len(),
            "ray {i}: hero scalar hit count"
        );
        let hero_fps = hero_s[i].detector_footprints();
        assert_eq!(
            hero_fps.len(),
            hero_s[i].detector_hits.len(),
            "ray {i}: hero scalar fps"
        );
        for (h_idx, ((hh, hf), (rh, &rf))) in hero_s[i]
            .detector_hits
            .iter()
            .zip(hero_fps)
            .zip(refs[i].detector_hits.iter().zip(ref_fps))
            .enumerate()
        {
            assert_eq!(hh.surface, rh.surface, "ray {i} hit {h_idx} surface");
            assert!((hh.point - rh.point).norm() < 1e-12, "ray {i} hit {h_idx} point");
            assert!((hh.weights[0] - rh.energy).abs() < 1e-12, "ray {i} hit {h_idx} energy");
            assert!((hf[0].du - rf.du).norm() < 1e-12, "ray {i} hit {h_idx} scalar du");
            assert!((hf[0].dv - rf.dv).norm() < 1e-12, "ray {i} hit {h_idx} scalar dv");
            assert_eq!(hf[0].folded, rf.folded, "ray {i} hit {h_idx} scalar folded");
            assert_eq!(hf[0].valid, rf.valid, "ray {i} hit {h_idx} scalar valid");
        }

        let pol_fps = hero_p[i].detector_footprints();
        assert_eq!(
            hero_p[i].detector_hits.len(),
            refs[i].detector_hits.len(),
            "ray {i}: hero polarized hit count"
        );
        assert_eq!(pol_fps.len(), hero_p[i].detector_hits.len(), "ray {i}: hero pol fps");
        for (h_idx, (hp_fp, &rf)) in pol_fps.iter().zip(ref_fps).enumerate() {
            assert!((hp_fp[0].du - rf.du).norm() < 1e-12, "ray {i} hit {h_idx} pol du");
            assert!((hp_fp[0].dv - rf.dv).norm() < 1e-12, "ray {i} hit {h_idx} pol dv");
            assert_eq!(hp_fp[0].folded, rf.folded, "ray {i} hit {h_idx} pol folded");
            assert_eq!(hp_fp[0].valid, rf.valid, "ray {i} hit {h_idx} pol valid");
        }
    }
}

#[test]
fn split_hero_footprints_match_per_wavelength_scalar_traces() {
    let (scene, det_id) = dispersive_curved_plate_fixture();
    let det_cfg = prism_detector_config();
    let domain = d65_domain();
    let observer = Observer::Cie1931_2deg;
    let imp = HeroImportance::new(&domain, &HeroDensity::Color { observer }).unwrap();
    let src = curved_plate_source(domain, Sequence::Sobol);
    let hero_cfg = HeroConfig::for_colour();
    let area = 0.02_f64;
    let tracer = Tracer::new(&scene, &det_cfg).with_differential_cell_area(area);
    let rays = src.sample_hero_batch::<4>(8, 77, &imp).unwrap();
    let scalar_hero = tracer.trace_hero(&rays, &hero_cfg).unwrap();
    let jones = JonesVector::linear_horizontal();
    let pol_hero = tracer.trace_hero_polarized(&rays, &jones, &hero_cfg).unwrap();

    assert!(
        scalar_hero.iter().any(|r| r.splits > 0),
        "curved plate must trigger Split"
    );
    let scalar_again = tracer.trace_hero(&rays, &hero_cfg).unwrap();

    let mut saw_distinct = false;
    let mut max_fp_diff = 0.0_f64;
    let mut hit_counts = Vec::new();
    for (i, ray) in rays.iter().enumerate() {
        assert_eq!(
            scalar_hero[i].splits, scalar_again[i].splits,
            "ray {i}: repeat split count"
        );
        let fps = scalar_hero[i].detector_footprints();
        assert_eq!(fps.len(), scalar_hero[i].detector_hits.len());
        let pol_fps = pol_hero[i].detector_footprints();
        assert_eq!(pol_fps.len(), pol_hero[i].detector_hits.len());
        let repeat_fps = scalar_again[i].detector_footprints();
        for (h_idx, _hits) in scalar_hero[i].detector_hits.iter().enumerate() {
            assert!((repeat_fps[h_idx][0].du - fps[h_idx][0].du).norm() < 1e-15);
            assert!((repeat_fps[h_idx][0].dv - fps[h_idx][0].dv).norm() < 1e-15);
        }
        let mut per_ray_fps = Vec::new();
        for (h_idx, (hit, hit_fps)) in scalar_hero[i].detector_hits.iter().zip(fps).enumerate() {
            let active: Vec<usize> = (0..4).filter(|&k| hit.weights[k] > 0.0).collect();
            assert_eq!(active.len(), 1, "ray {i} hit {h_idx}: split child has one active slot");
            let k = active[0];
            let wl = hit.wavelengths_nm[k];
            let orig_k = ray
                .wavelengths
                .wavelengths_nm
                .iter()
                .position(|&w| w.to_bits() == wl.to_bits())
                .expect("hit wavelength is one of the bundle's companions");
            let scalar_ray = taffeta_core::Ray::new(ray.origin, ray.direction, wl, ray.weights[orig_k]).unwrap();
            let ref_res = tracer.trace(&[scalar_ray]).unwrap();
            let ref_fps = ref_res[0].detector_footprints();
            let ref_idx = ref_res[0]
                .detector_hits
                .iter()
                .position(|rh| rh.surface == det_id && (rh.point - hit.point).norm() < 1e-7)
                .unwrap_or_else(|| panic!("ray {i} hit {h_idx}: no matching scalar hit"));
            let ref_hit = &ref_res[0].detector_hits[ref_idx];
            let ref_fp = ref_fps[ref_idx];
            assert!(
                (hit.weights[k] - ref_hit.energy).abs() <= 1e-9 * ref_hit.energy.max(1e-30),
                "ray {i} hit {h_idx} λ={wl}: hero weight {} vs scalar {}",
                hit.weights[k],
                ref_hit.energy
            );
            assert!(
                (hit_fps[k].du - ref_fp.du).norm() < 1e-9,
                "ray {i} hit {h_idx} λ={wl}: hero du {:?} vs scalar {:?}",
                hit_fps[k].du,
                ref_fp.du
            );
            assert!(
                (hit_fps[k].dv - ref_fp.dv).norm() < 1e-9,
                "ray {i} hit {h_idx} λ={wl}: hero dv {:?} vs scalar {:?}",
                hit_fps[k].dv,
                ref_fp.dv
            );
            assert_eq!(hit_fps[k].folded, ref_fp.folded);
            assert_eq!(hit_fps[k].valid, ref_fp.valid);

            // Polarized geometry carries the same footprint as scalar.
            let pol_idx = pol_hero[i]
                .detector_hits
                .iter()
                .position(|ph| ph.surface == hit.surface && (ph.point - hit.point).norm() < 1e-7)
                .unwrap_or_else(|| {
                    panic!(
                        "ray {i} hit {h_idx}: no polarized match for point {:?}; polarized points {:?}",
                        hit.point,
                        pol_hero[i].detector_hits.iter().map(|h| h.point).collect::<Vec<_>>()
                    )
                });
            let pol_hit = &pol_hero[i].detector_hits[pol_idx];
            assert!((pol_hit.point - hit.point).norm() < 1e-12);
            let pol_fp = pol_hero[i].detector_footprints()[pol_idx][k];
            assert!((pol_fp.du - hit_fps[k].du).norm() < 1e-12);
            assert!((pol_fp.dv - hit_fps[k].dv).norm() < 1e-12);
            assert_eq!(pol_fp.folded, hit_fps[k].folded);
            assert_eq!(pol_fp.valid, hit_fps[k].valid);

            per_ray_fps.push(hit_fps[k]);
        }
        for a in 0..per_ray_fps.len() {
            for b in a + 1..per_ray_fps.len() {
                let diff = (per_ray_fps[a].du - per_ray_fps[b].du)
                    .norm()
                    .max((per_ray_fps[a].dv - per_ray_fps[b].dv).norm());
                max_fp_diff = max_fp_diff.max(diff);
                if diff > 1e-10 {
                    saw_distinct = true;
                }
            }
        }
        hit_counts.push(per_ray_fps.len());
    }
    assert!(
        saw_distinct,
        "dispersive curved plate Split footprints must differ across companions; max_diff={max_fp_diff:.3e}, hit_counts={hit_counts:?}"
    );

    let eyebox = Eyebox::new(det_id, 4, 4, (-6.0, 6.0), (-6.0, 6.0), 1, 1).unwrap();
    let est = DifferentialEstimator::new();
    let map = eyebox
        .irradiance_map_hero_differentials(&est, &scene, &scalar_hero)
        .unwrap();
    let mut untracked = scalar_hero
        .iter()
        .find(|r| !r.detector_hits.is_empty())
        .unwrap()
        .clone();
    untracked.detector_footprints = None;
    assert!(
        eyebox
            .irradiance_map_hero_differentials(&est, &scene, &[untracked.clone()])
            .is_err()
    );
    for hit in &mut untracked.detector_hits {
        hit.surface = usize::MAX;
    }
    let empty = eyebox
        .irradiance_map_hero_differentials(&est, &scene, &[untracked])
        .unwrap();
    assert_eq!(empty.energy(), 0.0);
    let hit_energy: f64 = scalar_hero
        .iter()
        .flat_map(|r| r.detector_hits.iter())
        .filter(|h| h.surface == det_id)
        .map(|h| h.total_energy())
        .sum();
    assert!(
        (map.energy_report.hit_energy - hit_energy).abs() <= 1e-10 * hit_energy,
        "hero differential hit energy {} vs detector hits {}",
        map.energy_report.hit_energy,
        hit_energy
    );
    assert_eq!(map.energy_report.invalid_rays, 0);
    let accounted = map.energy() + map.energy_report.outside_energy;
    assert!(
        (accounted - map.energy_report.hit_energy).abs() <= 1e-10 * hit_energy,
        "hero differential energy imbalance: {accounted} vs {}",
        map.energy_report.hit_energy
    );
    let _ = observer;
}

#[test]
fn narrow_laser_lines_product_density_matches_lines_to_xyz() {
    let (scene, _det) = free_space_detector_scene();
    let cfg = TraceConfig::default();
    let tracer = Tracer::new(&scene, &cfg);
    let hero_cfg = HeroConfig::for_colour();

    // 1. Single narrow 0.05 nm FWHM Gaussian line at 532.5 nm (smooth interior of 1 nm CMF interval).
    let single_src = SpectralSource::single(SpectralLine::gaussian(532.5, 0.05, 1.0).unwrap()).unwrap();
    let single_domain = WavelengthDomain::Spectral(single_src);
    let single_imp = HeroImportance::new(
        &single_domain,
        &HeroDensity::Color {
            observer: Observer::Cie1931_2deg,
        },
    )
    .unwrap();
    let src1 = StochasticSource::new(Vec3::zeros(), Vec3::z(), 532.5)
        .unwrap()
        .with_wavelength(single_domain)
        .unwrap()
        .with_sequence(Sequence::Sobol);
    let batch1 = src1.sample_hero_batch::<4>(256, 11, &single_imp).unwrap();
    let res1 = tracer.trace_hero(&batch1, &hero_cfg).unwrap();
    let mut xyz1 = [0.0; 3];
    let mut deliv1 = 0.0;
    for r in &res1 {
        deliv1 += r.total_delivered();
        let c = r.total_xyz(Observer::Cie1931_2deg);
        xyz1[0] += c[0];
        xyz1[1] += c[1];
        xyz1[2] += c[2];
    }
    assert!(
        (deliv1 - 1.0).abs() < 1e-6,
        "0.05 nm single laser delivered flux = {deliv1:.9}"
    );
    let ref1 = lines_to_xyz(&[(532.5, 1.0)], Observer::Cie1931_2deg);
    for ch in 0..3 {
        let err = (xyz1[ch] - ref1[ch]).abs();
        assert!(
            err < 1e-6,
            "0.05 nm single laser ch {ch}: hero={:.9} vs lines_to_xyz={:.9}, err={err:.3e}",
            xyz1[ch],
            ref1[ch]
        );
    }

    // 2. Three-line RGB laser source (0.05 nm FWHM each, weights [1.0, 2.0, 1.5]).
    let raw_w = [1.0, 2.0, 1.5];
    let sum_w: f64 = raw_w.iter().sum();
    let rgb_src = SpectralSource::new(vec![
        SpectralLine::gaussian(450.5, 0.05, raw_w[0]).unwrap(),
        SpectralLine::gaussian(532.5, 0.05, raw_w[1]).unwrap(),
        SpectralLine::gaussian(635.5, 0.05, raw_w[2]).unwrap(),
    ])
    .unwrap();
    let ref3 = lines_to_xyz(
        &[
            (450.5, raw_w[0] / sum_w),
            (532.5, raw_w[1] / sum_w),
            (635.5, raw_w[2] / sum_w),
        ],
        Observer::Cie1931_2deg,
    );

    // 2a. Discrete EqualPower weights sum to 1 and XYZ matches lines_to_xyz to < 1e-6.
    let disc = rgb_src
        .discrete_samples(DiscreteSpacing::EqualPower, SampleAllocation::PerLine(vec![16, 16, 16]))
        .unwrap();
    let w_sum: f64 = disc.iter().map(|&(_, w)| w).sum();
    assert!((w_sum - 1.0).abs() < 1e-14);
    let disc_xyz = lines_to_xyz(&disc, Observer::Cie1931_2deg);
    for ch in 0..3 {
        let err = (disc_xyz[ch] - ref3[ch]).abs();
        assert!(
            err < 1e-6,
            "RGB 0.05 nm discrete ch {ch}: disc={:.9} vs lines_to_xyz={:.9}, err={err:.3e}",
            disc_xyz[ch],
            ref3[ch]
        );
    }

    // 2b. Hero product-density sampling resolves all three 0.05 nm lines with
    //     zero lost mass: sum of X+Y+Z is exact to < 1e-6, and individual X, Y, Z
    //     converge within O(1/N) Sobol boundary quantization (< 2e-5 at 16384x4).
    let rgb_domain = WavelengthDomain::Spectral(rgb_src);
    let rgb_imp = HeroImportance::new(
        &rgb_domain,
        &HeroDensity::Color {
            observer: Observer::Cie1931_2deg,
        },
    )
    .unwrap();
    let src3 = StochasticSource::new(Vec3::zeros(), Vec3::z(), 532.5)
        .unwrap()
        .with_wavelength(rgb_domain)
        .unwrap()
        .with_sequence(Sequence::Sobol);
    let batch3 = src3.sample_hero_batch::<4>(16_384, 22, &rgb_imp).unwrap();
    let res3 = tracer.trace_hero(&batch3, &hero_cfg).unwrap();
    let mut xyz3 = [0.0; 3];
    let mut tot_delivered = 0.0;
    for r in &res3 {
        tot_delivered += r.total_delivered();
        let c = r.total_xyz(Observer::Cie1931_2deg);
        xyz3[0] += c[0];
        xyz3[1] += c[1];
        xyz3[2] += c[2];
    }
    assert!(
        (tot_delivered - 1.0).abs() < 1e-4,
        "RGB laser delivered flux = {tot_delivered:.8} (expected 1.0)"
    );
    let sum_hero = xyz3[0] + xyz3[1] + xyz3[2];
    let sum_ref = ref3[0] + ref3[1] + ref3[2];
    assert!(
        (sum_hero - sum_ref).abs() < 1e-6,
        "RGB 0.05 nm laser X+Y+Z: hero={sum_hero:.9} vs lines_to_xyz={sum_ref:.9}"
    );
    for ch in 0..3 {
        let err = (xyz3[ch] - ref3[ch]).abs();
        assert!(
            err < 2e-5,
            "RGB 0.05 nm laser ch {ch}: hero={:.9} vs lines_to_xyz={:.9}, err={err:.3e}",
            xyz3[ch],
            ref3[ch]
        );
    }
}

/// Builds a 4-facet reflective waveguide array for the drift guard.
fn drift_facet_array_scene() -> (Scene, Vec3, Vec3) {
    let n_plate = 1.75;
    let plate = n_glass(n_plate);
    let sio2: Arc<dyn Material> = Arc::new(Constant::real("SiO2", 1.46));
    let registry = Arc::new(MaterialRegistry::new().with(sio2).with(plate.clone()));
    let facet = out_coupling_facet(1.2 / n_plate).unwrap();
    let coatings: Vec<Arc<dyn Coating>> = (0..4)
        .map(|k| {
            let thick = 25.0 + 10.0 * k as f64;
            Arc::new(NavetteCoating::new(
                LayerStack::new(vec![LayerSpec::new("SiO2", thick)]),
                registry.clone(),
            )) as Arc<dyn Coating>
        })
        .collect();
    let row = FacetRow::new(
        Vec3::new(-4.0, 0.0, 0.75),
        Vec3::x(),
        2.5,
        4,
        facet.normal,
        4.0,
        coatings,
    )
    .unwrap();
    let mut array = FacetArrayBuilder::new(plate, air(), 1.5)
        .unwrap()
        .size(15.0, 4.0)
        .unwrap()
        .row(row)
        .unwrap()
        .build()
        .unwrap();
    let det = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 5.0)).unwrap())
        .with_aperture(Aperture::rectangular(15.0, 4.0));
    array.scene.push(
        SceneSurface::new(det, air(), air())
            .with_role(SurfaceRole::Detector)
            .named("det"),
    );
    let dir = Vec3::new(1.2 / n_plate, 0.0, (1.0 - (1.2 / n_plate).powi(2)).sqrt()).normalize();
    (array.scene, Vec3::new(-8.0, 0.0, 0.2), dir)
}

/// Builds a diffractive expansion plate for the drift guard.
fn drift_expansion_plate_scene() -> (Scene, Vec3, Vec3) {
    let mut plate = SlabBuilder::new(n_glass(1.7), air(), 1.0)
        .unwrap()
        .size(15.0, 5.0)
        .unwrap()
        .region(
            Face::Bottom,
            GratingSpec::with_table(
                Aperture::rectangular(2.0, 2.0).decentered(-8.0, 0.0),
                0.000_400,
                0.0,
                vec![(1, 0.6)],
            )
            .unwrap(),
        )
        .region(
            Face::Top,
            GratingSpec::with_table(
                Aperture::rectangular(6.0, 3.0).decentered(4.0, 0.0),
                0.000_400,
                0.0,
                vec![(-1, 0.25)],
            )
            .unwrap(),
        )
        .build()
        .unwrap();
    let det = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::translation(Vec3::new(4.0, 0.0, 5.0)).unwrap())
        .with_aperture(Aperture::rectangular(10.0, 5.0));
    plate.scene.push(
        SceneSurface::new(det, air(), air())
            .with_role(SurfaceRole::Detector)
            .named("det"),
    );
    (plate.scene, Vec3::new(-8.0, 0.0, -2.0), Vec3::z())
}

/// Drift guard: verifies that monochromatic hero tracing (`WavelengthDomain::Fixed`)
/// matches `Tracer::trace` and `Tracer::trace_polarized` to `1e-12` on four
/// distinct fixtures (cascade, facet array, expansion plate, prism) in both
/// Deterministic and RussianRoulette modes.
#[test]
fn monochromatic_hero_drift_guard_across_four_fixtures() {
    let wl = 532.0;
    let domain = WavelengthDomain::Fixed(wl);
    let imp = HeroImportance::new(&domain, &HeroDensity::Radiometry).unwrap();
    let hero_cfg = HeroConfig::for_colour();

    // Fixture 1: Partial-mirror cascade (NavetteCoating).
    let (cas_scene, _cas_det) = coated_cascade_scene(false);
    // Fixture 2: 4-facet reflective array (NavetteCoating).
    let (fac_scene, fac_orig, fac_dir) = drift_facet_array_scene();
    // Fixture 3: Diffractive expansion plate (SlabBuilder + GuidedGrating).
    let (exp_scene, exp_orig, exp_dir) = drift_expansion_plate_scene();
    // Fixture 4: Dispersive N-SF11 equilateral prism.
    let mut prism = PrismBuilder::new(
        presets().get("N-SF11").unwrap(),
        air(),
        PrismSection::equilateral(20.0).unwrap(),
    )
    .length_mm(20.0)
    .unwrap()
    .build()
    .unwrap();
    let pdet = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::from_tilts_deg(Vec3::new(25.0, 4.0, 0.0), 0.0, 90.0, 0.0).unwrap())
        .with_aperture(Aperture::rectangular(25.0, 15.0));
    prism.scene.push(
        SceneSurface::new(pdet, air(), air())
            .with_role(SurfaceRole::Detector)
            .named("pdet"),
    );

    let fixtures: [(&str, &Scene, Vec3, Vec3); 4] = [
        ("cascade", &cas_scene, Vec3::new(-12.0, 0.0, 1.0), Vec3::x()),
        ("facet_array", &fac_scene, fac_orig, fac_dir),
        ("expansion_plate", &exp_scene, exp_orig, exp_dir),
        (
            "prism",
            &prism.scene,
            Vec3::new(-18.0, 5.0, 0.0),
            Vec3::new(0.95, 0.312_249_9, 0.0).normalize(),
        ),
    ];

    let det_cfg = TraceConfig {
        mode: TraceMode::Deterministic,
        energy_cutoff: 1e-8,
        max_depth: 24,
        ..TraceConfig::default()
    };

    for (name, scene, origin, dir) in fixtures {
        let src = StochasticSource::new(origin, dir, wl)
            .unwrap()
            .with_wavelength(domain.clone())
            .unwrap();
        let rays = src.sample_batch(8, 42).unwrap();
        let hero_rays = src.sample_hero_batch::<4>(8, 42, &imp).unwrap();

        // 1. Deterministic scalar & polarized exact match to 1e-12.
        let tracer = Tracer::new(scene, &det_cfg);
        let ref_s = tracer.trace(&rays).unwrap();
        let hero_s = tracer.trace_hero(&hero_rays, &hero_cfg).unwrap();
        let jones = JonesVector::linear_horizontal();
        let ref_p = tracer.trace_polarized(&rays, &jones).unwrap();
        let hero_p = tracer.trace_hero_polarized(&hero_rays, &jones, &hero_cfg).unwrap();

        for i in 0..rays.len() {
            assert!(
                (hero_s[i].delivered[0] - ref_s[i].delivered).abs() < 1e-12,
                "{name} scalar delivered ray {i}: hero={} vs ref={}",
                hero_s[i].delivered[0],
                ref_s[i].delivered
            );
            assert!(
                (hero_s[i].absorbed[0] - ref_s[i].absorbed).abs() < 1e-12,
                "{name} scalar absorbed"
            );
            assert!((hero_s[i].edge[0] - ref_s[i].edge).abs() < 1e-12, "{name} scalar edge");
            assert!(
                (hero_s[i].cutoff[0] - ref_s[i].cutoff).abs() < 1e-12,
                "{name} scalar cutoff"
            );
            assert!(
                (hero_s[i].escaped[0] - ref_s[i].escaped).abs() < 1e-12,
                "{name} scalar escaped"
            );
            assert_eq!(
                hero_s[i].detector_hits.len(),
                ref_s[i].detector_hits.len(),
                "{name} scalar hit count"
            );
            for (hh, rh) in hero_s[i].detector_hits.iter().zip(ref_s[i].detector_hits.iter()) {
                assert_eq!(hh.surface, rh.surface);
                assert!((hh.point - rh.point).norm() < 1e-12, "{name} scalar hit point");
                assert!((hh.weights[0] - rh.energy).abs() < 1e-12, "{name} scalar hit energy");
                assert_eq!(hh.tir_count, rh.tir_count);
                assert_eq!(hh.depth, rh.depth);
            }

            assert!(
                (hero_p[i].delivered[0] - ref_p[i].trace.delivered).abs() < 1e-12,
                "{name} pol delivered ray {i}: hero={} vs ref={}",
                hero_p[i].delivered[0],
                ref_p[i].trace.delivered
            );
            assert!(
                (hero_p[i].absorbed[0] - ref_p[i].trace.absorbed).abs() < 1e-12,
                "{name} pol absorbed"
            );
            assert!(
                (hero_p[i].edge[0] - ref_p[i].trace.edge).abs() < 1e-12,
                "{name} pol edge"
            );
            assert!(
                (hero_p[i].cutoff[0] - ref_p[i].trace.cutoff).abs() < 1e-12,
                "{name} pol cutoff"
            );
            assert!(
                (hero_p[i].escaped[0] - ref_p[i].trace.escaped).abs() < 1e-12,
                "{name} pol escaped"
            );
            assert_eq!(
                hero_p[i].detector_hits.len(),
                ref_p[i].trace.detector_hits.len(),
                "{name} pol hit count"
            );
            for (hh, rh) in hero_p[i].detector_hits.iter().zip(ref_p[i].trace.detector_hits.iter()) {
                assert_eq!(hh.surface, rh.surface);
                assert!((hh.point - rh.point).norm() < 1e-12, "{name} pol hit point");
                assert!((hh.weights[0] - rh.energy).abs() < 1e-12, "{name} pol hit energy");
            }
        }

        // 2. RussianRoulette unbiased agreement (within 3.5σ) + ledger closure to 1e-11.
        let det_deliv_s: f64 = ref_s.iter().map(|r| r.delivered).sum();
        let det_deliv_p: f64 = ref_p.iter().map(|r| r.trace.delivered).sum();
        const TRIALS: usize = 128;
        let mut mean_s = 0.0;
        let mut m2_s = 0.0;
        let mut mean_p = 0.0;
        let mut m2_p = 0.0;
        for t in 0..TRIALS {
            let rr_cfg = TraceConfig {
                mode: TraceMode::RussianRoulette,
                cutoff_policy: CutoffPolicy::Roulette,
                energy_cutoff: 1e-6,
                max_depth: 24,
                seed: 5000 + t as u64,
                ..TraceConfig::default()
            };
            let rr_tracer = Tracer::new(scene, &rr_cfg);
            let hs = rr_tracer.trace_hero(&hero_rays, &hero_cfg).unwrap();
            let hp = rr_tracer.trace_hero_polarized(&hero_rays, &jones, &hero_cfg).unwrap();
            for r in &hs {
                let acct =
                    r.delivered[0] + r.absorbed[0] + r.edge[0] + r.cutoff[0] + r.escaped[0] + r.roulette_adjustment[0];
                assert!((r.input[0] - acct).abs() < 1e-11, "{name} rr scalar ledger imbalance");
            }
            for r in &hp {
                let acct =
                    r.delivered[0] + r.absorbed[0] + r.edge[0] + r.cutoff[0] + r.escaped[0] + r.roulette_adjustment[0];
                assert!((r.input[0] - acct).abs() < 1e-11, "{name} rr pol ledger imbalance");
            }
            let ds: f64 = hs.iter().map(|r| r.delivered[0]).sum();
            let dp: f64 = hp.iter().map(|r| r.delivered[0]).sum();
            let k = (t + 1) as f64;
            let delta_s = ds - mean_s;
            mean_s += delta_s / k;
            m2_s += delta_s * (ds - mean_s);
            let delta_p = dp - mean_p;
            mean_p += delta_p / k;
            m2_p += delta_p * (dp - mean_p);
        }
        let se_s = (m2_s / ((TRIALS - 1) * TRIALS) as f64).sqrt().max(1e-12);
        let se_p = (m2_p / ((TRIALS - 1) * TRIALS) as f64).sqrt().max(1e-12);
        if det_deliv_s > 1e-4 {
            let z_s = (mean_s - det_deliv_s).abs() / se_s;
            assert!(
                z_s < 3.5,
                "{name} rr scalar mean {mean_s:.6} vs det {det_deliv_s:.6}, se={se_s:.4e}, z={z_s:.2}"
            );
        }
        if det_deliv_p > 1e-4 {
            let z_p = (mean_p - det_deliv_p).abs() / se_p;
            assert!(
                z_p < 3.5,
                "{name} rr pol mean {mean_p:.6} vs det {det_deliv_p:.6}, se={se_p:.4e}, z={z_p:.2}"
            );
        }
    }
}

/// Computes the true per-cell RMS CIEDE2000 colour error between `est` and
/// `reference` over all non-dark cells of `reference`, converting both maps to
/// CIELAB against the same white point (`mean_ref`).
fn delta_e00_rms(est: &XyzMap, reference: &XyzMap) -> f64 {
    let mean_ref = {
        let mut sum = [0.0; 3];
        let mut cnt = 0usize;
        for c in &reference.xyz {
            if c[1] > 1e-9 {
                sum[0] += c[0];
                sum[1] += c[1];
                sum[2] += c[2];
                cnt += 1;
            }
        }
        [sum[0] / cnt as f64, sum[1] / cnt as f64, sum[2] / cnt as f64]
    };
    let dmap = est.delta_e2000_against(reference, mean_ref).unwrap();
    let mut sq = 0.0;
    let mut n = 0usize;
    for v in dmap.values.into_iter().flatten() {
        sq += v * v;
        n += 1;
    }
    if n == 0 { 0.0 } else { (sq / n as f64).sqrt() }
}

#[allow(clippy::too_many_arguments)]
fn hero_n_sweep_one<const N: usize>(
    tracer: &Tracer<'_>,
    src: &StochasticSource,
    imp: &HeroImportance,
    hero_cfg: &HeroConfig,
    observer: Observer,
    exact_xy: [f64; 2],
) -> (f64, f64, f64, f64) {
    // Median/range of tracing a fixed pre-sampled 16384-bundle batch, 7 repeats.
    let batch = src.sample_hero_batch::<N>(16384, 4242, imp).unwrap();
    let mut times = Vec::with_capacity(7);
    for _ in 0..7 {
        let t = Instant::now();
        let res = tracer.trace_hero(&batch, hero_cfg).unwrap();
        times.push(t.elapsed().as_secs_f64() * 1e3);
        std::hint::black_box(&res);
    }
    times.sort_by(f64::total_cmp);
    let (median, lo, hi) = (times[3], times[0], times[6]);

    // RMS chromaticity error over 64 independent 256-bundle batches.
    const SEEDS: u64 = 64;
    const BUNDLES: usize = 256;
    let mut sq = 0.0;
    for s in 0..SEEDS {
        let batch = src.sample_hero_batch::<N>(BUNDLES, 1000 + s, imp).unwrap();
        let res = tracer.trace_hero(&batch, hero_cfg).unwrap();
        let mut tot = [0.0; 3];
        for r in &res {
            let c = r.total_xyz(observer);
            tot[0] += c[0];
            tot[1] += c[1];
            tot[2] += c[2];
        }
        let cxy = xy(tot);
        sq += (cxy[0] - exact_xy[0]).powi(2) + (cxy[1] - exact_xy[1]).powi(2);
    }
    let rms_xy = (sq / SEEDS as f64).sqrt();
    (median, lo, hi, rms_xy)
}

#[test]
#[ignore = "release benchmark: Hero N = 2, 4, 8 sweep (timing median/range + D65 xy RMS)"]
fn bench_hero_n_sweep_2_4_8() {
    let (scene, _det) = free_space_detector_scene();
    let cfg = TraceConfig::default();
    let tracer = Tracer::new(&scene, &cfg);
    let hero_cfg = HeroConfig::for_colour();
    let domain = d65_domain();
    let observer = Observer::Cie1931_2deg;
    let imp = HeroImportance::new(&domain, &HeroDensity::Color { observer }).unwrap();
    let src = StochasticSource::new(Vec3::zeros(), Vec3::z(), 550.0)
        .unwrap()
        .with_wavelength(domain)
        .unwrap()
        .with_sequence(Sequence::Sobol);
    let (d65_wl, d65_spd) = illuminant_d65();
    let exact_xyz = taffeta_color::spectrum_to_xyz(d65_wl, d65_spd, observer).unwrap();
    let exact_xy = xy(exact_xyz);

    let (m2, lo2, hi2, rms2) = hero_n_sweep_one::<2>(&tracer, &src, &imp, &hero_cfg, observer, exact_xy);
    let (m4, lo4, hi4, rms4) = hero_n_sweep_one::<4>(&tracer, &src, &imp, &hero_cfg, observer, exact_xy);
    let (m8, lo8, hi8, rms8) = hero_n_sweep_one::<8>(&tracer, &src, &imp, &hero_cfg, observer, exact_xy);
    println!(
        "HERO_N_SWEEP | N2 trace_ms={m2:.3}[{lo2:.3}..{hi2:.3}] rms_xy={rms2:.3e} | \
         N4 trace_ms={m4:.3}[{lo4:.3}..{hi4:.3}] rms_xy={rms4:.3e} | \
         N8 trace_ms={m8:.3}[{lo8:.3}..{hi8:.3}] rms_xy={rms8:.3e}"
    );
}

#[test]
#[ignore = "release benchmark: fair 6-way D65 comparison (Sobol & Pseudo x Hero+Product, Single+Product, Single+Uniform)"]
fn bench_d65_sample_ratio() {
    let (scene, _det) = free_space_detector_scene();
    let cfg = TraceConfig::default();
    let tracer = Tracer::new(&scene, &cfg);
    let hero_cfg = HeroConfig::for_colour();

    let domain = d65_domain();
    let d65_spec = d65_spectrum();
    let imp = HeroImportance::new(
        &domain,
        &HeroDensity::Color {
            observer: Observer::Cie1931_2deg,
        },
    )
    .unwrap();

    let (d65_wl, d65_spd) = illuminant_d65();
    let exact_xyz = taffeta_color::spectrum_to_xyz(d65_wl, d65_spd, Observer::Cie1931_2deg).unwrap();
    let exact_xy = xy(exact_xyz);
    println!("D65_EXACT: xy=({:.6}, {:.6})", exact_xy[0], exact_xy[1]);

    const SEEDS: u64 = 64;
    let counts = [64usize, 256, 1024, 4096, 16384, 65536];

    for (seq_name, seq) in [("Sobol", Sequence::Sobol), ("Pseudo", Sequence::Pseudo)] {
        let src_prod = StochasticSource::new(Vec3::zeros(), Vec3::z(), 550.0)
            .unwrap()
            .with_wavelength(domain.clone())
            .unwrap()
            .with_sequence(seq);
        let src_unif = StochasticSource::new(Vec3::zeros(), Vec3::z(), 550.0)
            .unwrap()
            .with_wavelength(WavelengthDomain::Band {
                min_nm: 360.0,
                max_nm: 830.0,
            })
            .unwrap()
            .with_sequence(seq);

        for &n in &counts {
            let mut sq_hero = 0.0;
            let mut sq_single_prod = 0.0;
            let mut sq_single_unif = 0.0;

            for s in 0..SEEDS {
                // (a) Hero N=4 + product density.
                let batch_h = src_prod.sample_hero_batch::<4>(n, 1000 + s, &imp).unwrap();
                let res_h = tracer.trace_hero(&batch_h, &hero_cfg).unwrap();
                let mut tot_h = [0.0; 3];
                for r in &res_h {
                    let c = r.total_xyz(Observer::Cie1931_2deg);
                    tot_h[0] += c[0];
                    tot_h[1] += c[1];
                    tot_h[2] += c[2];
                }
                let xy_h = xy(tot_h);
                let dh = (xy_h[0] - exact_xy[0]).hypot(xy_h[1] - exact_xy[1]);
                sq_hero += dh * dh;

                // (b) Single λ (N=1) + product density.
                let batch_p = src_prod.sample_hero_batch::<1>(n, 1000 + s, &imp).unwrap();
                let mut tot_p = [0.0; 3];
                for ray in &batch_p {
                    let c = cmf(Observer::Cie1931_2deg, ray.wavelengths.wavelengths_nm[0]);
                    tot_p[0] += ray.weights[0] * c[0];
                    tot_p[1] += ray.weights[0] * c[1];
                    tot_p[2] += ray.weights[0] * c[2];
                }
                let xy_p = xy(tot_p);
                let dp = (xy_p[0] - exact_xy[0]).hypot(xy_p[1] - exact_xy[1]);
                sq_single_prod += dp * dp;

                // (c) Single λ (N=1) + uniform 360..830 nm.
                let batch_u = src_unif.sample_batch(n, 1000 + s).unwrap();
                let mut tot_u = [0.0; 3];
                for ray in &batch_u {
                    let w = ray.energy * d65_spec.pdf(ray.wavelength_nm) * (830.0 - 360.0);
                    let c = cmf(Observer::Cie1931_2deg, ray.wavelength_nm);
                    tot_u[0] += w * c[0];
                    tot_u[1] += w * c[1];
                    tot_u[2] += w * c[2];
                }
                let xy_u = xy(tot_u);
                let du = (xy_u[0] - exact_xy[0]).hypot(xy_u[1] - exact_xy[1]);
                sq_single_unif += du * du;
            }

            let rms_h = (sq_hero / SEEDS as f64).sqrt();
            let rms_p = (sq_single_prod / SEEDS as f64).sqrt();
            let rms_u = (sq_single_unif / SEEDS as f64).sqrt();
            println!(
                "D65_{seq_name}_N={n:5}: hero4+prod={rms_h:.4e} | single1+prod={rms_p:.4e} | single1+unif={rms_u:.4e}"
            );
        }
    }
}

/// Helper running a 3-way (or 4-way with Split & Terminate) equal-time
/// variance benchmark against a 10^7-ray reference using true per-cell ΔE00.
fn run_cascade_variance_bench(label: &str, scene: &Scene, det: usize, origin: Vec3, dir: Vec3, run_terminate: bool) {
    let eyebox = Eyebox::new(det, 8, 2, (-8.0, 8.0), (-3.0, 3.0), 1, 1).unwrap();
    let domain = d65_domain();
    let imp = HeroImportance::new(
        &domain,
        &HeroDensity::Color {
            observer: Observer::Cie1931_2deg,
        },
    )
    .unwrap();

    let src = StochasticSource::with_axes(origin, dir, Vec3::y(), 550.0)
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
        .with_wavelength(domain)
        .unwrap()
        .with_sequence(Sequence::Sobol);

    let cfg = TraceConfig {
        mode: TraceMode::Deterministic,
        energy_cutoff: 1e-6,
        max_depth: 16,
        ..TraceConfig::default()
    };
    let tracer = Tracer::new(scene, &cfg);

    // 1. Build 10^7-ray reference (500 batches × 20,000 rays = 10,000,000 rays).
    let t_ref = Instant::now();
    let mut ref_xyz = vec![[0.0; 3]; eyebox.bins_x * eyebox.bins_y];
    const REF_BATCHES: usize = 500;
    const REF_PER_BATCH: usize = 20_000;
    for b in 0..REF_BATCHES {
        let rays = src.sample_batch(REF_PER_BATCH, 900_000 + b as u64).unwrap();
        let wls: Vec<f64> = rays.iter().map(|r| r.wavelength_nm).collect();
        let res = tracer.trace(&rays).unwrap();
        let map = eyebox
            .xyz_map_from_hits(scene, &res, &wls, Observer::Cie1931_2deg)
            .unwrap();
        for (acc, c) in ref_xyz.iter_mut().zip(map.xyz.iter()) {
            acc[0] += c[0] / REF_BATCHES as f64;
            acc[1] += c[1] / REF_BATCHES as f64;
            acc[2] += c[2] / REF_BATCHES as f64;
        }
    }
    let ref_map = XyzMap::from_xyz(eyebox.bins_x, eyebox.bins_y, ref_xyz).unwrap();
    println!(
        "{label}_REF_1E7: total_rays={}, elapsed={:.2}s",
        REF_BATCHES * REF_PER_BATCH,
        t_ref.elapsed().as_secs_f64()
    );

    // 2. Measure per-ray timing to match wall-clock time across all methods.
    let n_hero = 1024usize;
    let hero_split = HeroConfig::for_colour();
    let hero_term = HeroConfig::for_flux();

    let t0 = Instant::now();
    let warm_h = src.sample_hero_batch::<4>(n_hero, 1, &imp).unwrap();
    let _ = tracer.trace_hero(&warm_h, &hero_split).unwrap();
    let dt_split = t0.elapsed().as_secs_f64();

    let t1 = Instant::now();
    let warm_i = src.sample_batch(n_hero, 1).unwrap();
    let _ = tracer.trace(&warm_i).unwrap();
    let dt_indep = t1.elapsed().as_secs_f64();

    let n_indep = ((n_hero as f64 * (dt_split / dt_indep)).round() as usize).max(n_hero);

    const SEEDS: usize = 32;
    let mut sq_split = 0.0;
    let mut sq_term = 0.0;
    let mut sq_prod1 = 0.0;
    let mut sq_src1 = 0.0;
    let mut t_split = 0.0;
    let mut t_term = 0.0;
    let mut t_prod1 = 0.0;
    let mut t_src1 = 0.0;
    let mut terms_count = 0u64;

    for s in 0..SEEDS {
        // (a) Hero N=4 + product density (Split).
        let ts = Instant::now();
        let rh = src.sample_hero_batch::<4>(n_hero, 5000 + s as u64, &imp).unwrap();
        let res_h = tracer.trace_hero(&rh, &hero_split).unwrap();
        terms_count += res_h.iter().map(|r| u64::from(r.terminations)).sum::<u64>();
        let map_h = eyebox.xyz_map_from_hero(scene, &res_h, Observer::Cie1931_2deg).unwrap();
        t_split += ts.elapsed().as_secs_f64();
        let de = delta_e00_rms(&map_h, &ref_map);
        sq_split += de * de;

        // (a2) Hero N=4 + product density (Terminate), if requested.
        if run_terminate {
            let tt = Instant::now();
            let rt = src.sample_hero_batch::<4>(n_hero, 5000 + s as u64, &imp).unwrap();
            let res_t = tracer.trace_hero(&rt, &hero_term).unwrap();
            let map_t = eyebox.xyz_map_from_hero(scene, &res_t, Observer::Cie1931_2deg).unwrap();
            t_term += tt.elapsed().as_secs_f64();
            let de_t = delta_e00_rms(&map_t, &ref_map);
            sq_term += de_t * de_t;
        }

        // (b) Independent single λ (N=1) + product density.
        let tp = Instant::now();
        let rp = src.sample_hero_batch::<1>(n_indep, 6000 + s as u64, &imp).unwrap();
        let res_p = tracer.trace_hero(&rp, &hero_split).unwrap();
        let map_p = eyebox.xyz_map_from_hero(scene, &res_p, Observer::Cie1931_2deg).unwrap();
        t_prod1 += tp.elapsed().as_secs_f64();
        let de_p = delta_e00_rms(&map_p, &ref_map);
        sq_prod1 += de_p * de_p;

        // (c) Independent single λ (N=1) + source density S(λ).
        let ti = Instant::now();
        let ri = src.sample_batch(n_indep, 7000 + s as u64).unwrap();
        let wls_i: Vec<f64> = ri.iter().map(|r| r.wavelength_nm).collect();
        let res_i = tracer.trace(&ri).unwrap();
        let map_i = eyebox
            .xyz_map_from_hits(scene, &res_i, &wls_i, Observer::Cie1931_2deg)
            .unwrap();
        t_src1 += ti.elapsed().as_secs_f64();
        let de_i = delta_e00_rms(&map_i, &ref_map);
        sq_src1 += de_i * de_i;
    }

    let var_split = sq_split / SEEDS as f64;
    let var_prod1 = sq_prod1 / SEEDS as f64;
    let var_src1 = sq_src1 / SEEDS as f64;

    let fom_split_vs_src = (var_src1 * t_src1) / (var_split * t_split);
    let fom_prod1_vs_src = (var_src1 * t_src1) / (var_prod1 * t_prod1);
    let fom_split_vs_prod1 = (var_prod1 * t_prod1) / (var_split * t_split);

    println!(
        "{label}: hero4_split(n={n_hero}, {:.2}ms) rms_dE00={:.5} (terms/ray={:.2}) | \
         single1_prod(n={n_indep}, {:.2}ms) rms_dE00={:.5} | \
         single1_src(n={n_indep}, {:.2}ms) rms_dE00={:.5} | \
         FoM(hero/src)={fom_split_vs_src:.2}x | FoM(prod1/src)={fom_prod1_vs_src:.2}x | FoM(hero/prod1)={fom_split_vs_prod1:.2}x",
        t_split * 1e3 / SEEDS as f64,
        var_split.sqrt(),
        terms_count as f64 / (SEEDS * n_hero) as f64,
        t_prod1 * 1e3 / SEEDS as f64,
        var_prod1.sqrt(),
        t_src1 * 1e3 / SEEDS as f64,
        var_src1.sqrt(),
    );
    if run_terminate {
        let var_term = sq_term / SEEDS as f64;
        let fom_term_vs_src = (var_src1 * t_src1) / (var_term * t_term);
        let fom_term_vs_prod1 = (var_prod1 * t_prod1) / (var_term * t_term);
        println!(
            "{label}_TERMINATE: hero4_term(n={n_hero}, {:.2}ms) rms_dE00={:.5} | \
             FoM(term/src)={fom_term_vs_src:.2}x | FoM(term/prod1)={fom_term_vs_prod1:.2}x",
            t_term * 1e3 / SEEDS as f64,
            var_term.sqrt(),
        );
    }
}

#[test]
#[ignore = "release benchmark: decomposed equal-time ΔE00 variance on non-dispersive coated cascade"]
fn bench_variance_equal_time_cascade_delta_e00() {
    let (scene, det) = coated_cascade_scene(false);
    run_cascade_variance_bench(
        "NON_DISPERSIVE_CASCADE",
        &scene,
        det,
        Vec3::new(-12.0, 0.0, 1.0),
        Vec3::x(),
        false,
    );
}

#[test]
#[ignore = "release benchmark: equal-time ΔE00 variance on dispersive N-BK7 cascade (Split & Terminate)"]
fn bench_variance_dispersive_cascade_delta_e00() {
    let (scene, det) = coated_cascade_scene(true);
    // Case A: Guided inside dispersive N-BK7 slab (survives all 4 mirror reflections, separates only at top-face exit).
    run_cascade_variance_bench(
        "DISPERSIVE_GUIDED_CASCADE",
        &scene,
        det,
        Vec3::new(-12.0, 0.0, 1.0),
        Vec3::x(),
        true,
    );

    // Case B: Refracts at entry (N-SF11 equilateral prism: every bundle separates on the first face!).
    let glass = presets().get("N-SF11").unwrap();
    let section = PrismSection::equilateral(20.0).unwrap();
    let mut prism = PrismBuilder::new(glass, air(), section)
        .length_mm(20.0)
        .unwrap()
        .build()
        .unwrap();
    let pdet = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::from_tilts_deg(Vec3::new(25.0, 4.0, 0.0), 0.0, 90.0, 0.0).unwrap())
        .with_aperture(Aperture::rectangular(25.0, 15.0));
    let pdet_id = prism.scene.push(
        SceneSurface::new(pdet, air(), air())
            .with_role(SurfaceRole::Detector)
            .named("prism_det"),
    );
    let launch_dir = Vec3::new(0.95, 0.312_249_9, 0.0).normalize();
    run_cascade_variance_bench(
        "DISPERSIVE_ENTRY_PRISM",
        &prism.scene,
        pdet_id,
        Vec3::new(-18.0, 5.0, 0.0),
        launch_dir,
        true,
    );
}

// ---------------------------------------------------------------------------
// F7: hero widths on a real waveguide scene.
// ---------------------------------------------------------------------------

type HeroRun<'a> = Box<dyn Fn() -> Vec<f64> + Send + Sync + 'a>;

/// The batch of `N`-wavelength bundles of the F7 hero bench, ready to trace.
/// The result of a run is the total XYZ per bundle, the interactions per
/// bundle and the energy dropped by the cutoff per bundle.
fn f7_hero_run<'a, const N: usize>(
    tracer: &'a Tracer<'a>,
    src: &StochasticSource,
    imp: &HeroImportance,
    bundles: usize,
) -> (HeroRun<'a>, Box<dyn Fn() -> f64 + Send + Sync + 'a>) {
    let batch = src.sample_hero_batch::<N>(bundles, 4242, imp).unwrap();
    let again = batch.clone();
    let hero = HeroConfig::for_colour();
    let answer = Box::new(move || {
        let res = tracer.trace_hero(&again, &hero).unwrap();
        let mut sum = [0.0; 5];
        for r in &res {
            let c = r.total_xyz(Observer::Cie1931_2deg);
            for k in 0..3 {
                sum[k] += c[k] / res.len() as f64;
            }
            sum[3] += f64::from(r.interactions) / res.len() as f64;
            sum[4] += r.cutoff.iter().sum::<f64>() / res.len() as f64;
        }
        sum.to_vec()
    });
    let time = Box::new(move || time_ms(|| tracer.trace_hero(&batch, &hero).unwrap()).0);
    (answer, time)
}

#[test]
#[ignore = "F7 bench: run alone, in release"]
fn f7_hero_n_on_a_waveguide() {
    let domain = d65_domain();
    let imp = HeroImportance::new(
        &domain,
        &HeroDensity::Color {
            observer: Observer::Cie1931_2deg,
        },
    )
    .unwrap();
    let src = StochasticSource::with_axes(Vec3::new(-12.0, 0.0, 1.0), Vec3::x(), Vec3::y(), 550.0)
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
        .with_wavelength(domain)
        .unwrap()
        .with_sequence(Sequence::Sobol);
    // The cutoff is an absolute weight. A split child carries about 1/N of its
    // bundle's launch weight, so a cutoff that suits N = 2 drops light at
    // N = 8 (13 % of the input at 1e-6 here). This one drops none.
    let cfg = TraceConfig {
        energy_cutoff: 1e-9,
        max_depth: 16,
        ..TraceConfig::default()
    };
    let bundles = 8192;
    for (glass, dispersive) in [("flat_index", false), ("n_bk7", true)] {
        let (scene, _det) = coated_cascade_scene(dispersive);
        let tracer = Tracer::new(&scene, &cfg);
        let widths = [
            (2, f7_hero_run::<2>(&tracer, &src, &imp, bundles)),
            (4, f7_hero_run::<4>(&tracer, &src, &imp, bundles)),
            (8, f7_hero_run::<8>(&tracer, &src, &imp, bundles)),
        ];
        // Each width is an estimate of the same colour from the same rays.
        let answers: Vec<Vec<f64>> = widths.iter().map(|(_, (answer, _))| answer()).collect();
        for ((n, _), got) in widths.iter().zip(&answers) {
            println!(
                "check: {glass} N={n} XYZ per bundle=({:.6e}, {:.6e}, {:.6e}) interactions per bundle={:.1}",
                got[0], got[1], got[2], got[3]
            );
            assert_eq!(got[4], 0.0, "{glass} N={n} dropped by the cutoff");
            for k in 0..3 {
                let want = answers[1][k];
                assert!(
                    (got[k] - want).abs() <= 1e-3 * answers[1][1],
                    "{glass} N={n} channel {k}: {} vs {want}",
                    got[k]
                );
            }
        }
        for threads in [1, 0] {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
            let count = pool.current_num_threads();
            pool.install(|| {
                let variants: Vec<Variant<'_>> = widths
                    .iter()
                    .map(|(n, (_, time))| (format!("N{n}"), Box::new(time) as Box<dyn FnMut() -> f64 + Send>))
                    .collect();
                interleave(&format!("hero_{glass} bundles={bundles} threads={count}"), 7, variants);
            });
        }
    }
}
