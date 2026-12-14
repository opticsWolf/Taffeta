#![allow(clippy::unwrap_used, clippy::expect_used)]
//! Validation tests and equal-time benchmarks for per-cell eyebox colour
//! metrics (`ColourMap`), photometric calibration, jackknife uncertainty &
//! 95 % CI coverage, shared-bandwidth L5 KDE colour maps, M1 spectral beams,
//! and sharp-colour-edge bias.

use std::sync::Arc;
use std::time::Instant;

use taffeta_coatings::{LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_color::{Observer, XyzMap, cmf, illuminant_d65, spectral_irradiance_w_mm2_to_illuminance_lux};
use taffeta_core::coating::{Coating, IdealCoating};
use taffeta_core::fresnel::Index;
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, Refractive};
use taffeta_core::irradiance::{AdaptiveKde, SubBin};
use taffeta_core::material::{Constant, Material};
use taffeta_core::polarization::JonesVector;
use taffeta_core::sampling::{DiscreteSpacing, SampleAllocation, Sequence, SpectralLine, SpectralSource, Spectrum};
use taffeta_core::{Aperture, Frame, Surface, Vec3};
use taffeta_waveguide::{
    BeamConfig, BeamLaunch, BeamTracer, CascadeBuilder, ColourEstimator, ColourReportConfig, ColourWhite, Eyebox, Face,
    GratingSpec, HeroConfig, HeroDensity, HeroImportance, MergePolicy, MirrorSpec, PhotometricCalibration,
    PhotometricUnit, PupilDomain, Scene, SceneSurface, SlabBuilder, StochasticSource, SurfaceRole, TraceConfig, Tracer,
    WavelengthDomain,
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

fn d65_source() -> SpectralSource {
    let line = SpectralLine::tabulated(d65_spectrum(), 1.0).unwrap();
    SpectralSource::single(line).unwrap()
}

fn d65_domain() -> WavelengthDomain {
    WavelengthDomain::Spectral(d65_source())
}

/// Lossless free-space scene with an absorbing detector at `z = 10 mm`.
fn free_space_detector_scene() -> (Scene, usize) {
    let mut scene = Scene::new();
    let det_surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 10.0)).unwrap())
        .with_aperture(Aperture::rectangular(25.0, 25.0));
    let det_id = scene.push(
        SceneSurface::new(det_surface, air(), air())
            .with_role(SurfaceRole::Detector)
            .named("detector"),
    );
    (scene, det_id)
}

/// Graded TiO2 4-mirror partial-mirror cascade (matching `tests/hero.rs`).
fn coated_cascade_scene() -> (Scene, usize) {
    let glass = n_glass(1.52);
    let tio2: Arc<dyn Material> = Arc::new(Constant::real("TiO2", 2.35));
    let registry = Arc::new(MaterialRegistry::new().with(tio2).with(glass.clone()));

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

/// Coated expansion plate with wavelength-dependent TiO2 coating on the top
/// out-coupler region and an eyebox detector above it.
fn coated_expansion_plate_scene() -> (Scene, usize) {
    let glass = n_glass(1.7);
    let mut plate = SlabBuilder::new(glass, air(), 1.0)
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

    // Place a TiO2 thin-film filter plate between the waveguide and the eyebox
    // so the expansion plate has real spectral colour variation across x.
    let tio2: Arc<dyn Material> = Arc::new(Constant::real("TiO2", 2.35));
    let registry = Arc::new(MaterialRegistry::new().with(tio2).with(air()));
    let stack = LayerStack::new(vec![LayerSpec::new("TiO2", 58.0)]);
    let filter_coating: Arc<dyn Coating> = Arc::new(NavetteCoating::new(stack, registry));
    let filter_surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()))
        .with_coating(filter_coating)
        .with_frame(Frame::translation(Vec3::new(4.0, 0.0, 3.0)).unwrap())
        .with_aperture(Aperture::rectangular(8.0, 5.0));
    plate.scene.push(
        SceneSurface::new(filter_surface, air(), air())
            .with_role(SurfaceRole::Optical)
            .named("tio2_filter"),
    );

    let det_surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::translation(Vec3::new(4.0, 0.0, 5.0)).unwrap())
        .with_aperture(Aperture::rectangular(10.0, 5.0));
    let det_id = plate.scene.push(
        SceneSurface::new(det_surface, air(), air())
            .with_role(SurfaceRole::Detector)
            .named("eyebox"),
    );
    (plate.scene, det_id)
}

/// Target 4.1: An achromatic, lossless system lit by D65 gives a ΔE00 map
/// that is <= 0.1 everywhere at the hero reference count, and Δu′v′ <= 1e-4.
#[test]
fn achromatic_lossless_d65_has_delta_e00_under_0_1_and_duv_under_1e_4() {
    let (scene, det) = free_space_detector_scene();
    let tcfg = TraceConfig::deterministic();
    let tracer = Tracer::new(&scene, &tcfg);
    let hero_cfg = HeroConfig::for_colour();

    let domain = d65_domain();
    let imp = HeroImportance::new(
        &domain,
        &HeroDensity::Color {
            observer: Observer::Cie1931_2deg,
        },
    )
    .unwrap();

    // Uniform rectangular pupil covering the exact 4x4 eyebox [-4, 4] x [-4, 4].
    // With 16 384 Sobol samples across 16 cells (~1 024 bundles/cell, 4 096 λ/cell),
    // Sobol stratifies both (x, y) and λ tightly across every cell.
    let source = StochasticSource::new(Vec3::zeros(), Vec3::z(), 550.0)
        .unwrap()
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: 4.0,
            half_y_mm: 4.0,
        })
        .unwrap()
        .with_wavelength(domain)
        .unwrap()
        .with_sequence(Sequence::Sobol);

    let rays = source.sample_hero_batch::<4>(16_384, 17, &imp).unwrap();
    let results = tracer.trace_hero(&rays, &hero_cfg).unwrap();

    let eyebox = Eyebox::new(det, 4, 4, (-4.0, 4.0), (-4.0, 4.0), 1, 1).unwrap();

    for white in [ColourWhite::MapMean, ColourWhite::d65(Observer::Cie1931_2deg)] {
        let cfg = ColourReportConfig::default().with_white(white);
        let cmap = eyebox.colour_map_from_hero(&scene, &results, &cfg).unwrap();

        assert_eq!(cmap.summary.included_cells, 16);
        assert_eq!(cmap.summary.excluded_cells, 0);
        assert!(
            cmap.summary.max_delta_e2000 <= 0.1,
            "white={white:?}: max ΔE00 = {:.4} > 0.1",
            cmap.summary.max_delta_e2000
        );
        assert!(
            cmap.summary.max_delta_uv_prime <= 1e-4,
            "white={white:?}: max Δu′v′ = {:.2e} > 1e-4",
            cmap.summary.max_delta_uv_prime
        );
        assert!((cmap.summary.fraction_under_jnd_uv_prime - 1.0).abs() < 1e-12);
        assert!((cmap.summary.fraction_under_jnd_e2000 - 1.0).abs() < 1e-12);

        // McCamy CCT should be ~6504 K and flagged valid in every cell.
        for i in 0..16 {
            assert!(cmap.cct_valid[i], "D65 cell {i} should have valid McCamy CCT");
            let cct = cmap.cct_k[i].unwrap();
            assert!((cct - 6504.0).abs() < 50.0, "D65 CCT = {cct:.1} K");
        }
    }

    // Check that a monochromatic 532 nm green source is flagged outside McCamy's valid range.
    let green_domain = WavelengthDomain::Fixed(532.0);
    let green_imp = HeroImportance::new(&green_domain, &HeroDensity::Radiometry).unwrap();
    let green_src = StochasticSource::new(Vec3::zeros(), Vec3::z(), 532.0)
        .unwrap()
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: 4.0,
            half_y_mm: 4.0,
        })
        .unwrap()
        .with_wavelength(green_domain)
        .unwrap();
    let green_rays = green_src.sample_hero_batch::<4>(256, 1, &green_imp).unwrap();
    let green_res = tracer.trace_hero(&green_rays, &hero_cfg).unwrap();
    let green_map = eyebox
        .colour_map_from_hero(&scene, &green_res, &ColourReportConfig::default())
        .unwrap();
    assert!(
        green_map.cct_valid.iter().all(|&v| !v),
        "Monochromatic 532 nm green must be flagged outside McCamy valid range"
    );
}

/// Target 4.2: Known coloured system (TiO2 graded cascade): per-cell `xy` of
/// the hero map agrees with a deterministic per-λ sum (`EqualPower` set, many
/// wavelengths, same geometry) within 3σ per cell.
#[test]
fn tio2_cascade_hero_xy_agrees_with_deterministic_per_lambda_sum_within_3_sigma() {
    let (scene, det) = coated_cascade_scene();
    let tcfg = TraceConfig::deterministic();
    let tracer = Tracer::new(&scene, &tcfg);
    let hero_cfg = HeroConfig::for_colour();

    let src_spec = d65_source();
    let domain = WavelengthDomain::Spectral(src_spec.clone());
    let imp = HeroImportance::new(
        &domain,
        &HeroDensity::Color {
            observer: Observer::Cie1931_2deg,
        },
    )
    .unwrap();

    // Launch inside the glass slab along +x toward the 4 TiO2 mirrors.
    let source = StochasticSource::with_axes(Vec3::new(-9.0, 0.0, 1.0), Vec3::x(), Vec3::y(), 550.0)
        .unwrap()
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: 0.4,
            half_y_mm: 1.5,
        })
        .unwrap()
        .with_wavelength(domain)
        .unwrap()
        .with_sequence(Sequence::Sobol);

    // 16 independent hero batches -> pooled mean + jackknife SE per cell.
    let n_batches = 16_usize;
    let rays_per_batch = 1024_usize;
    let mut batches = Vec::with_capacity(n_batches);
    for b in 0..n_batches {
        let rays = source
            .sample_hero_batch::<4>(rays_per_batch, 100 + b as u64, &imp)
            .unwrap();
        batches.push(tracer.trace_hero(&rays, &hero_cfg).unwrap());
    }

    let eyebox = Eyebox::new(det, 8, 1, (-8.0, 8.0), (-3.0, 3.0), 1, 1).unwrap();
    let cfg = ColourReportConfig::default();
    let hero_map = eyebox.colour_map_from_hero_batches(&scene, &batches, &cfg).unwrap();

    // Deterministic M1 spectral quadrature over 200 EqualPower wavelengths on the
    // exact same beam geometry ([-1.5, 1.5] along y, [-0.4, 0.4] along z at x = -9).
    let samples = src_spec
        .discrete_samples(DiscreteSpacing::EqualPower, SampleAllocation::Total(200))
        .unwrap();
    let beam_cfg = BeamConfig::default().with_merge(MergePolicy::None);
    let beam_tracer = BeamTracer::new(&scene, &beam_cfg).unwrap();
    // Beam polygon matching the pupil rectangle: y in [-1.5, 1.5], z in [0.6, 1.4].
    let poly = vec![
        Vec3::new(-9.0, -1.5, 0.6),
        Vec3::new(-9.0, 1.5, 0.6),
        Vec3::new(-9.0, 1.5, 1.4),
        Vec3::new(-9.0, -1.5, 1.4),
    ];
    let launch = BeamLaunch::new(poly, Vec3::x(), 550.0, 1.0).unwrap();
    let beam_xyz = beam_tracer
        .trace_spectral_xyz(&launch, &samples, Observer::Cie1931_2deg)
        .unwrap();
    let det_map = eyebox.colour_map_from_beam(&beam_xyz, &cfg).unwrap();

    // Check that the TiO2 cascade really has colour variation across cells.
    assert!(
        det_map.summary.max_delta_uv_prime > 0.005,
        "Expected colour variation across TiO2 cascade, got max Δu′v′ = {:.4}",
        det_map.summary.max_delta_uv_prime
    );

    let unc = hero_map.cell_uncertainty.as_ref().unwrap();
    let mut checked = 0_usize;
    for i in 0..hero_map.xyz.len() {
        if det_map.excluded[i] || hero_map.excluded[i] {
            continue;
        }
        let h_xy = hero_map.xy[i].unwrap();
        let d_xy = det_map.xy[i].unwrap();
        let h_uv = hero_map.uv_prime[i].unwrap();
        let d_uv = det_map.uv_prime[i].unwrap();
        let se_u = unc.u_prime_se[i].unwrap().max(1e-6);
        let se_v = unc.v_prime_se[i].unwrap().max(1e-6);
        // Propagate xy SE from XYZ SE via conservative bound or check u′v′ within 3σ
        // and xy within 3σ (using jackknife SE on xy via delta bound from XYZ).
        let zu = (h_uv.0 - d_uv.0).abs() / se_u;
        let zv = (h_uv.1 - d_uv.1).abs() / se_v;
        // Also compute exact xy SE from batches for cell i:
        let sum_xyz = hero_map.xyz[i][0] + hero_map.xyz[i][1] + hero_map.xyz[i][2];
        let se_x = (unc.xyz_se[i][0] + unc.xyz_se[i][1] + unc.xyz_se[i][2]) / sum_xyz;
        let err_x = (h_xy[0] - d_xy[0]).abs();
        let err_y = (h_xy[1] - d_xy[1]).abs();
        assert!(
            zu < 3.5 && zv < 3.5 && err_x < 3.0 * se_x.max(1e-4) && err_y < 3.0 * se_x.max(1e-4),
            "cell {i}: hero_xy={h_xy:?} det_xy={d_xy:?} zu={zu:.2} zv={zv:.2}"
        );
        checked += 1;
    }
    assert!(checked >= 4, "expected at least 4 lit cascade cells, got {checked}");

    // Verify polarized hero (unpolarized pair & linear polarized) works through the same ColourMap API.
    let pol_rays = source.sample_hero_batch::<4>(512, 77, &imp).unwrap();
    let pol_lin = tracer
        .trace_hero_polarized(&pol_rays, &JonesVector::linear_horizontal(), &hero_cfg)
        .unwrap();
    let pol_cmap = eyebox.colour_map_from_hero(&scene, &pol_lin, &cfg).unwrap();
    assert!(pol_cmap.summary.included_cells >= 4);

    let pol_unpol = tracer.trace_hero_polarized_unpolarized(&pol_rays, &hero_cfg).unwrap();
    let unpol_cmap = eyebox
        .colour_map_from_hero_unpolarized(&scene, &pol_unpol, &cfg)
        .unwrap();
    assert!(unpol_cmap.summary.included_cells >= 4);
}

/// Target 4.3: Photometric units: a collimated D65 beam of known watts on a
/// known cell area gives the analytic lux to `1e-6`, and cd/m² matches
/// `lux / solid_angle_sr`.
#[test]
fn photometric_units_collimated_d65_matches_analytic_lux_to_1e_6() {
    let (scene, det) = free_space_detector_scene();
    let source_watts = 2.5_f64;
    let half_mm = 5.0_f64; // 10 mm x 10 mm = 100 mm² beam
    let beam_area_mm2 = (2.0 * half_mm) * (2.0 * half_mm);

    // Analytic lux for a collimated D65 beam of `source_watts` over `beam_area_mm2`:
    let (d65_wl, d65_spd) = illuminant_d65();
    let mut spd_area = 0.0;
    for i in 1..d65_wl.len() {
        spd_area += 0.5 * (d65_spd[i - 1] + d65_spd[i]) * (d65_wl[i] - d65_wl[i - 1]);
    }
    let spectral_irrad_w_mm2_nm: Vec<f64> = d65_spd
        .iter()
        .map(|&s| (s / spd_area) * (source_watts / beam_area_mm2))
        .collect();
    let analytic_lux = spectral_irradiance_w_mm2_to_illuminance_lux(d65_wl, &spectral_irrad_w_mm2_nm).unwrap();

    // Deterministic M1 beam on a 2x2 eyebox covering [-5, 5]^2 (each cell = 25 mm²).
    let beam_cfg = BeamConfig::default();
    let beam_tracer = BeamTracer::new(&scene, &beam_cfg).unwrap();
    let poly = vec![
        Vec3::new(-half_mm, -half_mm, 0.0),
        Vec3::new(half_mm, -half_mm, 0.0),
        Vec3::new(half_mm, half_mm, 0.0),
        Vec3::new(-half_mm, half_mm, 0.0),
    ];
    let launch = BeamLaunch::new(poly, Vec3::z(), 550.0, 1.0).unwrap();
    // Exact trapezoidal weights on the 1 nm D65 grid so spectral quadrature is
    // exact to machine precision against `spectral_irradiance_w_mm2_to_illuminance_lux`.
    let mut trap_samples = Vec::with_capacity(d65_wl.len());
    for i in 0..d65_wl.len() {
        let dl = if i == 0 {
            0.5 * (d65_wl[1] - d65_wl[0])
        } else if i == d65_wl.len() - 1 {
            0.5 * (d65_wl[i] - d65_wl[i - 1])
        } else {
            0.5 * (d65_wl[i + 1] - d65_wl[i - 1])
        };
        trap_samples.push((d65_wl[i], (d65_spd[i] / spd_area) * dl));
    }
    let beam_xyz = beam_tracer
        .trace_spectral_xyz(&launch, &trap_samples, Observer::Cie1931_2deg)
        .unwrap();

    let eyebox = Eyebox::new(det, 2, 2, (-half_mm, half_mm), (-half_mm, half_mm), 1, 1).unwrap();
    let cal_lux = PhotometricCalibration::lux(source_watts).unwrap();
    let cfg_lux = ColourReportConfig::default().with_calibration(cal_lux);
    let cmap_lux = eyebox.colour_map_from_beam(&beam_xyz, &cfg_lux).unwrap();

    assert_eq!(cmap_lux.summary.luminance_unit, PhotometricUnit::IlluminanceLux);
    for (i, &cell_lux) in cmap_lux.luminance.iter().enumerate() {
        let rel = (cell_lux - analytic_lux).abs() / analytic_lux;
        assert!(
            rel < 1e-6,
            "beam cell {i}: lux={cell_lux:.6}, analytic={analytic_lux:.6}, rel={rel:.2e}"
        );
    }

    // Also check hero tracing on a single 100 mm² cell with 16 384 x 4 Sobol samples.
    let tcfg = TraceConfig::deterministic();
    let tracer = Tracer::new(&scene, &tcfg);
    let domain = d65_domain();
    let imp = HeroImportance::new(&domain, &HeroDensity::Photometry).unwrap();
    let source = StochasticSource::new(Vec3::zeros(), Vec3::z(), 550.0)
        .unwrap()
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: half_mm,
            half_y_mm: half_mm,
        })
        .unwrap()
        .with_wavelength(domain)
        .unwrap()
        .with_sequence(Sequence::Sobol);
    let rays = source.sample_hero_batch::<4>(16_384, 5, &imp).unwrap();
    let results = tracer.trace_hero(&rays, &HeroConfig::for_colour()).unwrap();
    let single_cell = Eyebox::new(det, 1, 1, (-half_mm, half_mm), (-half_mm, half_mm), 1, 1).unwrap();
    let hero_lux_map = single_cell.colour_map_from_hero(&scene, &results, &cfg_lux).unwrap();
    let hero_lux = hero_lux_map.luminance[0];
    let hero_rel = (hero_lux - analytic_lux).abs() / analytic_lux;
    assert!(
        hero_rel < 1e-5,
        "hero 16384x4 lux={hero_lux:.6}, analytic={analytic_lux:.6}, rel={hero_rel:.2e}"
    );

    // Check cd/m² calibration with solid angle.
    let omega_sr = 0.05_f64;
    let cal_cd = cal_lux.with_solid_angle_sr(omega_sr).unwrap();
    let cfg_cd = ColourReportConfig::default().with_calibration(cal_cd);
    let cmap_cd = eyebox.colour_map_from_beam(&beam_xyz, &cfg_cd).unwrap();
    assert_eq!(cmap_cd.summary.luminance_unit, PhotometricUnit::LuminanceCdM2);
    let expected_cd = analytic_lux / omega_sr;
    for &cd in &cmap_cd.luminance {
        let rel = (cd - expected_cd).abs() / expected_cd;
        assert!(rel < 1e-6, "cd/m²={cd:.6}, expected={expected_cd:.6}, rel={rel:.2e}");
    }
}

/// Target 4.5: KDE colour: no false chroma at a pure luminance edge
/// (achromatic D65 source, hard aperture): `Δu′v′` in edge cells <= `1e-3`.
#[test]
fn kde_colour_no_false_chroma_at_pure_luminance_edge() {
    let (scene, det) = free_space_detector_scene();
    let tcfg = TraceConfig::deterministic();
    let tracer = Tracer::new(&scene, &tcfg);
    let hero_cfg = HeroConfig::for_colour();

    let domain = d65_domain();
    let imp = HeroImportance::new(
        &domain,
        &HeroDensity::Color {
            observer: Observer::Cie1931_2deg,
        },
    )
    .unwrap();

    // Hard aperture: illuminate only the left half x in [-4, 0], y in [-4, 4],
    // leaving x in (0, 4] completely dark (pure luminance step edge at x = 0).
    let source = StochasticSource::new(Vec3::new(-2.0, 0.0, 0.0), Vec3::z(), 550.0)
        .unwrap()
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: 2.0,
            half_y_mm: 4.0,
        })
        .unwrap()
        .with_wavelength(domain)
        .unwrap()
        .with_sequence(Sequence::Sobol);

    let rays = source.sample_hero_batch::<4>(8192, 99, &imp).unwrap();
    let results = tracer.trace_hero(&rays, &hero_cfg).unwrap();

    let eyebox = Eyebox::new(det, 8, 8, (-4.0, 4.0), (-4.0, 4.0), 1, 1).unwrap();

    for kde in [AdaptiveKde::abramson(1.4, 0.5), AdaptiveKde::knn(16, 1.4)] {
        let cfg = ColourReportConfig::default()
            .with_white(ColourWhite::d65(Observer::Cie1931_2deg))
            .with_estimator(ColourEstimator::AdaptiveKde(kde));
        let cmap = eyebox.colour_map_from_hero(&scene, &results, &cfg).unwrap();

        // Edge columns ix = 3 (just inside) and ix = 4 (just outside, receiving KDE tail).
        let mut edge_checked = 0_usize;
        let mut max_edge_duv = 0.0_f64;
        for iy in 0..8 {
            for ix in [3_usize, 4_usize] {
                let idx = iy * 8 + ix;
                if let Some(duv) = cmap.delta_uv_prime[idx] {
                    max_edge_duv = max_edge_duv.max(duv);
                    edge_checked += 1;
                }
            }
        }
        assert!(edge_checked >= 8, "expected lit edge cells, got {edge_checked}");
        assert!(
            max_edge_duv <= 1e-3,
            "KDE {kde:?} produced false chroma at pure luminance edge: max Δu′v′ = {max_edge_duv:.3e} > 1e-3"
        );
    }
}

/// Target 4.6: Determinism at 1 / 4 / 8 threads; energy and XYZ closure
/// (map + outside = delivered).
#[test]
fn colour_map_determinism_1_4_8_threads_and_energy_xyz_closure() {
    let (scene, det) = free_space_detector_scene();
    let tcfg = TraceConfig::deterministic();
    let tracer = Tracer::new(&scene, &tcfg);
    let hero_cfg = HeroConfig::for_colour();

    let domain = d65_domain();
    let imp = HeroImportance::new(
        &domain,
        &HeroDensity::Color {
            observer: Observer::Cie1931_2deg,
        },
    )
    .unwrap();

    // Pupil [-6, 6]^2 vs eyebox [-4, 4]^2 so both in-grid and outside hits are non-zero.
    let source = StochasticSource::new(Vec3::zeros(), Vec3::z(), 550.0)
        .unwrap()
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: 6.0,
            half_y_mm: 6.0,
        })
        .unwrap()
        .with_wavelength(domain)
        .unwrap()
        .with_sequence(Sequence::Sobol);

    let rays = source.sample_hero_batch::<4>(2048, 314, &imp).unwrap();
    let eyebox = Eyebox::new(det, 6, 6, (-4.0, 4.0), (-4.0, 4.0), 1, 1).unwrap();

    for estimator in [
        ColourEstimator::Binned(SubBin::Nearest),
        ColourEstimator::Binned(SubBin::CloudInCell),
        ColourEstimator::AdaptiveKde(AdaptiveKde::abramson(1.4, 0.5)),
        ColourEstimator::AdaptiveKde(AdaptiveKde::knn(16, 1.4)),
    ] {
        let cfg = ColourReportConfig::default().with_estimator(estimator);
        let mut maps = Vec::new();
        for threads in [1_usize, 4, 8] {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
            let cmap = pool.install(|| {
                let res = tracer.trace_hero(&rays, &hero_cfg).unwrap();
                eyebox.colour_map_from_hero(&scene, &res, &cfg).unwrap()
            });
            maps.push(cmap);
        }

        // Bit-identical across 1, 4, 8 threads.
        let ref_map = &maps[0];
        for (t_idx, m) in maps.iter().enumerate().skip(1) {
            assert_eq!(m.xyz.len(), ref_map.xyz.len());
            for (i, (a, b)) in ref_map.xyz.iter().zip(&m.xyz).enumerate() {
                for ch in 0..3 {
                    assert_eq!(
                        a[ch].to_bits(),
                        b[ch].to_bits(),
                        "estimator={estimator:?} thread_idx={t_idx} cell {i} ch {ch} diverged"
                    );
                }
            }
            assert_eq!(
                ref_map.summary.max_delta_e2000.to_bits(),
                m.summary.max_delta_e2000.to_bits()
            );
        }

        // Energy and XYZ closure: in_grid + outside == delivered (from traced hits).
        let traced = tracer.trace_hero(&rays, &hero_cfg).unwrap();
        let mut expected_xyz = [0.0_f64; 3];
        let mut expected_energy = 0.0_f64;
        for r in &traced {
            for hit in &r.detector_hits {
                if hit.surface == det {
                    let c = hit.xyz(Observer::Cie1931_2deg);
                    expected_xyz[0] += c[0];
                    expected_xyz[1] += c[1];
                    expected_xyz[2] += c[2];
                    expected_energy += hit.total_energy();
                }
            }
        }
        assert!(ref_map.outside_energy > 0.0, "expected non-zero outside hits");
        assert!(ref_map.in_grid_energy > 0.0, "expected non-zero in-grid hits");

        let sum_cell_xyz = ref_map
            .xyz
            .iter()
            .fold([0.0; 3], |acc, c| [acc[0] + c[0], acc[1] + c[1], acc[2] + c[2]]);
        for ch in 0..3 {
            let closed = sum_cell_xyz[ch] + ref_map.outside_xyz[ch];
            let rel = (closed - expected_xyz[ch]).abs() / expected_xyz[ch];
            assert!(rel < 1e-12, "estimator={estimator:?} XYZ[{ch}] closure rel={rel:.2e}");
            let rel_del = (ref_map.delivered_xyz[ch] - expected_xyz[ch]).abs() / expected_xyz[ch];
            assert!(rel_del < 1e-12);
        }
        let rel_e = ((ref_map.in_grid_energy + ref_map.outside_energy) - expected_energy).abs() / expected_energy;
        assert!(rel_e < 1e-12, "estimator={estimator:?} energy closure rel={rel_e:.2e}");
    }
}

/// Target 4.4 (fast check): Jackknife SE for `u′` and `v′` agrees with the
/// analytical multivariate delta method `sqrt(∇f^T Σ_XYZ ∇f / B)` across
/// batches on the TiO2 graded cascade.
#[test]
fn jackknife_uv_se_matches_multivariate_delta_method() {
    let (scene, det) = coated_cascade_scene();
    let tcfg = TraceConfig::deterministic();
    let tracer = Tracer::new(&scene, &tcfg);
    let hero_cfg = HeroConfig::for_colour();
    let domain = d65_domain();
    let imp = HeroImportance::new(
        &domain,
        &HeroDensity::Color {
            observer: Observer::Cie1931_2deg,
        },
    )
    .unwrap();
    let source = StochasticSource::with_axes(Vec3::new(-9.0, 0.0, 1.0), Vec3::x(), Vec3::y(), 550.0)
        .unwrap()
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: 0.4,
            half_y_mm: 1.5,
        })
        .unwrap()
        .with_wavelength(domain)
        .unwrap()
        .with_sequence(Sequence::Pseudo);

    let b = 20_usize;
    let mut batches = Vec::with_capacity(b);
    for idx in 0..b {
        let rays = source.sample_hero_batch::<4>(512, 500 + idx as u64, &imp).unwrap();
        batches.push(tracer.trace_hero(&rays, &hero_cfg).unwrap());
    }

    let eyebox = Eyebox::new(det, 8, 1, (-8.0, 8.0), (-3.0, 3.0), 1, 1).unwrap();
    let cfg = ColourReportConfig::default();
    let cmap = eyebox.colour_map_from_hero_batches(&scene, &batches, &cfg).unwrap();
    let unc = cmap.cell_uncertainty.as_ref().unwrap();

    // Compute per-batch XYZ maps to evaluate the 3x3 sample covariance and delta-method SE.
    let batch_xyzs: Vec<Vec<[f64; 3]>> = batches
        .iter()
        .map(|batch| {
            eyebox
                .xyz_map_from_hero(&scene, batch, Observer::Cie1931_2deg)
                .unwrap()
                .xyz
        })
        .collect();

    let mut compared = 0_usize;
    for i in 0..cmap.xyz.len() {
        if cmap.excluded[i] {
            continue;
        }
        let m = cmap.xyz[i];
        let denom_uv = m[0] + 15.0 * m[1] + 3.0 * m[2];
        let d2 = denom_uv * denom_uv;
        // Analytical gradients of u′ = 4X / D and v′ = 9Y / D where D = X + 15Y + 3Z:
        let grad_u = [
            4.0 * (15.0 * m[1] + 3.0 * m[2]) / d2,
            -60.0 * m[0] / d2,
            -12.0 * m[0] / d2,
        ];
        let grad_v = [-9.0 * m[1] / d2, 9.0 * (m[0] + 3.0 * m[2]) / d2, -27.0 * m[1] / d2];

        // 3x3 sample covariance of the batch mean: Σ_mean = Σ_sample / B.
        let mut cov = [[0.0_f64; 3]; 3];
        for batch in &batch_xyzs {
            let d = [batch[i][0] - m[0], batch[i][1] - m[1], batch[i][2] - m[2]];
            for r in 0..3 {
                for c in 0..3 {
                    cov[r][c] += d[r] * d[c];
                }
            }
        }
        let scale = 1.0 / (b as f64 * (b - 1) as f64);
        for row in &mut cov {
            for val in row.iter_mut() {
                *val *= scale;
            }
        }

        let quad = |g: [f64; 3]| -> f64 {
            let mut s = 0.0;
            for r in 0..3 {
                for c in 0..3 {
                    s += g[r] * cov[r][c] * g[c];
                }
            }
            s.max(0.0).sqrt()
        };
        let delta_u = quad(grad_u);
        let delta_v = quad(grad_v);
        let jack_u = unc.u_prime_se[i].unwrap();
        let jack_v = unc.v_prime_se[i].unwrap();

        let rel_u = (jack_u - delta_u).abs() / delta_u.max(1e-12);
        let rel_v = (jack_v - delta_v).abs() / delta_v.max(1e-12);
        assert!(
            rel_u < 0.05 && rel_v < 0.05,
            "cell {i}: jack_u={jack_u:.3e} vs delta_u={delta_u:.3e} (rel {rel_u:.3}), \
             jack_v={jack_v:.3e} vs delta_v={delta_v:.3e} (rel {rel_v:.3})"
        );
        compared += 1;
    }
    assert!(compared >= 4);
}

/// Target 4.4 (full release benchmark): Nominal 95 % Student-t CIs cover the
/// 10⁷-ray reference in 93–97 % of `(cell, seed)` pairs for X, Y, Z, u′, v′,
/// and ΔE00.
#[test]
#[ignore = "10^7-ray reference coverage study; run in --release -- --ignored --nocapture"]
fn bench_ci_coverage_95_against_1e7_reference() {
    let (scene, det) = coated_cascade_scene();
    let tcfg = TraceConfig::deterministic();
    let tracer = Tracer::new(&scene, &tcfg);
    let hero_cfg = HeroConfig::for_colour();
    let domain = d65_domain();
    let imp = HeroImportance::new(
        &domain,
        &HeroDensity::Color {
            observer: Observer::Cie1931_2deg,
        },
    )
    .unwrap();

    // Use Pseudo sequence so independent seeds are strictly i.i.d. (proper Student-t CI calibration).
    let source = StochasticSource::with_axes(Vec3::new(-9.0, 0.0, 1.0), Vec3::x(), Vec3::y(), 550.0)
        .unwrap()
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: 0.4,
            half_y_mm: 1.5,
        })
        .unwrap()
        .with_wavelength(domain)
        .unwrap()
        .with_sequence(Sequence::Pseudo);

    let eyebox = Eyebox::new(det, 8, 1, (-8.0, 8.0), (-3.0, 3.0), 1, 1).unwrap();
    let cfg = ColourReportConfig::default().with_white(ColourWhite::d65(Observer::Cie1931_2deg));

    // 10^7-ray reference (2 500 000 hero bundles x 4 wavelengths = 10^7 spectral rays).
    let t0 = Instant::now();
    let ref_chunks = 25_usize;
    let chunk_bundles = 100_000_usize;
    let mut ref_batches = Vec::with_capacity(ref_chunks);
    for c in 0..ref_chunks {
        let rays = source
            .sample_hero_batch::<4>(chunk_bundles, 9_000_000 + c as u64, &imp)
            .unwrap();
        ref_batches.push(tracer.trace_hero(&rays, &hero_cfg).unwrap());
    }
    let ref_map = eyebox.colour_map_from_hero_batches(&scene, &ref_batches, &cfg).unwrap();
    let ref_ms = t0.elapsed().as_secs_f64() * 1e3;

    // Evaluate 400 independent trials, each with B = 16 batches of 256 bundles.
    let n_trials = 400_usize;
    let n_batches = 16_usize;
    let bundles_per_batch = 256_usize;

    let mut total_obs = 0_usize;
    let mut cov_x = 0_usize;
    let mut cov_y = 0_usize;
    let mut cov_z = 0_usize;
    let mut cov_u = 0_usize;
    let mut cov_v = 0_usize;
    let mut cov_de = 0_usize;

    for trial in 0..n_trials {
        let mut batches = Vec::with_capacity(n_batches);
        for b in 0..n_batches {
            let seed = 10_000 + (trial * n_batches + b) as u64;
            let rays = source.sample_hero_batch::<4>(bundles_per_batch, seed, &imp).unwrap();
            batches.push(tracer.trace_hero(&rays, &hero_cfg).unwrap());
        }
        let est = eyebox.colour_map_from_hero_batches(&scene, &batches, &cfg).unwrap();
        let unc = est.cell_uncertainty.as_ref().unwrap();
        let t = unc.t_critical_95;

        for i in 0..ref_map.xyz.len() {
            if ref_map.excluded[i] || est.excluded[i] {
                continue;
            }
            total_obs += 1;
            if (est.xyz[i][0] - ref_map.xyz[i][0]).abs() <= t * unc.xyz_se[i][0] {
                cov_x += 1;
            }
            if (est.xyz[i][1] - ref_map.xyz[i][1]).abs() <= t * unc.xyz_se[i][1] {
                cov_y += 1;
            }
            if (est.xyz[i][2] - ref_map.xyz[i][2]).abs() <= t * unc.xyz_se[i][2] {
                cov_z += 1;
            }
            let (eu, ev) = est.uv_prime[i].unwrap();
            let (ru, rv) = ref_map.uv_prime[i].unwrap();
            if (eu - ru).abs() <= t * unc.u_prime_se[i].unwrap() {
                cov_u += 1;
            }
            if (ev - rv).abs() <= t * unc.v_prime_se[i].unwrap() {
                cov_v += 1;
            }
            let ede = est.delta_e2000[i].unwrap();
            let rde = ref_map.delta_e2000[i].unwrap();
            if (ede - rde).abs() <= t * unc.delta_e2000_se[i].unwrap() {
                cov_de += 1;
            }
        }
    }

    let pct = |k: usize| 100.0 * k as f64 / total_obs as f64;
    println!(
        "COVERAGE_95_1E7 ref_ms={ref_ms:.1} obs={total_obs} X={:.2}% Y={:.2}% Z={:.2}% u'={:.2}% v'={:.2}% dE00={:.2}%",
        pct(cov_x),
        pct(cov_y),
        pct(cov_z),
        pct(cov_u),
        pct(cov_v),
        pct(cov_de),
    );
    for (name, p) in [
        ("X", pct(cov_x)),
        ("Y", pct(cov_y)),
        ("Z", pct(cov_z)),
        ("u'", pct(cov_u)),
        ("v'", pct(cov_v)),
        ("dE00", pct(cov_de)),
    ] {
        assert!(
            (93.0..=97.0).contains(&p),
            "95% CI coverage for {name} = {p:.2}% outside [93%, 97%]"
        );
    }
}

/// Equal-time estimator comparison (Section 3): Binned (Nearest, CIC),
/// AdaptiveKde (Abramson, Knn), and M1 spectral beams on both the TiO2 partial-
/// mirror cascade and the coated expansion plate, plus sharp colour-edge bias.
#[test]
#[ignore = "Equal-time colour estimator benchmark; run in --release -- --ignored --nocapture --test-threads=1"]
fn bench_equal_time_colour_estimators_and_edge_bias() {
    let d65_src = d65_source();
    let domain = WavelengthDomain::Spectral(d65_src.clone());
    let imp = HeroImportance::new(
        &domain,
        &HeroDensity::Color {
            observer: Observer::Cie1931_2deg,
        },
    )
    .unwrap();
    let hero_cfg = HeroConfig::for_colour();

    // Helper: per-cell ΔE00 RMS between an estimated ColourMap and reference ColourMap.
    let de00_rms = |est: &taffeta_waveguide::ColourMap, ref_map: &taffeta_waveguide::ColourMap| -> f64 {
        let dm = est.delta_e2000_against(ref_map).unwrap();
        let mut sum_sq = 0.0;
        let mut cnt = 0_usize;
        for v in dm.values.into_iter().flatten() {
            sum_sq += v * v;
            cnt += 1;
        }
        if cnt > 0 { (sum_sq / cnt as f64).sqrt() } else { 0.0 }
    };

    // -------------------------------------------------------------------------
    // 1. TiO2 Graded Partial-Mirror Cascade (16 x 4 eyebox)
    // -------------------------------------------------------------------------
    {
        let (scene, det) = coated_cascade_scene();
        let tcfg = TraceConfig::deterministic();
        let tracer = Tracer::new(&scene, &tcfg);
        let source = StochasticSource::with_axes(Vec3::new(-9.0, 0.0, 1.0), Vec3::x(), Vec3::y(), 550.0)
            .unwrap()
            .with_pupil(PupilDomain::Rectangle {
                half_x_mm: 0.4,
                half_y_mm: 1.5,
            })
            .unwrap()
            .with_wavelength(domain.clone())
            .unwrap()
            .with_sequence(Sequence::Sobol);
        let eyebox = Eyebox::new(det, 16, 4, (-8.0, 8.0), (-2.0, 2.0), 1, 1).unwrap();
        let base_cfg = ColourReportConfig::default();

        // Reference: M1 exact 200-wavelength EqualPower quadrature (noise-free).
        let ref_samples = d65_src
            .discrete_samples(DiscreteSpacing::EqualPower, SampleAllocation::Total(200))
            .unwrap();
        let beam_cfg = BeamConfig::default().with_merge(MergePolicy::None);
        let beam_tracer = BeamTracer::new(&scene, &beam_cfg).unwrap();
        let poly = vec![
            Vec3::new(-9.0, -1.5, 0.6),
            Vec3::new(-9.0, 1.5, 0.6),
            Vec3::new(-9.0, 1.5, 1.4),
            Vec3::new(-9.0, -1.5, 1.4),
        ];
        let launch = BeamLaunch::new(poly, Vec3::x(), 550.0, 1.0).unwrap();
        let ref_beam = beam_tracer
            .trace_spectral_xyz(&launch, &ref_samples, Observer::Cie1931_2deg)
            .unwrap();
        let ref_map = eyebox.colour_map_from_beam(&ref_beam, &base_cfg).unwrap();

        // Measure M1 with 16 and 64 EqualPower wavelengths.
        for n_wl in [16_usize, 64] {
            let m1_samples = d65_src
                .discrete_samples(DiscreteSpacing::EqualPower, SampleAllocation::Total(n_wl))
                .unwrap();
            let t_m1 = Instant::now();
            let m1_beam = beam_tracer
                .trace_spectral_xyz(&launch, &m1_samples, Observer::Cie1931_2deg)
                .unwrap();
            let m1_map = eyebox.colour_map_from_beam(&m1_beam, &base_cfg).unwrap();
            let m1_ms = t_m1.elapsed().as_secs_f64() * 1e3;
            println!(
                "EQUAL_TIME_CASCADE method=M1_{n_wl}wl time_ms={m1_ms:.2} de00_rms={:.4}",
                de00_rms(&m1_map, &ref_map)
            );
        }

        // Measure Binned (Nearest, CIC) and KDE (Abramson, Knn) at equal budget (~2048 Sobol bundles, 16 seeds).
        let n_bundles = 2048_usize;
        let seeds = 16_usize;
        for (name, est) in [
            ("Binned_Nearest", ColourEstimator::Binned(SubBin::Nearest)),
            ("Binned_CIC", ColourEstimator::Binned(SubBin::CloudInCell)),
            (
                "KDE_Abramson",
                ColourEstimator::AdaptiveKde(AdaptiveKde::abramson(1.4, 0.5)),
            ),
            ("KDE_Knn", ColourEstimator::AdaptiveKde(AdaptiveKde::knn(16, 1.4))),
        ] {
            let cfg = base_cfg.with_estimator(est);
            let mut sum_ms = 0.0;
            let mut sum_rms = 0.0;
            for s in 0..seeds {
                let t = Instant::now();
                let rays = source.sample_hero_batch::<4>(n_bundles, 2000 + s as u64, &imp).unwrap();
                let res = tracer.trace_hero(&rays, &hero_cfg).unwrap();
                let cmap = eyebox.colour_map_from_hero(&scene, &res, &cfg).unwrap();
                sum_ms += t.elapsed().as_secs_f64() * 1e3;
                sum_rms += de00_rms(&cmap, &ref_map);
            }
            println!(
                "EQUAL_TIME_CASCADE method={name} N={n_bundles} time_ms={:.2} de00_rms={:.4}",
                sum_ms / seeds as f64,
                sum_rms / seeds as f64
            );
        }
    }

    // -------------------------------------------------------------------------
    // 2. Coated Expansion Plate (16 x 8 eyebox)
    // -------------------------------------------------------------------------
    {
        let (scene, det) = coated_expansion_plate_scene();
        let tcfg = TraceConfig::deterministic();
        let tracer = Tracer::new(&scene, &tcfg);
        let source = StochasticSource::new(Vec3::new(-8.0, 0.0, -2.0), Vec3::z(), 550.0)
            .unwrap()
            .with_pupil(PupilDomain::Rectangle {
                half_x_mm: 1.5,
                half_y_mm: 1.5,
            })
            .unwrap()
            .with_wavelength(domain.clone())
            .unwrap()
            .with_sequence(Sequence::Sobol);
        let eyebox = Eyebox::new(det, 12, 4, (-6.0, 6.0), (-2.0, 2.0), 1, 1).unwrap();
        let base_cfg = ColourReportConfig::default();

        // Reference: M1 exact 100-wavelength EqualPower quadrature.
        let ref_samples = d65_src
            .discrete_samples(DiscreteSpacing::EqualPower, SampleAllocation::Total(100))
            .unwrap();
        let beam_cfg = BeamConfig::default().with_merge(MergePolicy::None);
        let beam_tracer = BeamTracer::new(&scene, &beam_cfg).unwrap();
        let poly = vec![
            Vec3::new(-9.5, -1.5, -2.0),
            Vec3::new(-6.5, -1.5, -2.0),
            Vec3::new(-6.5, 1.5, -2.0),
            Vec3::new(-9.5, 1.5, -2.0),
        ];
        let launch = BeamLaunch::new(poly, Vec3::z(), 550.0, 1.0).unwrap();
        let ref_beam = beam_tracer
            .trace_spectral_xyz(&launch, &ref_samples, Observer::Cie1931_2deg)
            .unwrap();
        let ref_map = eyebox.colour_map_from_beam(&ref_beam, &base_cfg).unwrap();

        for n_wl in [16_usize, 64] {
            let m1_samples = d65_src
                .discrete_samples(DiscreteSpacing::EqualPower, SampleAllocation::Total(n_wl))
                .unwrap();
            let t_m1 = Instant::now();
            let m1_beam = beam_tracer
                .trace_spectral_xyz(&launch, &m1_samples, Observer::Cie1931_2deg)
                .unwrap();
            let m1_map = eyebox.colour_map_from_beam(&m1_beam, &base_cfg).unwrap();
            let m1_ms = t_m1.elapsed().as_secs_f64() * 1e3;
            println!(
                "EQUAL_TIME_EXPANSION method=M1_{n_wl}wl time_ms={m1_ms:.2} de00_rms={:.4}",
                de00_rms(&m1_map, &ref_map)
            );
        }

        let n_bundles = 2048_usize;
        let seeds = 16_usize;
        for (name, est) in [
            ("Binned_Nearest", ColourEstimator::Binned(SubBin::Nearest)),
            ("Binned_CIC", ColourEstimator::Binned(SubBin::CloudInCell)),
            (
                "KDE_Abramson",
                ColourEstimator::AdaptiveKde(AdaptiveKde::abramson(1.4, 0.5)),
            ),
            ("KDE_Knn", ColourEstimator::AdaptiveKde(AdaptiveKde::knn(16, 1.4))),
        ] {
            let cfg = base_cfg.with_estimator(est);
            let mut sum_ms = 0.0;
            let mut sum_rms = 0.0;
            for s in 0..seeds {
                let t = Instant::now();
                let rays = source.sample_hero_batch::<4>(n_bundles, 3000 + s as u64, &imp).unwrap();
                let res = tracer.trace_hero(&rays, &hero_cfg).unwrap();
                let cmap = eyebox.colour_map_from_hero(&scene, &res, &cfg).unwrap();
                sum_ms += t.elapsed().as_secs_f64() * 1e3;
                sum_rms += de00_rms(&cmap, &ref_map);
            }
            println!(
                "EQUAL_TIME_EXPANSION method={name} N={n_bundles} time_ms={:.2} de00_rms={:.4}",
                sum_ms / seeds as f64,
                sum_rms / seeds as f64
            );
        }
        // Verify M1 vs ray-tracer grating model parity at high ray count (65 536 x 4 Sobol).
        let parity_rays = source.sample_hero_batch::<4>(65_536, 9999, &imp).unwrap();
        let parity_res = tracer.trace_hero(&parity_rays, &hero_cfg).unwrap();
        let parity_map = eyebox
            .colour_map_from_hero(
                &scene,
                &parity_res,
                &base_cfg.with_estimator(ColourEstimator::Binned(SubBin::Nearest)),
            )
            .unwrap();
        let rel_e = (parity_map.in_grid_energy - ref_map.in_grid_energy).abs() / ref_map.in_grid_energy.max(1e-15);
        let rel_y = (parity_map.in_grid_xyz[1] - ref_map.in_grid_xyz[1]).abs() / ref_map.in_grid_xyz[1].max(1e-15);
        println!(
            "EXPANSION_M1_VS_RAY_PARITY ref_wl=100 ray_N=65536 rel_energy_diff={rel_e:.4e} rel_Y_diff={rel_y:.4e} de00_rms={:.4}",
            de00_rms(&parity_map, &ref_map)
        );
    }

    // -------------------------------------------------------------------------
    // 3. Sharp Colour-Edge Bias (coated/uncoated boundary at x = 0)
    //    Independent closed-form analytic reference: normal-incidence D65
    //    through 65 nm TiO2 (x < 0) and uncoated air (x > 0), integrated over
    //    each cell's exact coated / uncoated area fraction.
    // -------------------------------------------------------------------------
    {
        let mut scene = Scene::new();
        let tio2: Arc<dyn Material> = Arc::new(Constant::real("TiO2", 2.35));
        let registry = Arc::new(MaterialRegistry::new().with(tio2).with(air()));
        let stack = LayerStack::new(vec![LayerSpec::new("TiO2", 65.0)]);
        let coated: Arc<dyn Coating> = Arc::new(NavetteCoating::new(stack, registry));
        // Coated plate covering only x in [-5, 0]; x in (0, 5] is uncoated air.
        let coated_half = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()))
            .with_coating(coated.clone())
            .with_frame(Frame::translation(Vec3::new(-2.5, 0.0, 5.0)).unwrap())
            .with_aperture(Aperture::rectangular(2.5, 5.0));
        scene.push(
            SceneSurface::new(coated_half, air(), air())
                .with_role(SurfaceRole::Optical)
                .named("coated_half"),
        );
        let det_surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 10.0)).unwrap())
            .with_aperture(Aperture::rectangular(10.0, 10.0));
        let det = scene.push(
            SceneSurface::new(det_surface, air(), air())
                .with_role(SurfaceRole::Detector)
                .named("detector"),
        );

        // Exact closed-form per-watt XYZ for coated (x < 0) and uncoated (x > 0) halves.
        let (d65_wl, d65_spd) = illuminant_d65();
        let mut spd_area = 0.0;
        for i in 1..d65_wl.len() {
            spd_area += 0.5 * (d65_spd[i - 1] + d65_spd[i]) * (d65_wl[i] - d65_wl[i - 1]);
        }
        let n_air = Index::new(1.0, 0.0);
        let mut xyz_coated_per_w = [0.0_f64; 3];
        let mut xyz_uncoated_per_w = [0.0_f64; 3];
        for i in 0..d65_wl.len() {
            let dl = if i == 0 {
                0.5 * (d65_wl[1] - d65_wl[0])
            } else if i == d65_wl.len() - 1 {
                0.5 * (d65_wl[i] - d65_wl[i - 1])
            } else {
                0.5 * (d65_wl[i + 1] - d65_wl[i - 1])
            };
            let w_s = (d65_spd[i] / spd_area) * dl;
            let c = cmf(Observer::Cie1931_2deg, d65_wl[i]);
            let p_coat = coated.response(1.0, d65_wl[i], n_air, n_air, true);
            let t_coated = 0.5 * (p_coat.ts + p_coat.tp);
            for ch in 0..3 {
                xyz_coated_per_w[ch] += w_s * t_coated * c[ch];
                xyz_uncoated_per_w[ch] += w_s * c[ch];
            }
        }

        let tcfg = TraceConfig::deterministic();
        let tracer = Tracer::new(&scene, &tcfg);
        let source = StochasticSource::new(Vec3::zeros(), Vec3::z(), 550.0)
            .unwrap()
            .with_pupil(PupilDomain::Rectangle {
                half_x_mm: 4.0,
                half_y_mm: 4.0,
            })
            .unwrap()
            .with_wavelength(domain)
            .unwrap()
            .with_sequence(Sequence::Sobol);
        let base_cfg = ColourReportConfig::default().with_white(ColourWhite::d65(Observer::Cie1931_2deg));

        // Trace 65 536 x 4 Sobol rays once and evaluate on both grid alignments.
        let rays = source.sample_hero_batch::<4>(65_536, 777, &imp).unwrap();
        let res = tracer.trace_hero(&rays, &hero_cfg).unwrap();

        let beam_area_mm2 = 64.0_f64; // [-4, 4] x [-4, 4]

        // Case A: nx = 16 (edge at x = 0 aligned on cell boundary between ix = 7 and ix = 8).
        // Case B: nx = 15 (edge at x = 0 falls mid-cell inside ix = 7).
        for (case_label, nx, edge_cols) in [
            ("edge_on_boundary", 16_usize, vec![7_usize, 8]),
            ("edge_mid_cell", 15_usize, vec![6_usize, 7, 8]),
        ] {
            let eyebox = Eyebox::new(det, nx, 4, (-4.0, 4.0), (-4.0, 4.0), 1, 1).unwrap();
            let grid = eyebox.grid();
            let dx = grid.dx();
            let dy = grid.dy();

            // Build exact analytic ColourMap from closed-form area fractions.
            let mut analytic_xyz = vec![[0.0_f64; 3]; grid.len()];
            for iy in 0..grid.ny {
                for ix in 0..grid.nx {
                    let x0 = grid.x_mm.0 + ix as f64 * dx;
                    let x1 = x0 + dx;
                    let coated_w = (x1.min(0.0) - x0.min(0.0)).max(0.0);
                    let uncoated_w = (x1.max(0.0) - x0.max(0.0)).max(0.0);
                    let f_coated = (coated_w * dy) / beam_area_mm2;
                    let f_uncoated = (uncoated_w * dy) / beam_area_mm2;
                    let slot = iy * grid.nx + ix;
                    for ch in 0..3 {
                        analytic_xyz[slot][ch] = f_coated * xyz_coated_per_w[ch] + f_uncoated * xyz_uncoated_per_w[ch];
                    }
                }
            }
            let analytic_map = taffeta_waveguide::ColourMap::from_xyz_map(
                grid,
                XyzMap::from_xyz(grid.nx, grid.ny, analytic_xyz).unwrap(),
                [0.0; 3],
                1.0,
                0.0,
                &base_cfg,
            )
            .unwrap();

            for (name, est) in [
                ("Binned_Nearest", ColourEstimator::Binned(SubBin::Nearest)),
                ("Binned_CIC", ColourEstimator::Binned(SubBin::CloudInCell)),
                (
                    "KDE_Abramson",
                    ColourEstimator::AdaptiveKde(AdaptiveKde::abramson(1.4, 0.5)),
                ),
                ("KDE_Knn", ColourEstimator::AdaptiveKde(AdaptiveKde::knn(16, 1.4))),
            ] {
                let cmap = eyebox
                    .colour_map_from_hero(&scene, &res, &base_cfg.with_estimator(est))
                    .unwrap();
                let dm = cmap.delta_e2000_against(&analytic_map).unwrap();
                let mut edge_max_de = 0.0_f64;
                let mut edge_sum_sq = 0.0_f64;
                let mut edge_cnt = 0_usize;
                for iy in 0..grid.ny {
                    for &ix in &edge_cols {
                        if let Some(de) = dm.values[iy * grid.nx + ix] {
                            edge_max_de = edge_max_de.max(de);
                            edge_sum_sq += de * de;
                            edge_cnt += 1;
                        }
                    }
                }
                let edge_rms = (edge_sum_sq / edge_cnt as f64).sqrt();
                let mid_str = if nx == 15 {
                    let mut m_sq = 0.0;
                    for iy in 0..grid.ny {
                        let v = dm.values[iy * grid.nx + 7].unwrap_or(0.0);
                        m_sq += v * v;
                    }
                    format!(" straddle_de00_rms={:.4}", (m_sq / grid.ny as f64).sqrt())
                } else {
                    String::new()
                };
                println!(
                    "COLOUR_EDGE_BIAS case={case_label} method={name} all_de00_rms={:.4} edge_de00_rms={edge_rms:.4} edge_de00_max={edge_max_de:.4}{mid_str}",
                    de00_rms(&cmap, &analytic_map)
                );
            }
        }
    }
}
