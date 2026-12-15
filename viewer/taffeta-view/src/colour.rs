//! Spectral sources, cancellable waveguide traces and eyebox colour data.

use std::sync::Arc;

use taffeta_color::{
    Observer, XyzMap, cmf, delta_e2000_xyz, spectrum_to_xyz, uv_prime, wavelength_display_rgb,
    xyz_to_display_rgb,
};
use taffeta_core::Vec3;
use taffeta_core::aperture::ApertureShape;
use taffeta_core::irradiance::{AdaptiveKde, SubBin};
use taffeta_core::polarization::JonesVector;
use taffeta_core::sampling::{DiscreteSpacing, SampleAllocation, SpectralSource};
use taffeta_waveguide::{
    BeamConfig, BeamLaunch, BeamSpectralXyz, BeamTracer, ColourEstimator, ColourReportConfig,
    ColourWhite, ControlMap, CvCoefficient, Eyebox, GuideAdjointImportance, HeroConfig,
    HeroDensity, HeroImportance, HeroRay, MergePolicy, PupilDomain, Scene, StochasticSource,
    SurfaceRole, TargetError, TraceConfig, Tracer, WavelengthDomain, WeightWindowConfig,
};

use crate::config::{Domain, Settings, Solver};
use crate::editing::{Model, WaveguideModel};
use crate::hero::packet;
use crate::presets::Preset;

pub use taffeta_waveguide::{ColourMap, ConfidenceInterval};

type ColourResult<T> = Result<T, Box<dyn std::error::Error>>;
const OBSERVER: Observer = Observer::Cie1931_2deg;
const VISIBLE_NM: [u16; 2] = [380, 780];
const BATCHES: usize = 6;
const RAYS_PER_BATCH: usize = 1024;

/// Inclusive, evenly spaced wavelength legend samples.
pub fn wavelength_legend() -> impl Iterator<Item = (f64, [f64; 3])> {
    (VISIBLE_NM[0]..=VISIBLE_NM[1])
        .step_by(5)
        .map(|nm| (f64::from(nm), wavelength_display_rgb(f64::from(nm))))
}

pub use crate::sources::Source;

impl Source {
    /// Sample the normalized source density and integrate its XYZ for display.
    pub fn spectrum(&self) -> ColourResult<SourceSpectrum> {
        Self::prepare(&self.spectral()?)
    }

    fn prepare(source: &SpectralSource) -> ColourResult<SourceSpectrum> {
        let (lo, hi) = source.bounds();
        // Resolve even the narrow laser bands for integration and plotting.
        let count = ((hi - lo) / 0.05).ceil() as u32;
        let wavelengths: Vec<_> = (0..=count)
            .map(|i| lo + (hi - lo) * f64::from(i) / f64::from(count))
            .collect();
        let power: Vec<_> = wavelengths.iter().map(|&nm| source.pdf(nm)).collect();
        let xyz = spectrum_to_xyz(&wavelengths, &power, OBSERVER)?;
        // A peak per display bin keeps sub-nanometre laser lines visible.
        let mut peaks = [(0.0, 0.0); 401];
        for (i, peak) in peaks.iter_mut().enumerate() {
            peak.0 = 380.0 + i as f64;
        }
        for (nm, density) in wavelengths
            .into_iter()
            .zip(power)
            .filter(|(nm, _)| (380.0..=780.0).contains(nm))
        {
            let peak = &mut peaks[(nm - 380.0).round() as usize];
            if density > peak.1 {
                *peak = (nm, density);
            }
        }
        let samples = peaks
            .into_iter()
            .map(|(nm, density)| SpectrumSample {
                nm,
                density,
                rgb: wavelength_display_rgb(nm),
            })
            .collect();
        Ok(SourceSpectrum {
            samples,
            xyz,
            rgb: if xyz[1] > 0.0 {
                xyz_to_display_rgb(xyz, xyz[1].recip())
            } else {
                [0.0; 3]
            },
        })
    }
}

/// Source line plot datum.
pub struct SpectrumSample {
    /// Wavelength in nanometres.
    pub nm: f64,
    /// Normalized power density per nanometre.
    pub density: f64,
    /// Navette display colour for this wavelength.
    pub rgb: [f64; 3],
}

/// Spectrum together with its integrated source colour.
pub struct SourceSpectrum {
    /// Visible portion of the source power density.
    pub samples: Vec<SpectrumSample>,
    /// Integrated tristimulus values.
    pub xyz: [f64; 3],
    /// Display colour normalized to unit luminance before gamut mapping.
    pub rgb: [f64; 3],
}

/// Eyebox estimators, in order of increasing spatial smoothing for hero rays.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Estimator {
    /// Histogram with no bin-edge smoothing.
    Nearest,
    /// Cloud-in-cell tent weighting.
    Cic,
    /// Shared-bandwidth adaptive KDE.
    Kde,
    /// Deterministic M1 polygon integration with spectral quadrature.
    M1,
}

impl Estimator {
    /// Estimators available in this preset's colour panel.
    pub fn choices(preset: Preset) -> &'static [Self] {
        match preset {
            Preset::Cascade | Preset::Slab | Preset::Facets | Preset::Facets2d => {
                &[Self::Nearest, Self::Cic, Self::Kde, Self::M1]
            }
            _ => &[],
        }
    }

    /// Sharp apertures favour Nearest, while the dispersive slab favours KDE.
    pub fn initial(preset: Preset) -> Self {
        if preset == Preset::Slab {
            Self::Kde
        } else {
            Self::Nearest
        }
    }

    /// Control label.
    pub fn label(self) -> &'static str {
        match self {
            Self::Nearest => "Nearest",
            Self::Cic => "CIC",
            Self::Kde => "Shared KDE",
            Self::M1 => "M1",
        }
    }

    fn config(self) -> ColourEstimator {
        match self {
            Self::Nearest | Self::M1 => ColourEstimator::Binned(SubBin::Nearest),
            Self::Cic => ColourEstimator::Binned(SubBin::CloudInCell),
            Self::Kde => ColourEstimator::AdaptiveKde(AdaptiveKde::default()),
        }
    }
}

/// Reference used for the colour-difference maps and white marker.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum White {
    /// CIE standard daylight chromaticity.
    #[default]
    D65,
    /// Chromaticity of the integrated launch spectrum.
    Source,
    /// Mean XYZ of the lit cells.
    Eyebox,
}

impl White {
    /// Choices in control order.
    pub const ALL: [Self; 3] = [Self::D65, Self::Source, Self::Eyebox];

    /// Control label.
    pub fn label(self) -> &'static str {
        match self {
            Self::D65 => "D65",
            Self::Source => "Source",
            Self::Eyebox => "Eyebox mean",
        }
    }
}

/// One colour analysis request.
#[derive(Clone)]
pub struct ColourRequest {
    /// Scene and launch pupil.
    pub preset: Preset,
    /// Spectrum to trace.
    pub source: Source,
    /// Spatial estimator.
    pub estimator: Estimator,
    /// White point for colour differences.
    pub white: White,
}

/// Values and standard errors of a scalar plot, in detector row order.
pub struct MetricGrid {
    /// Cell values, absent where undefined.
    pub values: Vec<Option<f64>>,
    /// Cell standard errors, absent for unavailable estimates.
    pub se: Vec<Option<f64>>,
}

/// Chart-independent colour panel data.
pub struct ColourAnalysis {
    /// Eyebox colour report and confidence intervals.
    pub map: ColourMap,
    /// Δu′v′ values and standard errors.
    pub uv: MetricGrid,
    /// Chroma-only ΔE00 values and standard errors, with lightness matched per cell.
    pub de_chroma: MetricGrid,
    /// Full ΔE00 values and standard errors, including lightness.
    pub de_full: MetricGrid,
    /// Relative luminance values and standard errors.
    pub luminance: MetricGrid,
    /// CCT values and standard errors where CCT is valid.
    pub cct: MetricGrid,
}

impl ColourAnalysis {
    /// Detector RGB in row order, at the given number of stops from auto exposure.
    pub fn display_rgb(&self, stops: f64) -> Vec<[f64; 3]> {
        let xyz = self.map.xyz_map();
        if stops == 0.0 {
            return xyz.display_rgb_image();
        }
        let max_y = xyz.xyz.iter().map(|p| p[1]).fold(0.0, f64::max);
        xyz.display_rgb_image_with_exposure(if max_y > 0.0 {
            stops.exp2() / max_y
        } else {
            1.0
        })
    }
}

/// Spectral locus including the closing purple line, in CIE 1976 coordinates.
pub fn spectral_locus() -> Vec<(f64, f64)> {
    let mut locus: Vec<_> = (VISIBLE_NM[0]..=VISIBLE_NM[1])
        .step_by(2)
        .map(|nm| uv_prime(cmf(OBSERVER, f64::from(nm))))
        .collect();
    locus.push(locus[0]);
    locus
}

/// Closed triangle of the standard sRGB primaries, converted from CIE xy.
pub fn srgb_triangle() -> [(f64, f64); 4] {
    [(0.64, 0.33), (0.30, 0.60), (0.15, 0.06), (0.64, 0.33)]
        .map(|(x, y)| uv_prime([x, y, 1.0 - x - y]))
}

/// Trace and produce the report. The callback receives (done, total) at
/// bounded trace chunks and returns false to cancel. All work is synchronous
/// and intended to run on a background executor.
pub fn analyse(
    request: ColourRequest,
    progress: impl FnMut(usize, usize) -> bool,
) -> ColourResult<Option<ColourAnalysis>> {
    analyse_configured(request, None, None, progress)
}

/// Run the colour analysis with optional explicit waveguide solver settings.
pub fn analyse_configured(
    request: ColourRequest,
    settings: Option<&Settings>,
    edited: Option<&WaveguideModel>,
    mut progress: impl FnMut(usize, usize) -> bool,
) -> ColourResult<Option<ColourAnalysis>> {
    if let Some(settings) = settings {
        settings.validate()?;
    }
    let ColourRequest {
        preset,
        source,
        estimator,
        white,
    } = request;
    if !Estimator::choices(preset).contains(&estimator) {
        return Err("Estimator unavailable for this preset".into());
    }
    let built;
    let WaveguideModel { scene, rays } = if let Some(edited) = edited {
        edited
    } else {
        built = Model::preset(preset.build()?)
            .waveguide()
            .ok_or("No waveguide detector")?;
        &built
    };
    let (detector, aperture) = scene
        .surfaces()
        .iter()
        .enumerate()
        .find(|(_, surface)| surface.role == SurfaceRole::Detector)
        .and_then(|(id, surface)| Some((id, surface.surface.aperture.as_ref()?)))
        .ok_or("Missing detector aperture")?;
    let ApertureShape::Rectangular {
        half_width_mm,
        half_height_mm,
    } = aperture.shape
    else {
        return Err("Expected rectangular detector".into());
    };
    let (x, y) = (aperture.decenter_x_mm, aperture.decenter_y_mm);
    let (x_range, y_range) = if preset == Preset::Cascade {
        // The fixture only emits toward local −x, across the centre of the detector.
        ((x - half_width_mm, x), (y - 10.0, y + 10.0))
    } else {
        (
            (x - half_width_mm, x + half_width_mm),
            (y - half_height_mm, y + half_height_mm),
        )
    };
    let ny = (32.0 * (y_range.1 - y_range.0) / (x_range.1 - x_range.0))
        .round()
        .clamp(6.0, 32.0) as usize;
    let eyebox = Eyebox::new(detector, 32, ny, x_range, y_range, 1, 1)?;
    let spectral = source.spectral()?;
    let mut config = ColourReportConfig::default().with_white(match white {
        White::D65 => ColourWhite::d65(OBSERVER),
        White::Source => ColourWhite::SourceWhite(Source::prepare(&spectral)?.xyz),
        White::Eyebox => ColourWhite::MapMean,
    });
    config.estimator = estimator.config();

    let launch = rays.first().ok_or("No launch rays")?;
    let centre = rays.iter().map(|ray| ray.origin).sum::<Vec3>() / rays.len() as f64;
    let (half_x, half_y) = match preset {
        Preset::Cascade => (0.48, 7.5),
        Preset::Slab => (0.45, 1.25),
        _ => (0.27, 1.0),
    };
    let forward = launch.direction;
    let u = forward.cross(&Vec3::y()).normalize();
    let v = u.cross(&forward);
    let polygon = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
        .map(|(x, y)| centre + x * half_x * u + y * half_y * v);
    let solver = settings.map_or_else(
        || {
            if estimator == Estimator::M1 {
                Solver::Beam
            } else {
                Solver::Hero
            }
        },
        |settings| settings.solver,
    );
    let (map, jackknife) = if solver == Solver::Beam {
        let launch = BeamLaunch::new(polygon.to_vec(), forward, launch.wavelength_nm, 1.0)?;
        let beam_config = settings.map_or_else(
            || {
                BeamConfig::default()
                    .with_eyebox(detector)
                    .with_merge(MergePolicy::None)
                    .with_energy_cutoff(1e-7)
                    .with_max_interactions(12_000)
            },
            |settings| settings.beam(detector),
        );
        let tracer = BeamTracer::new(scene, &beam_config)?;
        let launches = if beam_config.polarized {
            JonesVector::orthogonal_pair()
                .into_iter()
                .map(|state| {
                    let mut polarized = launch.clone().with_jones(state);
                    polarized.power *= 0.5;
                    polarized
                })
                .collect::<Vec<_>>()
        } else {
            vec![launch]
        };
        let count = settings.map_or(64, |settings| settings.rays);
        let quadrature = match settings.map(|settings| settings.domain) {
            Some(Domain::Fixed) => vec![(settings.map_or(532.0, |settings| settings.min_nm), 1.0)],
            Some(Domain::Band) => {
                let (min, max) = settings.map_or((380.0, 780.0), |settings| {
                    (settings.min_nm, settings.max_nm)
                });
                let width = (max - min) / count as f64;
                (0..count)
                    .map(|i| (min + (i as f64 + 0.5) * width, 1.0 / count as f64))
                    .collect()
            }
            _ => spectral
                .discrete_samples(DiscreteSpacing::EqualPower, SampleAllocation::Total(count))?,
        };
        let mut beam = BeamSpectralXyz {
            total_xyz: [0.0; 3],
            per_wavelength: Vec::new(),
        };
        let total = quadrature.len() * launches.len();
        for (state, launch) in launches.iter().enumerate() {
            for (i, chunk) in quadrature.chunks(8).enumerate() {
                if !progress(state * quadrature.len() + i * 8, total) {
                    return Ok(None);
                }
                let part = tracer.trace_spectral_xyz(launch, chunk, OBSERVER)?;
                for (sum, component) in beam.total_xyz.iter_mut().zip(part.total_xyz) {
                    *sum += component;
                }
                beam.per_wavelength.extend(part.per_wavelength);
            }
        }
        if !progress(total, total) {
            return Ok(None);
        }
        let mut map = eyebox.colour_map_from_beam(&beam, &config)?;
        if beam
            .per_wavelength
            .iter()
            .any(|(_, _, trace)| trace.interactions >= beam_config.max_interactions)
        {
            map.warnings
                .push("M1 reached the interaction limit at some wavelengths.".into());
        }
        (map, Vec::new())
    } else {
        let mut source =
            StochasticSource::with_axes(centre, forward, Vec3::y(), launch.wavelength_nm)?
                .with_pupil(PupilDomain::Rectangle {
                    half_x_mm: half_x,
                    half_y_mm: half_y,
                })?;
        let domain = settings.map_or_else(
            || WavelengthDomain::Spectral(spectral.clone()),
            |s| s.wavelength(spectral.clone()),
        );
        source = source.with_wavelength(domain.clone())?;
        if let Some(settings) = settings {
            source = source.with_sequence(settings.sequence());
        }
        let count = settings.map_or(RAYS_PER_BATCH, |s| s.rays);
        if let Some(settings) = settings.filter(|s| s.solver == Solver::Stochastic) {
            let coefficient = settings.coefficient();
            let eyebox =
                eyebox.with_sub_bin(if estimator == Estimator::Cic && coefficient.is_none() {
                    SubBin::CloudInCell
                } else {
                    SubBin::Nearest
                });
            let run = StochasticRun {
                scene,
                eyebox: &eyebox,
                source: &source,
                settings,
                report: &config,
            };
            let result = if let Some(coefficient) = coefficient {
                let launch = BeamLaunch::new(polygon.to_vec(), forward, settings.min_nm, 1.0)?;
                run.controlled(&launch, coefficient, &mut progress)
            } else {
                run.plain(&mut progress)
            };
            let Some(map) = result? else {
                return Ok(None);
            };
            (map, Vec::new())
        } else {
            let importance = if let Some(settings) = settings {
                settings.hero.importance(&domain)?
            } else {
                HeroImportance::new(&domain, &HeroDensity::Color { observer: OBSERVER })?
            };
            let run = HeroRun {
                scene,
                eyebox: &eyebox,
                source: &source,
                settings,
                importance: &importance,
                report: &config,
                count,
                preset,
            };
            let trace = match settings.map_or(4, |s| s.hero.wavelengths) {
                1 => run.trace::<1>(&mut progress),
                2 => run.trace::<2>(&mut progress),
                3 => run.trace::<3>(&mut progress),
                4 => run.trace::<4>(&mut progress),
                5 => run.trace::<5>(&mut progress),
                6 => run.trace::<6>(&mut progress),
                7 => run.trace::<7>(&mut progress),
                _ => run.trace::<8>(&mut progress),
            };
            let Some(result) = trace? else {
                return Ok(None);
            };
            result
        }
    };
    Ok(Some(prepare_maps(map, &jackknife)))
}

struct StochasticRun<'a> {
    scene: &'a Scene,
    eyebox: &'a Eyebox,
    source: &'a StochasticSource,
    settings: &'a Settings,
    report: &'a ColourReportConfig,
}

impl StochasticRun<'_> {
    fn plain(
        &self,
        progress: &mut impl FnMut(usize, usize) -> bool,
    ) -> ColourResult<Option<ColourMap>> {
        let &Self {
            scene,
            eyebox,
            source,
            settings,
            report,
        } = self;
        let count = settings.rays;
        let launches = source.sample_batch(count, settings.seed)?;
        let grid = eyebox.grid();
        let mut xyz = vec![[0.0; 3]; grid.nx * grid.ny];
        let cfg = settings.trace(eyebox.detector);
        let window = settings
            .window_size()
            .map(|size| {
                Tracer::new(scene, &cfg)
                    .train_roulette_guide(&launches, Some(eyebox), None, (count / 32).max(1))
                    .map(|guide| {
                        WeightWindowConfig::new(Arc::new(GuideAdjointImportance::new(guide)))
                            .with_window_size(size)
                    })
            })
            .transpose()?;
        for (index, rays) in launches.chunks(128).enumerate() {
            if !progress(index * 128, count) {
                return Ok(None);
            }
            let cfg = TraceConfig {
                seed: cfg.seed.wrapping_add((index * 128) as u64),
                ..cfg.clone()
            };
            let mut tracer = Tracer::new(scene, &cfg);
            if let Some(window) = &window {
                tracer = tracer.with_weight_window(window);
            }
            let wavelengths: Vec<_> = rays.iter().map(|ray| ray.wavelength_nm).collect();
            let partial = if settings.polarized {
                let results = tracer.trace_polarized_unpolarized(rays)?;
                let [mut a, mut b] = [
                    Vec::with_capacity(rays.len()),
                    Vec::with_capacity(rays.len()),
                ];
                for [first, second] in results {
                    a.push(first.trace);
                    b.push(second.trace);
                }
                let mut first = eyebox.xyz_map_from_hits(scene, &a, &wavelengths, OBSERVER)?;
                let second = eyebox.xyz_map_from_hits(scene, &b, &wavelengths, OBSERVER)?;
                for (a, b) in first.xyz.iter_mut().zip(second.xyz) {
                    *a = std::array::from_fn(|i| (a[i] + b[i]) * 0.5);
                }
                first
            } else {
                eyebox.xyz_map_from_hits(scene, &tracer.trace(rays)?, &wavelengths, OBSERVER)?
            };
            for (sum, point) in xyz.iter_mut().zip(partial.xyz) {
                for (channel, component) in sum.iter_mut().zip(point) {
                    *channel += component;
                }
            }
        }
        if !progress(count, count) {
            return Ok(None);
        }
        Ok(Some(ColourMap::from_xyz_map(
            grid,
            XyzMap::from_xyz(grid.nx, grid.ny, xyz)?,
            [0.0; 3],
            0.0,
            0.0,
            report,
        )?))
    }

    fn controlled(
        &self,
        launch: &BeamLaunch,
        coefficient: CvCoefficient,
        progress: &mut impl FnMut(usize, usize) -> bool,
    ) -> ColourResult<Option<ColourMap>> {
        let &Self {
            scene,
            eyebox,
            source,
            settings,
            report,
        } = self;
        if !progress(0, 3) {
            return Ok(None);
        }
        let beam = settings.beam(eyebox.detector).with_polarized(false);
        let baseline = BeamTracer::new(scene, &beam)?.trace_field(launch)?;
        if baseline.interactions >= beam.max_interactions {
            return Err("The scalar control reached its interaction limit.".into());
        }
        let control = ControlMap::from_beam_result(&baseline, eyebox)?;
        let cfg = settings.trace(eyebox.detector);
        let mut tracer = Tracer::new(scene, &cfg);
        let window = settings
            .window_size()
            .map(|size| {
                let count = (settings.rays / 32).max(1);
                let launches = source.sample_batch(count, settings.seed.wrapping_add(1 << 32))?;
                Tracer::new(scene, &cfg)
                    .train_roulette_guide(&launches, Some(eyebox), None, count)
                    .map(|guide| {
                        WeightWindowConfig::new(Arc::new(GuideAdjointImportance::new(guide)))
                            .with_window_size(size)
                    })
            })
            .transpose()?;
        if let Some(window) = &window {
            tracer = tracer.with_weight_window(window);
        }
        let pilot = if let CvCoefficient::PilotOptimal { pilot_batches } = coefficient {
            pilot_batches
        } else {
            0
        };
        let target = TargetError::sampled(0.01)
            .with_batch_rays(settings.rays)
            .with_min_batches(2)
            .with_max_rays((2 + pilot) * settings.rays);
        let grid = eyebox.grid();
        let mut energy = vec![0.0; grid.nx * grid.ny];
        for (i, state) in JonesVector::orthogonal_pair().iter().enumerate() {
            if !progress(i + 1, 3) {
                return Ok(None);
            }
            let result = tracer.trace_to_target_sampled_cv(
                source,
                eyebox,
                state,
                &target,
                &control,
                coefficient,
            )?;
            for (sum, estimate) in energy.iter_mut().zip(result.map) {
                *sum += estimate * 0.5;
            }
        }
        if !progress(3, 3) {
            return Ok(None);
        }
        let cmf = cmf(OBSERVER, launch.wavelength_nm);
        let xyz = energy
            .iter()
            .map(|&energy| cmf.map(|component| component * energy.max(0.0)))
            .collect();
        let in_grid = energy.iter().map(|&energy| energy.max(0.0)).sum();
        let mut map = ColourMap::from_xyz_map(
            grid,
            XyzMap::from_xyz(grid.nx, grid.ny, xyz)?,
            [0.0; 3],
            in_grid,
            0.0,
            report,
        )?;
        if energy.iter().any(|&value| value < 0.0) {
            map.warnings
                .push("Negative control-variate cell estimates were clipped for display.".into());
        }
        Ok(Some(map))
    }
}

struct HeroRun<'a> {
    scene: &'a Scene,
    eyebox: &'a Eyebox,
    source: &'a StochasticSource,
    settings: Option<&'a Settings>,
    importance: &'a HeroImportance,
    report: &'a ColourReportConfig,
    count: usize,
    preset: Preset,
}

impl HeroRun<'_> {
    fn trace<const N: usize>(
        &self,
        progress: &mut impl FnMut(usize, usize) -> bool,
    ) -> ColourResult<Option<(ColourMap, Vec<ColourMap>)>> {
        let hero = self
            .settings
            .map_or_else(HeroConfig::for_colour, Settings::hero);
        let polarized = self.settings.is_some_and(|s| s.polarized);
        let batch_count = self
            .settings
            .map_or(BATCHES, |settings| settings.hero.batches);
        let total = batch_count * self.count;
        let mut batches = Vec::with_capacity(batch_count);
        let mut polarized_batches = Vec::with_capacity(batch_count);
        for batch in 0..batch_count {
            let seed = self
                .settings
                .map_or(49, |s| s.seed)
                .wrapping_add(batch as u64);
            let rays = if let Some(settings) = self.settings {
                let (wavelengths, weight) = packet::<N>(
                    self.importance,
                    settings.sequence(),
                    settings.seed,
                    batch,
                    true,
                );
                let launches = self.source.sample_batch(self.count, seed)?;
                launches
                    .into_iter()
                    .map(|ray| {
                        HeroRay::new(
                            ray.origin,
                            ray.direction,
                            wavelengths,
                            weight.map(|w| w * ray.energy),
                        )
                    })
                    .collect::<Result<Vec<_>, _>>()?
            } else {
                self.source
                    .sample_hero_batch::<N>(self.count, seed, self.importance)?
            };
            let window = if let Some(settings) = self.settings
                && let Some(size) = settings.window_size()
            {
                let launches = self
                    .source
                    .sample_batch((self.count / 32).max(1), seed.wrapping_add(1 << 32))?;
                let cfg = settings.trace(self.eyebox.detector);
                let guide = Tracer::new(self.scene, &cfg).train_roulette_guide(
                    &launches,
                    Some(self.eyebox),
                    None,
                    launches.len(),
                )?;
                Some(
                    WeightWindowConfig::new(Arc::new(GuideAdjointImportance::new(guide)))
                        .with_window_size(size),
                )
            } else {
                None
            };
            let mut traced = Vec::new();
            let mut traced_polarized = Vec::new();
            for (chunk, rays) in rays.chunks(128).enumerate() {
                let offset = batch * self.count + chunk * 128;
                if !progress(offset, total) {
                    return Ok(None);
                }
                let trace_config = self.settings.map_or_else(
                    || {
                        if matches!(self.preset, Preset::Facets | Preset::Facets2d) {
                            TraceConfig::roulette(offset as u64)
                        } else {
                            TraceConfig::deterministic()
                        }
                        .with_max_depth(160)
                        .with_energy_cutoff(1e-8)
                    },
                    |s| TraceConfig {
                        seed: s.seed.wrapping_add(offset as u64),
                        ..s.trace(self.eyebox.detector)
                    },
                );
                let mut tracer = Tracer::new(self.scene, &trace_config);
                if let Some(window) = &window {
                    tracer = tracer.with_weight_window(window);
                }
                if polarized {
                    traced_polarized.extend(tracer.trace_hero_polarized_unpolarized(rays, &hero)?);
                } else {
                    traced.extend(tracer.trace_hero(rays, &hero)?);
                }
            }
            if polarized {
                polarized_batches.push(traced_polarized);
            } else {
                batches.push(traced);
            }
        }
        if !progress(total, total) {
            return Ok(None);
        }
        let (map, singles) = if polarized {
            (
                self.eyebox.colour_map_from_hero_unpolarized_batches(
                    self.scene,
                    &polarized_batches,
                    self.report,
                )?,
                polarized_batches
                    .iter()
                    .map(|batch| {
                        self.eyebox
                            .colour_map_from_hero_unpolarized(self.scene, batch, self.report)
                    })
                    .collect::<Result<Vec<_>, _>>()?,
            )
        } else {
            (
                self.eyebox
                    .colour_map_from_hero_batches(self.scene, &batches, self.report)?,
                batches
                    .iter()
                    .map(|batch| {
                        self.eyebox
                            .colour_map_from_hero(self.scene, batch, self.report)
                    })
                    .collect::<Result<Vec<_>, _>>()?,
            )
        };
        let mut jackknife = Vec::with_capacity(batch_count);
        for single in singles {
            if !progress(total, total) {
                return Ok(None);
            }
            let xyz = map
                .xyz
                .iter()
                .zip(single.xyz)
                .map(|(avg, omitted)| {
                    std::array::from_fn(|i| {
                        ((avg[i] * batch_count as f64 - omitted[i]) / (batch_count - 1) as f64)
                            .max(0.0)
                    })
                })
                .collect();
            jackknife.push(ColourMap::from_xyz_map(
                map.grid,
                XyzMap::from_xyz(map.nx, map.ny, xyz)?,
                [0.0; 3],
                0.0,
                0.0,
                self.report,
            )?);
        }
        Ok(Some((map, jackknife)))
    }
}

fn valid_cct(map: &ColourMap, i: usize) -> Option<f64> {
    map.cct_k[i].filter(|_| map.cct_valid[i])
}

fn chroma_delta_e(map: &ColourMap, i: usize) -> Option<f64> {
    let xyz = map.xyz[i];
    let white = map.summary.reference_xyz;
    if map.excluded[i] || xyz[1] <= 0.0 || white[1] <= 0.0 {
        return None;
    }
    // Both Lab colours have L*=100 against the same, luminance-matched white.
    let scale = xyz[1] / white[1];
    let matched = [white[0] * scale, xyz[1], white[2] * scale];
    Some(delta_e2000_xyz(xyz, matched, matched))
}

fn prepare_maps(map: ColourMap, jackknife: &[ColourMap]) -> ColourAnalysis {
    let uncertainty = map.cell_uncertainty.as_ref();
    let jackknife_se = |i, get: fn(&ColourMap, usize) -> Option<f64>| {
        let b = jackknife.len() as f64;
        if b < 2.0 {
            return None;
        }
        let mean = jackknife.iter().map(|m| get(m, i)).sum::<Option<f64>>()? / b;
        let squared = jackknife
            .iter()
            .map(|m| get(m, i).map(|x| (x - mean).powi(2)))
            .sum::<Option<f64>>()?;
        Some(((b - 1.0) / b * squared).sqrt())
    };
    let grid =
        |get: fn(&ColourMap, usize) -> Option<f64>, se: &dyn Fn(usize) -> Option<f64>| MetricGrid {
            values: (0..map.xyz.len()).map(|i| get(&map, i)).collect(),
            se: (0..map.xyz.len()).map(se).collect(),
        };
    let uv = grid(|m, i| m.delta_uv_prime[i], &|i| {
        jackknife_se(i, |m, i| m.delta_uv_prime[i])
    });
    let de_chroma = grid(chroma_delta_e, &|i| jackknife_se(i, chroma_delta_e));
    let de_full = grid(|m, i| m.delta_e2000[i], &|i| uncertainty?.delta_e2000_se[i]);
    let luminance = grid(|m, i| Some(m.luminance[i]), &|i| {
        Some(uncertainty?.luminance_se[i])
    });
    let cct = grid(valid_cct, &|i| jackknife_se(i, valid_cct));
    ColourAnalysis {
        map,
        uv,
        de_chroma,
        de_full,
        luminance,
        cct,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use taffeta_core::irradiance::MapGrid;

    #[test]
    fn chroma_delta_e_is_independent_of_lightness() -> ColourResult<()> {
        let white = [0.95047, 1.0, 1.08883];
        let grid = MapGrid::new((0.0, 2.0), (0.0, 1.0), 2, 1)?;
        let config = ColourReportConfig::default().with_white(ColourWhite::SourceWhite(white));
        let make_map = |low, high| -> ColourResult<ColourMap> {
            Ok(ColourMap::from_xyz_map(
                grid,
                XyzMap::from_xyz(2, 1, vec![white.map(|x| x * low), white.map(|x| x * high)])?,
                [0.0; 3],
                0.0,
                0.0,
                &config,
            )?)
        };
        let map = prepare_maps(
            make_map(0.1, 0.9)?,
            &[make_map(0.08, 0.92)?, make_map(0.12, 0.88)?],
        );
        for i in 0..2 {
            assert!(map.de_chroma.values[i].is_some_and(|x| x < 1e-9));
            assert!(map.de_chroma.se[i].is_some_and(|x| x < 1e-9));
            assert!(map.de_full.values[i].is_some_and(|x| x > 1.0));
        }
        Ok(())
    }
}
