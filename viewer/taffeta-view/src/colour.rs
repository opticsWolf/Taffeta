//! Spectral sources, cancellable waveguide traces and eyebox colour data.

use taffeta_color::{
    Observer, XyzMap, cmf, delta_e2000_xyz, illuminant_d65, spectrum_to_xyz, uv_prime,
    wavelength_display_rgb, xyz_to_display_rgb,
};
use taffeta_core::Vec3;
use taffeta_core::aperture::ApertureShape;
use taffeta_core::irradiance::{AdaptiveKde, SubBin};
use taffeta_core::sampling::{
    DiscreteSpacing, SampleAllocation, SpectralLine, SpectralSource, Spectrum,
};
use taffeta_waveguide::{
    BeamConfig, BeamLaunch, BeamSpectralXyz, BeamTracer, ColourEstimator, ColourReportConfig,
    ColourWhite, Eyebox, HeroConfig, HeroDensity, HeroImportance, MergePolicy, PupilDomain,
    StochasticSource, SurfaceRole, TraceConfig, Tracer, WavelengthDomain,
};

use crate::presets::{Prescription, Preset};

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

/// Source spectra offered by the viewer.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Source {
    /// CIE standard daylight.
    #[default]
    D65,
    /// Three broad Gaussian LED emission bands.
    Led,
    /// Three narrow Gaussian laser emission lines.
    Laser,
}

impl Source {
    /// Choices in control order.
    pub const ALL: [Self; 3] = [Self::D65, Self::Led, Self::Laser];

    /// Control label.
    pub fn label(self) -> &'static str {
        match self {
            Self::D65 => "D65",
            Self::Led => "RGB LED",
            Self::Laser => "RGB laser",
        }
    }

    fn spectral(self) -> ColourResult<SpectralSource> {
        if self == Self::D65 {
            let (nm, power) = illuminant_d65();
            let samples: Vec<_> = nm.iter().copied().zip(power.iter().copied()).collect();
            return Ok(SpectralSource::single(SpectralLine::tabulated(
                Spectrum::new(&samples)?,
                1.0,
            )?)?);
        }
        let widths = if self == Self::Led {
            [24.0, 34.0, 19.0]
        } else {
            [0.35; 3]
        };
        let lines = [630.0, 532.0, 460.0]
            .into_iter()
            .zip(widths)
            .map(|(nm, width)| SpectralLine::gaussian(nm, width, 1.0))
            .collect::<Result<_, _>>()?;
        Ok(SpectralSource::new(lines)?)
    }

    /// Sample the normalized source density and integrate its XYZ for display.
    pub fn spectrum(self) -> ColourResult<SourceSpectrum> {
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
            rgb: xyz_to_display_rgb(xyz, xyz[1].recip()),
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
#[derive(Clone, Copy)]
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
    mut progress: impl FnMut(usize, usize) -> bool,
) -> ColourResult<Option<ColourAnalysis>> {
    let ColourRequest {
        preset,
        source,
        estimator,
        white,
    } = request;
    if !Estimator::choices(preset).contains(&estimator) {
        return Err("Estimator unavailable for this preset".into());
    }
    let Prescription::Waveguide { scene, rays } = preset.build()? else {
        return Err("No waveguide detector".into());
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
    let (map, jackknife) = if estimator == Estimator::M1 {
        let polygon = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
            .map(|(x, y)| centre + x * half_x * u + y * half_y * v);
        let launch = BeamLaunch::new(polygon.to_vec(), forward, launch.wavelength_nm, 1.0)?;
        let beam_config = BeamConfig::default()
            .with_eyebox(detector)
            .with_merge(MergePolicy::None)
            .with_energy_cutoff(1e-7)
            .with_max_interactions(12_000);
        let tracer = BeamTracer::new(&scene, &beam_config)?;
        let allocation = SampleAllocation::Total(64);
        let quadrature = spectral.discrete_samples(DiscreteSpacing::EqualPower, allocation)?;
        let mut beam = BeamSpectralXyz {
            total_xyz: [0.0; 3],
            per_wavelength: Vec::new(),
        };
        for (i, chunk) in quadrature.chunks(8).enumerate() {
            if !progress(i * 8, quadrature.len()) {
                return Ok(None);
            }
            let part = tracer.trace_spectral_xyz(&launch, chunk, OBSERVER)?;
            for (sum, component) in beam.total_xyz.iter_mut().zip(part.total_xyz) {
                *sum += component;
            }
            beam.per_wavelength.extend(part.per_wavelength);
        }
        if !progress(quadrature.len(), quadrature.len()) {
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
        let domain = WavelengthDomain::Spectral(spectral);
        let importance = HeroImportance::new(&domain, &HeroDensity::Color { observer: OBSERVER })?;
        let source = StochasticSource::with_axes(centre, forward, Vec3::y(), launch.wavelength_nm)?
            .with_pupil(PupilDomain::Rectangle {
                half_x_mm: half_x,
                half_y_mm: half_y,
            })?
            .with_wavelength(domain)?;
        let hero = HeroConfig::for_colour();
        let mut batches = Vec::with_capacity(BATCHES);
        for batch in 0..BATCHES {
            let seed = 49 + batch as u64;
            let rays = source.sample_hero_batch::<4>(RAYS_PER_BATCH, seed, &importance)?;
            let mut traced = Vec::with_capacity(RAYS_PER_BATCH);
            for (chunk, rays) in rays.chunks(128).enumerate() {
                if !progress(
                    batch * RAYS_PER_BATCH + chunk * 128,
                    BATCHES * RAYS_PER_BATCH,
                ) {
                    return Ok(None);
                }
                // Many coated facet paths branch repeatedly. Use the engine's
                // weighted roulette there, with an independent stream per chunk.
                let trace_config = if matches!(preset, Preset::Facets | Preset::Facets2d) {
                    TraceConfig::roulette((batch * RAYS_PER_BATCH + chunk * 128) as u64)
                } else {
                    TraceConfig::deterministic()
                }
                .with_max_depth(160)
                .with_energy_cutoff(1e-8);
                traced.extend(Tracer::new(&scene, &trace_config).trace_hero(rays, &hero)?);
            }
            batches.push(traced);
        }
        if !progress(BATCHES * RAYS_PER_BATCH, BATCHES * RAYS_PER_BATCH) {
            return Ok(None);
        }
        let map = eyebox.colour_map_from_hero_batches(&scene, &batches, &config)?;
        let mut jackknife = Vec::with_capacity(BATCHES);
        for batch in &batches {
            if !progress(BATCHES * RAYS_PER_BATCH, BATCHES * RAYS_PER_BATCH) {
                return Ok(None);
            }
            let single = eyebox.colour_map_from_hero(&scene, batch, &config)?;
            let xyz = map
                .xyz
                .iter()
                .zip(single.xyz)
                .map(|(avg, omitted)| {
                    std::array::from_fn(|i| {
                        ((avg[i] * BATCHES as f64 - omitted[i]) / (BATCHES - 1) as f64).max(0.0)
                    })
                })
                .collect();
            jackknife.push(ColourMap::from_xyz_map(
                map.grid,
                XyzMap::from_xyz(map.nx, map.ny, xyz)?,
                [0.0; 3],
                0.0,
                0.0,
                &config,
            )?);
        }
        (map, jackknife)
    };
    Ok(Some(prepare_maps(map, &jackknife)))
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
