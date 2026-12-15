//! Engine-backed spectral batch schedules.

use serde::{Deserialize, Serialize};
use taffeta_waveguide::{
    DispersionPolicy, HeroDensity, HeroImportance, HeroWavelengths, Sequence, Spectrum,
    WavelengthDomain,
};

use crate::{config::Settings, sources::Source};

/// Wavelength importance function.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Density {
    /// Weight the source by standard-observer colour matching functions.
    #[default]
    Color,
    /// Weight the source by the photopic response.
    Photometry,
    /// Sample the source directly.
    Radiometry,
    /// Weight the source by the user-entered response curve.
    Response,
    /// Use the engine's closed-form visible sampling function.
    VisibleFallback,
}

impl Density {
    /// Dropdown choices and labels.
    pub const OPTIONS: &'static [(Self, &'static str)] = &[
        (Self::Color, "Color"),
        (Self::Photometry, "Photometry"),
        (Self::Radiometry, "Radiometry"),
        (Self::Response, "Response"),
        (Self::VisibleFallback, "Visible fallback"),
    ];
}

/// Configuration shared by the batch display and hero tracer.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct HeroSettings {
    /// Number of wavelengths in one packet.
    pub wavelengths: usize,
    /// Number of independently sampled spectral packets.
    pub batches: usize,
    /// Importance sampling mode.
    pub density: Density,
    /// Stop companion rays at a dispersive interaction.
    pub terminate: bool,
    /// Wavelength and relative response points.
    pub response: Vec<(f64, f64)>,
}

impl Default for HeroSettings {
    fn default() -> Self {
        Self {
            wavelengths: taffeta_waveguide::DEFAULT_HERO_WAVELENGTHS,
            batches: 6,
            density: Density::default(),
            terminate: DispersionPolicy::default() == DispersionPolicy::Terminate,
            response: vec![(380.0, 1.0), (780.0, 1.0)],
        }
    }
}

impl HeroSettings {
    /// Validate viewer limits for batch count and packet width.
    pub fn validate(&self) -> Result<(), &'static str> {
        if !(1..=8).contains(&self.wavelengths) {
            return Err("Wavelengths per batch must be in 1–8.");
        }
        if !(2..=128).contains(&self.batches) {
            return Err("Hero batches must be in 2–128.");
        }
        Ok(())
    }

    /// The engine policy after dispersion separates companions.
    pub fn dispersion(&self) -> DispersionPolicy {
        if self.terminate {
            DispersionPolicy::Terminate
        } else {
            DispersionPolicy::Split
        }
    }

    /// Compile the exact engine density from a configured wavelength domain.
    pub fn importance(
        &self,
        domain: &WavelengthDomain,
    ) -> taffeta_waveguide::Result<HeroImportance> {
        let density = match self.density {
            Density::Color => HeroDensity::default(),
            Density::Photometry => HeroDensity::Photometry,
            Density::Radiometry => HeroDensity::Radiometry,
            Density::Response => HeroDensity::Response(Spectrum::new(&self.response)?),
            Density::VisibleFallback => HeroDensity::VisibleFallback,
        };
        HeroImportance::new(domain, &density)
    }
}

/// Text input for a tabulated detector response.
pub fn parse_response(text: &str) -> Result<Vec<(f64, f64)>, String> {
    let pairs: Vec<_> = text
        .split_whitespace()
        .map(|pair| {
            let (nm, response) = pair
                .split_once(':')
                .ok_or("Use wavelength:response pairs.")?;
            let nm = nm
                .parse::<f64>()
                .map_err(|_| "Invalid response wavelength.")?;
            if !(1.0..=100_000.0).contains(&nm) {
                return Err("Response wavelength must be in 1–100000 nm.");
            }
            let response = response
                .parse::<f64>()
                .map_err(|_| "Invalid relative response.")?;
            Ok((nm, response))
        })
        .collect::<Result<_, &str>>()?;
    Spectrum::new(&pairs).map_err(|error| error.to_string())?;
    Ok(pairs)
}

/// One row of the batch table.
#[derive(Clone, Debug, PartialEq)]
pub struct Batch {
    /// One-based batch number.
    pub index: usize,
    /// Wavelengths, hero first, in nm.
    pub wavelengths_nm: Vec<f64>,
    /// Sampling density per wavelength in inverse nm, absent for delta distributions.
    pub pdf: Vec<Option<f64>>,
    /// Fractional spectral weights per unit launch flux.
    pub weight: Vec<f64>,
}

/// Curve and batch table shown in the hero pane.
pub struct Preview {
    /// Bounds of plotted wavelengths in nm.
    pub bounds: (f64, f64),
    /// Wavelength, source PDF and importance PDF, each in inverse nm.
    pub curves: Vec<(f64, f64, f64)>,
    /// Spectral weights used for each launch batch.
    pub batches: Vec<Batch>,
}

/// Prepare the plot directly from the same importance sampler used by the trace.
pub fn preview(
    source: &Source,
    settings: &Settings,
) -> Result<Preview, Box<dyn std::error::Error>> {
    settings.hero.validate()?;
    let spectral = source.spectral()?;
    let domain = settings.wavelength(spectral.clone());
    let importance = settings.hero.importance(&domain)?;
    let batches = batches(
        &settings.hero,
        &importance,
        settings.sequence(),
        settings.seed,
        true,
    );
    let bounds = batches
        .iter()
        .flat_map(|batch| batch.wavelengths_nm.iter().copied())
        .fold((380.0_f64, 780.0_f64), |(lo, hi), nm| {
            (lo.min(nm), hi.max(nm))
        });
    let mut curves: Vec<_> = (0..=8000)
        .map(|i| {
            let nm = bounds.0 + f64::from(i) / 8000.0 * (bounds.1 - bounds.0);
            (nm, spectral.pdf(nm), importance.pdf(nm).unwrap_or(0.0))
        })
        .collect();
    let step = (bounds.1 - bounds.0) / 8000.0;
    let [source_area, sampling_area] = curves.windows(2).fold([0.0; 2], |[s, d], pair| {
        [
            s + (pair[0].1 + pair[1].1) * 0.5 * step,
            d + (pair[0].2 + pair[1].2) * 0.5 * step,
        ]
    });
    for (_, source, sampling) in &mut curves {
        if source_area > 0.0 {
            *source /= source_area;
        }
        if sampling_area > 0.0 {
            *sampling /= sampling_area;
        }
    }
    Ok(Preview {
        bounds,
        curves,
        batches,
    })
}

/// Exact wavelengths and weights used by one traced batch.
pub(crate) fn packet<const N: usize>(
    importance: &HeroImportance,
    sequence: Sequence,
    seed: u64,
    index: usize,
    independent: bool,
) -> (HeroWavelengths<N>, [f64; N]) {
    let u = if independent {
        sequence.point::<1>(0, seed.wrapping_add(index as u64))[0]
    } else {
        sequence.point::<5>(0, seed.wrapping_add(index as u64))[4]
    };
    importance.sample(u)
}

/// Assemble a display table directly from the engine's sample packets.
pub fn batches(
    settings: &HeroSettings,
    importance: &HeroImportance,
    sequence: Sequence,
    seed: u64,
    independent: bool,
) -> Vec<Batch> {
    fn row<const N: usize>(
        importance: &HeroImportance,
        sequence: Sequence,
        seed: u64,
        index: usize,
        independent: bool,
    ) -> Batch {
        let (wavelengths, weight) = packet::<N>(importance, sequence, seed, index, independent);
        Batch {
            index: index + 1,
            wavelengths_nm: wavelengths.wavelengths_nm.to_vec(),
            pdf: wavelengths
                .wavelengths_nm
                .iter()
                .map(|&nm| importance.pdf(nm))
                .collect(),
            weight: weight.to_vec(),
        }
    }
    (0..settings.batches)
        .map(|index| {
            let row = match settings.wavelengths {
                1 => row::<1>,
                2 => row::<2>,
                3 => row::<3>,
                4 => row::<4>,
                5 => row::<5>,
                6 => row::<6>,
                7 => row::<7>,
                _ => row::<8>,
            };
            row(importance, sequence, seed, index, independent)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn preview_normalizes_both_curves_on_the_display_band() -> Result<(), Box<dyn std::error::Error>>
    {
        let preview = preview(&Source::D65, &Settings::default())?;
        let [source, sampling] = preview.curves.windows(2).fold([0.0; 2], |[s, d], p| {
            let width = p[1].0 - p[0].0;
            [
                s + width * (p[0].1 + p[1].1) / 2.0,
                d + width * (p[0].2 + p[1].2) / 2.0,
            ]
        });
        assert!((source - 1.0).abs() < 1e-9);
        assert!((sampling - 1.0).abs() < 1e-9);
        Ok(())
    }

    #[test]
    fn table_matches_engine_hero_wavelengths() -> taffeta_waveguide::Result<()> {
        let settings = HeroSettings {
            density: Density::Radiometry,
            ..HeroSettings::default()
        };
        let domain = WavelengthDomain::Band {
            min_nm: 430.0,
            max_nm: 710.0,
        };
        let importance = settings.importance(&domain)?;
        let rows = batches(&settings, &importance, Sequence::Sobol, u64::MAX, true);
        for (index, row) in rows.iter().enumerate() {
            let u = Sequence::Sobol.point::<1>(0, u64::MAX.wrapping_add(index as u64))[0];
            let expected = HeroWavelengths::<4>::sample_uniform(u, 430.0, 710.0);
            for (nm, expected) in row.wavelengths_nm.iter().zip(expected.wavelengths_nm) {
                assert!((nm - expected).abs() < 1e-10);
            }
            assert_eq!(row.pdf, vec![Some(1.0 / 280.0); 4]);
            assert_eq!(row.weight, vec![0.25; 4]);
        }
        Ok(())
    }
}
