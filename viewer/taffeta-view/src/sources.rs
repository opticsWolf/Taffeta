//! Built-in and user-defined spectral sources.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use taffeta_color::named_illuminant;
use taffeta_core::sampling::{SpectralLine, SpectralSource, Spectrum};

use crate::preferences::ConfigDocument;

type SourceResult<T> = Result<T, Box<dyn std::error::Error>>;

/// One Gaussian or split-Gaussian channel.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Channel {
    /// Peak position in nm.
    pub peak_nm: f64,
    /// Full width at half maximum in nm measured from the blue side.
    pub fwhm_nm: f64,
    /// Red-side FWHM in nm for a split Gaussian.
    pub red_fwhm_nm: Option<f64>,
    /// Integrated power relative to the other channels.
    pub power: f64,
}

/// A custom spectrum stored in user preferences.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum CustomSource {
    /// Red, green, and blue channels in order.
    Rgb([Channel; 3]),
    /// A snapshot of a catalogue table with an optional wavelength shift.
    Tabulated {
        /// Wavelength in nm and relative power pairs.
        points: Vec<(f64, f64)>,
        /// Shift applied to each wavelength, in nm.
        shift_nm: f64,
    },
}

impl Default for CustomSource {
    fn default() -> Self {
        Self::rgb([24.0, 34.0, 19.0])
    }
}

impl CustomSource {
    fn rgb(widths: [f64; 3]) -> Self {
        let peaks = [630.0, 532.0, 460.0];
        Self::Rgb(std::array::from_fn(|i| Channel {
            peak_nm: peaks[i],
            fwhm_nm: widths[i],
            red_fwhm_nm: None,
            power: 1.0,
        }))
    }

    /// Convert and validate against the engine's spectral model.
    pub fn spectral(&self) -> SourceResult<SpectralSource> {
        match self {
            Self::Rgb(channels) => {
                let mut lines = Vec::new();
                for channel in channels {
                    if !(1.0..=2000.0).contains(&channel.peak_nm) {
                        return Err("Peak wavelength must be in 1–2000 nm.".into());
                    }
                    if !(0.01..=500.0).contains(&channel.fwhm_nm)
                        || channel
                            .red_fwhm_nm
                            .is_some_and(|width| !(0.01..=500.0).contains(&width))
                    {
                        return Err("FWHM must be in 0.01–500 nm.".into());
                    }
                    if !(0.0..=1e6).contains(&channel.power) {
                        return Err("Relative power must be in 0–1000000.".into());
                    }
                    if channel.power == 0.0 {
                        continue;
                    }
                    lines.push(match channel.red_fwhm_nm {
                        Some(red) => SpectralLine::split_gaussian(
                            channel.peak_nm,
                            channel.fwhm_nm,
                            red,
                            channel.power,
                        )?,
                        None => {
                            SpectralLine::gaussian(channel.peak_nm, channel.fwhm_nm, channel.power)?
                        }
                    });
                }
                Ok(SpectralSource::new(lines)?)
            }
            Self::Tabulated { points, shift_nm } => {
                if !(-200.0..=200.0).contains(shift_nm) {
                    return Err("The wavelength shift must be in −200 to 200 nm.".into());
                }
                let samples: Vec<_> = points
                    .iter()
                    .map(|&(nm, power)| (nm + shift_nm, power))
                    .collect();
                Ok(SpectralSource::single(SpectralLine::tabulated(
                    Spectrum::new(&samples)?,
                    1.0,
                )?)?)
            }
        }
    }
}

/// Spectral source shared by the dropdown, CLI, preview and tracer.
#[derive(Clone, Debug, Default, PartialEq)]
pub enum Source {
    /// CIE standard daylight.
    #[default]
    D65,
    /// Viewer Gaussian RGB emitter.
    Led,
    /// Viewer narrow Gaussian RGB emitter.
    Laser,
    /// Other named navette illuminant.
    Illuminant(&'static str),
    /// User-owned, editable spectrum.
    Custom(String, CustomSource),
}

// Navette 0.12 exposes named retrieval and file keys. These are its short
// illuminant keys, independent of which file provides the wavelength grid.
const ILLUMINANTS: &[&str] = &[
    "A", "C", "D55", "D75", "ID50", "ID65", "L41", "FL1", "FL2", "FL3", "FL4", "FL5", "FL6", "FL7",
    "FL8", "FL9", "FL10", "FL11", "FL12", "FL3.1", "FL3.2", "FL3.3", "FL3.4", "FL3.5", "FL3.6",
    "FL3.7", "FL3.8", "FL3.9", "FL3.10", "FL3.11", "FL3.12", "FL3.13", "FL3.14", "FL3.15", "HP1",
    "HP2", "HP3", "HP4", "HP5", "LED-B1", "LED-B2", "LED-B3", "LED-B4", "LED-B5", "LED-BH1",
    "LED-RGB1", "LED-V1", "LED-V2",
];

impl Source {
    /// Built-in catalogue entries in dropdown order.
    pub fn catalogue() -> impl Iterator<Item = Self> {
        [Self::D65, Self::Led, Self::Laser]
            .into_iter()
            .chain(ILLUMINANTS.iter().copied().map(Self::Illuminant))
    }

    /// Title used in the dropdown and preview.
    pub fn label(&self) -> &str {
        match self {
            Self::D65 => "D65",
            Self::Led => "RGB LED",
            Self::Laser => "RGB laser",
            Self::Illuminant(name) => name,
            Self::Custom(name, _) => name,
        }
    }

    /// Resolve legacy CLI aliases, catalogue names or a `custom:NAME` reference.
    pub fn from_flag(flag: &str, library: &SourceLibrary) -> Option<Self> {
        if let Some(name) = flag.strip_prefix("custom:") {
            return library
                .entries
                .get(name)
                .map(|model| Self::Custom(name.into(), model.clone()));
        }
        match flag.to_ascii_lowercase().as_str() {
            "d65" => Some(Self::D65),
            "led" | "rgb" | "rgb-led" => Some(Self::Led),
            "laser" | "rgb-laser" => Some(Self::Laser),
            _ => ILLUMINANTS
                .iter()
                .copied()
                .find(|name| name.eq_ignore_ascii_case(flag))
                .map(Self::Illuminant),
        }
    }

    /// Create an editable copy while preserving the original spectrum.
    pub fn editable_copy(&self) -> SourceResult<CustomSource> {
        match self {
            Self::Led => Ok(CustomSource::default()),
            Self::Laser => Ok(CustomSource::rgb([0.35; 3])),
            Self::Custom(_, model) => Ok(model.clone()),
            Self::D65 | Self::Illuminant(_) => {
                let (nm, power) = named_illuminant(self.label())?;
                let points = nm.into_iter().zip(power).collect();
                Ok(CustomSource::Tabulated {
                    points,
                    shift_nm: 0.0,
                })
            }
        }
    }

    /// Engine source used for both visualization and traces.
    pub fn spectral(&self) -> SourceResult<SpectralSource> {
        match self {
            Self::Custom(_, model) => model.spectral(),
            _ => self.editable_copy()?.spectral(),
        }
    }
}

/// Saved user sources.
#[derive(Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct SourceLibrary {
    /// Named source models.
    pub entries: BTreeMap<String, CustomSource>,
}

impl ConfigDocument for SourceLibrary {
    const FILE_NAME: &'static str = "sources.json";
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sources_round_trip() -> SourceResult<()> {
        let library = SourceLibrary {
            entries: [
                ("LED".into(), CustomSource::default()),
                ("Daylight".into(), Source::D65.editable_copy()?),
            ]
            .into(),
        };
        assert_eq!(
            library,
            serde_json::from_slice(&serde_json::to_vec(&library)?)?
        );
        Ok(())
    }

    #[test]
    fn flags_resolve_to_catalogue_or_custom_entries() -> SourceResult<()> {
        let library = SourceLibrary {
            entries: [("My source".into(), CustomSource::default())].into(),
        };
        for (flag, source) in [
            ("d65", Source::D65),
            ("led", Source::Led),
            ("rgb", Source::Led),
            ("laser", Source::Laser),
            ("fl3.5", Source::Illuminant("FL3.5")),
        ] {
            assert_eq!(Source::from_flag(flag, &library), Some(source.clone()));
            assert!(Source::catalogue().any(|entry| entry == source));
        }
        assert!(matches!(
            Source::from_flag("custom:My source", &library),
            Some(Source::Custom(..))
        ));
        assert!(Source::from_flag("invalid", &library).is_none());
        for source in Source::catalogue() {
            source
                .spectral()
                .map_err(|error| format!("{}: {error}", source.label()))?;
        }
        Ok(())
    }
}
