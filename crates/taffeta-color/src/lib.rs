//! Colourimetry, display colour, photometry and colour-uniformity metrics for Taffeta.
//!
//! This crate operates on plain `f64` slices and arrays, with no dependency on
//! `taffeta-core`, so sequential tracers, waveguide analysers, Python bindings
//! and the viewer can all use it without dependency cycles.
//!
//! All CIE standard observer tables, illuminants, luminous efficiency curves,
//! colour-space matrices and colour-difference kernels are provided by
//! [navette] (`navette::color`). The underlying CIE datasets are published by
//! the International Commission on Illumination (CIE) and embedded by navette;
//! no CIE tables or transformation matrices are duplicated here.

mod cie;
mod display;
mod map;
mod photometry;
mod spectrum;

use thiserror::Error;

pub use cie::{Observer, cmf, illuminant_d65, photopic_v};
pub use display::{wavelength_display_rgb, wavelength_display_rgb_weighted, xyz_to_display_rgb};
pub use map::{
    ChromaticityUniformity, DEFAULT_JND_DELTA_E2000, DEFAULT_JND_DELTA_UV_PRIME, DEFAULT_RELATIVE_LUMINANCE_THRESHOLD,
    DeltaMap, LuminanceUniformity, ReferenceWhite, XyzMap, delta_e2000_xyz,
};
/// Look up a named CIE illuminant in the existing navette catalogue.
pub use navette::color::cie::illuminant as named_illuminant;
pub use photometry::{
    KM_PHOTOPIC, KM_SCOTOPIC, irradiance_w_mm2_to_illuminance_lux, luminance_cd_m2, luminous_efficacy,
    luminous_flux_lines_lm, luminous_flux_lm, mesopic_flux_lm, radiance_w_mm2_sr_to_luminance_cd_m2, scotopic_flux_lm,
    spectral_irradiance_w_mm2_to_illuminance_lux, spectral_luminous_efficacy,
};
pub use spectrum::{
    MCCAMY_CCT_MAX_K, MCCAMY_CCT_MIN_K, MCCAMY_MAX_DUV, cct_mccamy, cct_mccamy_checked, lines_to_xyz, spectrum_to_xyz,
    uv_prime, xy,
};

/// Errors returned when validating spectral grids or colour-map dimensions.
#[derive(Debug, Error, Clone, PartialEq, Eq)]
pub enum ColorError {
    /// Two input slices had different lengths.
    #[error("length mismatch for {context}: expected {expected}, got {actual}")]
    LengthMismatch {
        /// Description of the mismatched inputs.
        context: &'static str,
        /// Expected slice length.
        expected: usize,
        /// Actual slice length.
        actual: usize,
    },

    /// A spectral grid had fewer than two wavelength samples.
    #[error("spectral grid needs at least 2 samples for integration, got {count}")]
    TooFewSamples {
        /// Number of samples provided.
        count: usize,
    },

    /// A wavelength grid was not strictly increasing or contained non-finite values.
    #[error("wavelength grid must be finite and strictly increasing (failed at index {index})")]
    NonIncreasingWavelengths {
        /// Index of the offending sample.
        index: usize,
    },
}
