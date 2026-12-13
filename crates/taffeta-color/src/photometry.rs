//! Photometric flux, luminous efficacy and radiometric-to-photometric unit helpers.

use navette::color::photometry::Vision;

use crate::ColorError;
use crate::cie::{interp_1d, lef_wavelengths, photometry_engine, photopic_v};
use crate::spectrum::validate_wavelength_grid;

/// CIE maximum spectral luminous efficacy of radiation for photopic vision (lm/W),
/// at 540 THz (555.016 nm in standard air).
pub const KM_PHOTOPIC: f64 = 683.002;

/// CIE maximum spectral luminous efficacy of radiation for scotopic vision (lm/W).
pub const KM_SCOTOPIC: f64 = 1700.05;

/// Compute photopic luminous flux (in lumens) from a spectral power distribution
/// `(wavelengths_nm, power_w)` in W/nm using trapezoidal integration against
/// CIE `V(λ)` and [`KM_PHOTOPIC`] = `683.002` lm/W.
pub fn luminous_flux_lm(wavelengths_nm: &[f64], power_w: &[f64]) -> Result<f64, ColorError> {
    validate_wavelength_grid(wavelengths_nm, power_w, "luminous_flux_lm")?;
    let mut integral = 0.0;
    let mut prev_f = power_w[0] * photopic_v(wavelengths_nm[0]);
    for i in 1..wavelengths_nm.len() {
        let d_lambda = wavelengths_nm[i] - wavelengths_nm[i - 1];
        let f = power_w[i] * photopic_v(wavelengths_nm[i]);
        integral += 0.5 * (prev_f + f) * d_lambda;
        prev_f = f;
    }
    Ok(KM_PHOTOPIC * integral)
}

/// Compute photopic luminous flux (in lumens) from discrete spectral lines
/// `(wavelength_nm, power_w)` using [`KM_PHOTOPIC`] = `683.002` lm/W.
pub fn luminous_flux_lines_lm(lines: &[(f64, f64)]) -> f64 {
    lines
        .iter()
        .map(|&(nm, power_w)| KM_PHOTOPIC * power_w * photopic_v(nm))
        .sum()
}

/// Photopic luminous efficacy (lm/W) of monochromatic radiation at `wavelength_nm`,
/// equal to `KM_PHOTOPIC * V(λ)`.
pub fn luminous_efficacy(wavelength_nm: f64) -> f64 {
    KM_PHOTOPIC * photopic_v(wavelength_nm)
}

/// Luminous efficacy of radiation (lm/W) of a spectrum `(wavelengths_nm, power_w)`,
/// defined as photopic luminous flux divided by total radiant flux over the grid.
///
/// Returns `0.0` if the integrated radiant flux is non-positive.
pub fn spectral_luminous_efficacy(wavelengths_nm: &[f64], power_w: &[f64]) -> Result<f64, ColorError> {
    let phi_v = luminous_flux_lm(wavelengths_nm, power_w)?;
    let mut phi_e = 0.0;
    for i in 1..wavelengths_nm.len() {
        let d_lambda = wavelengths_nm[i] - wavelengths_nm[i - 1];
        phi_e += 0.5 * (power_w[i - 1] + power_w[i]) * d_lambda;
    }
    if phi_e > 0.0 { Ok(phi_v / phi_e) } else { Ok(0.0) }
}

fn resample_for_engine(wavelengths_nm: &[f64], power_w: &[f64]) -> Vec<f64> {
    lef_wavelengths()
        .iter()
        .map(|&wl| interp_1d(wavelengths_nm, power_w, wl))
        .collect()
}

/// Compute scotopic luminous flux (in lumens) via navette's `PhotometryEngine`.
///
/// Because navette's engine operates on the fixed 1 nm CIE table grid
/// (360–830 nm), the input spectrum is linearly resampled onto that grid
/// (zero outside the input grid's bounds).
pub fn scotopic_flux_lm(wavelengths_nm: &[f64], power_w: &[f64]) -> Result<f64, ColorError> {
    validate_wavelength_grid(wavelengths_nm, power_w, "scotopic_flux_lm")?;
    let resampled = resample_for_engine(wavelengths_nm, power_w);
    Ok(photometry_engine().calculate_flux(&resampled, Vision::Scotopic, 0.0, 1.0))
}

/// Compute mesopic luminous flux (in lumens) via navette's `PhotometryEngine`.
///
/// `m` is the mesopic adaptation factor (`0.0` = pure scotopic, `1.0` = pure
/// photopic), clamped to `[0.0, 1.0]`. The input spectrum is linearly resampled
/// onto navette's 1 nm CIE table grid (360–830 nm).
pub fn mesopic_flux_lm(wavelengths_nm: &[f64], power_w: &[f64], m: f64) -> Result<f64, ColorError> {
    validate_wavelength_grid(wavelengths_nm, power_w, "mesopic_flux_lm")?;
    let resampled = resample_for_engine(wavelengths_nm, power_w);
    Ok(photometry_engine().calculate_flux(&resampled, Vision::Mesopic, m.clamp(0.0, 1.0), 1.0))
}

/// Convert monochromatic irradiance in W/mm² at `wavelength_nm` to illuminance
/// in lux (lm/m²), using `1 W/mm² = 10⁶ W/m²`.
pub fn irradiance_w_mm2_to_illuminance_lux(irradiance_w_mm2: f64, wavelength_nm: f64) -> f64 {
    irradiance_w_mm2 * 1.0e6 * luminous_efficacy(wavelength_nm)
}

/// Convert spectral irradiance in W/(mm²·nm) to illuminance in lux (lm/m²),
/// using `1 W/mm² = 10⁶ W/m²`.
pub fn spectral_irradiance_w_mm2_to_illuminance_lux(
    wavelengths_nm: &[f64],
    irradiance_w_mm2_per_nm: &[f64],
) -> Result<f64, ColorError> {
    luminous_flux_lm(wavelengths_nm, irradiance_w_mm2_per_nm).map(|lm_per_mm2| lm_per_mm2 * 1.0e6)
}

/// Convert monochromatic radiance in W/(mm²·sr) at `wavelength_nm` to
/// luminance in cd/m², using `1 W/mm² = 10⁶ W/m²`.
pub fn radiance_w_mm2_sr_to_luminance_cd_m2(radiance_w_mm2_sr: f64, wavelength_nm: f64) -> f64 {
    radiance_w_mm2_sr * 1.0e6 * luminous_efficacy(wavelength_nm)
}

/// Convert eyebox illuminance (in lux = lm/m²) for a field subtending
/// `solid_angle_sr` steradians to virtual-image luminance in cd/m².
///
/// Assumes uniform luminance across the field's solid angle at the eyebox and
/// small incidence angles (`cos θ ≈ 1`, or that `solid_angle_sr` is already
/// the projected solid angle): `L_v = E_v / Ω`. Returns `0.0` if
/// `solid_angle_sr <= 0.0` or non-finite.
pub fn luminance_cd_m2(illuminance_lux: f64, solid_angle_sr: f64) -> f64 {
    if solid_angle_sr.is_finite() && solid_angle_sr > 0.0 {
        illuminance_lux / solid_angle_sr
    } else {
        0.0
    }
}
