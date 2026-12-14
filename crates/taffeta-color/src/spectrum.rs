//! Emissive spectrum-to-XYZ integration and chromaticity helpers.

use navette::color::common::xyz_to_uv_prime;

use crate::ColorError;
use crate::cie::{Observer, cmf};

pub(crate) fn validate_wavelength_grid(
    wavelengths_nm: &[f64],
    values: &[f64],
    context: &'static str,
) -> Result<(), ColorError> {
    if wavelengths_nm.len() != values.len() {
        return Err(ColorError::LengthMismatch {
            context,
            expected: wavelengths_nm.len(),
            actual: values.len(),
        });
    }
    if wavelengths_nm.len() < 2 {
        return Err(ColorError::TooFewSamples {
            count: wavelengths_nm.len(),
        });
    }
    if !wavelengths_nm[0].is_finite() {
        return Err(ColorError::NonIncreasingWavelengths { index: 0 });
    }
    for i in 1..wavelengths_nm.len() {
        if !wavelengths_nm[i].is_finite() || wavelengths_nm[i] <= wavelengths_nm[i - 1] {
            return Err(ColorError::NonIncreasingWavelengths { index: i });
        }
    }
    Ok(())
}

/// Integrate an emissive spectral power distribution against a CIE observer's
/// colour-matching functions using the trapezoidal rule on `wavelengths_nm`.
///
/// Arbitrary, non-uniform strictly increasing wavelength grids are supported.
pub fn spectrum_to_xyz(wavelengths_nm: &[f64], power: &[f64], observer: Observer) -> Result<[f64; 3], ColorError> {
    validate_wavelength_grid(wavelengths_nm, power, "spectrum_to_xyz")?;

    let mut xyz = [0.0; 3];
    let first = cmf(observer, wavelengths_nm[0]);
    let mut prev_f = [power[0] * first[0], power[0] * first[1], power[0] * first[2]];
    for i in 1..wavelengths_nm.len() {
        let d_lambda = wavelengths_nm[i] - wavelengths_nm[i - 1];
        let c = cmf(observer, wavelengths_nm[i]);
        let f = [power[i] * c[0], power[i] * c[1], power[i] * c[2]];
        xyz[0] += 0.5 * (prev_f[0] + f[0]) * d_lambda;
        xyz[1] += 0.5 * (prev_f[1] + f[1]) * d_lambda;
        xyz[2] += 0.5 * (prev_f[2] + f[2]) * d_lambda;
        prev_f = f;
    }
    Ok(xyz)
}

/// Sum discrete spectral lines `(wavelength_nm, weight)` into CIE XYZ without
/// wavelength-grid integration.
pub fn lines_to_xyz(lines: &[(f64, f64)], observer: Observer) -> [f64; 3] {
    let mut xyz = [0.0; 3];
    for &(wavelength_nm, weight) in lines {
        let c = cmf(observer, wavelength_nm);
        xyz[0] += weight * c[0];
        xyz[1] += weight * c[1];
        xyz[2] += weight * c[2];
    }
    xyz
}

/// Compute CIE 1931 `(x, y)` chromaticity coordinates from `xyz`.
///
/// Returns `[0.0, 0.0]` if `X + Y + Z <= 1e-12`.
pub fn xy(xyz: [f64; 3]) -> [f64; 2] {
    let sum = xyz[0] + xyz[1] + xyz[2];
    if sum > 1e-12 {
        [xyz[0] / sum, xyz[1] / sum]
    } else {
        [0.0, 0.0]
    }
}

/// Compute CIE 1976 `(u′, v′)` chromaticity coordinates from `xyz` via navette.
pub fn uv_prime(xyz: [f64; 3]) -> (f64, f64) {
    xyz_to_uv_prime(&xyz)
}

/// Minimum correlated colour temperature (in Kelvin) for which McCamy's cubic
/// approximation is considered valid.
pub const MCCAMY_CCT_MIN_K: f64 = 2000.0;

/// Maximum correlated colour temperature (in Kelvin) for which McCamy's cubic
/// approximation is considered valid.
pub const MCCAMY_CCT_MAX_K: f64 = 12_500.0;

/// Maximum CIE 1960 UCS distance `|Δuv|` from the Planckian locus for a valid
/// correlated colour temperature (ANSI C78.377 / CIE convention).
pub const MCCAMY_MAX_DUV: f64 = 0.05;

/// Estimate correlated colour temperature (CCT, in Kelvin) using McCamy's
/// cubic approximation.
///
/// This formula is approximate and intended for chromaticities near the
/// Planckian locus (roughly 2000 K to 12 500 K).
pub fn cct_mccamy(xy: [f64; 2]) -> f64 {
    let n = (xy[0] - 0.3320) / (0.1858 - xy[1]);
    449.0 * n.powi(3) + 3525.0 * n.powi(2) + 6823.3 * n + 5520.33
}

/// Evaluate the CIE 1960 `(u, v)` coordinates of the Planckian locus at
/// temperature `t_k` (Kelvin) using Krystek's (1985) rational approximation
/// (valid on 1 000–15 000 K to `< 9e-5` in `(u, v)`).
fn planckian_uv_1960(t_k: f64) -> (f64, f64) {
    let t2 = t_k * t_k;
    let u = (0.860117757 + 1.54118254e-4 * t_k + 1.28641212e-7 * t2) / (1.0 + 8.42420235e-4 * t_k + 7.08145163e-7 * t2);
    let v = (0.317398726 + 4.22806245e-5 * t_k + 4.20481691e-8 * t2) / (1.0 - 2.89741816e-5 * t_k + 1.61456053e-7 * t2);
    (u, v)
}

/// Estimate correlated colour temperature via [`cct_mccamy`] and check whether
/// the chromaticity lies inside McCamy's valid range (`2000–12 500 K` and
/// within [`MCCAMY_MAX_DUV`] = `0.05` CIE 1960 `Δuv` of the Planckian locus).
///
/// Returns `(None, false)` if `xy` is non-finite or sits on the formula's
/// denominator pole (`|0.1858 - y| <= 1e-9`). Otherwise returns
/// `(Some(cct_k), is_valid)`.
#[must_use]
pub fn cct_mccamy_checked(xy_coord: [f64; 2]) -> (Option<f64>, bool) {
    let [x, y] = xy_coord;
    if !(x.is_finite() && y.is_finite()) {
        return (None, false);
    }
    let denom = 0.1858 - y;
    if denom.abs() <= 1e-9 {
        return (None, false);
    }
    let cct = cct_mccamy(xy_coord);
    if !cct.is_finite() {
        return (None, false);
    }
    if !(MCCAMY_CCT_MIN_K..=MCCAMY_CCT_MAX_K).contains(&cct) {
        return (Some(cct), false);
    }
    if x <= 0.0 || y <= 0.0 || x + y > 1.0 {
        return (Some(cct), false);
    }
    // Convert (x, y) to CIE 1960 (u, v) and measure distance to the Planckian locus at `cct`.
    let uv_denom = -2.0 * x + 12.0 * y + 3.0;
    if uv_denom.abs() <= 1e-12 {
        return (Some(cct), false);
    }
    let u = 4.0 * x / uv_denom;
    let v = 6.0 * y / uv_denom;
    let (pu, pv) = planckian_uv_1960(cct);
    let duv = (u - pu).hypot(v - pv);
    (Some(cct), duv <= MCCAMY_MAX_DUV)
}
