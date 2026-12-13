//! Display sRGB conversion with constant-luminance D65 gamut mapping.

use navette::color::common::{REF_WHITE_D65, clip01, gamma_srgb, mat3_mul_vec};
use navette::color::matrices::M_XYZ_TO_SRGB;

use crate::cie::{Observer, cmf};

/// Gamut-map `xyz` into linear sRGB and optionally normalise to full brightness.
///
/// 1. Convert `xyz` to linear sRGB via navette's `M_XYZ_TO_SRGB`.
/// 2. Desaturate toward D65 white `Y · w` at constant luminance `Y`, finding the
///    largest `s ∈ [0, 1]` such that `Y · w + s · (rgb − Y · w)` has no
///    negative channel, where `w` is the linear-sRGB image of `REF_WHITE_D65`.
/// 3. If `normalize_peak` is true, divide by the maximum channel so the peak
///    channel is `1.0` (display-bright mode). Otherwise, scale down uniformly
///    only when `max > 1.0` so relative luminance is preserved.
/// 4. Encode with navette's `gamma_srgb` and clamp to `[0, 1]`.
fn xyz_to_display_rgb_inner(xyz: [f64; 3], normalize_peak: bool) -> [f64; 3] {
    if !xyz[0].is_finite()
        || !xyz[1].is_finite()
        || !xyz[2].is_finite()
        || xyz[1] <= 0.0
        || (xyz[0] <= 0.0 && xyz[2] <= 0.0)
    {
        return [0.0; 3];
    }

    let rgb = mat3_mul_vec(&M_XYZ_TO_SRGB, &xyz);
    let w = mat3_mul_vec(&M_XYZ_TO_SRGB, &REF_WHITE_D65);
    let y_lum = xyz[1];
    let white = [y_lum * w[0], y_lum * w[1], y_lum * w[2]];

    let mut s = 1.0_f64;
    for k in 0..3 {
        if rgb[k] < 0.0 {
            let denom = white[k] - rgb[k];
            if denom > 0.0 {
                s = s.min(white[k] / denom);
            } else {
                s = 0.0;
            }
        }
    }
    s = s.clamp(0.0, 1.0);

    let mut mapped = [
        (white[0] + s * (rgb[0] - white[0])).max(0.0),
        (white[1] + s * (rgb[1] - white[1])).max(0.0),
        (white[2] + s * (rgb[2] - white[2])).max(0.0),
    ];

    let max_c = mapped[0].max(mapped[1]).max(mapped[2]);
    if max_c <= 0.0 {
        return [0.0; 3];
    }
    if normalize_peak || max_c > 1.0 {
        let inv = 1.0 / max_c;
        mapped[0] *= inv;
        mapped[1] *= inv;
        mapped[2] *= inv;
    }

    [
        clip01(gamma_srgb(mapped[0])),
        clip01(gamma_srgb(mapped[1])),
        clip01(gamma_srgb(mapped[2])),
    ]
}

/// Convert a monochromatic wavelength in nanometres to a gamma-encoded sRGB
/// colour in `[0, 1]` for display.
///
/// Uses the CIE 1931 2° observer, gamut-maps out-of-gamut spectral colours by
/// desaturating toward D65 white at constant luminance, and normalises the peak
/// linear channel to `1.0` before gamma encoding so every visible wavelength
/// is drawn at full brightness. Returns `[0.0, 0.0, 0.0]` outside the CIE
/// 1931 table range.
pub fn wavelength_display_rgb(wavelength_nm: f64) -> [f64; 3] {
    let xyz = cmf(Observer::Cie1931_2deg, wavelength_nm);
    xyz_to_display_rgb_inner(xyz, true)
}

/// Convert a monochromatic wavelength in nanometres to a gamma-encoded sRGB
/// colour in `[0, 1]`, preserving relative `V(λ)`-weighted brightness.
///
/// Unlike [`wavelength_display_rgb`], this physical mode does not normalise
/// every wavelength to peak brightness; instead it scales down uniformly only
/// if any linear channel exceeds `1.0`, so wavelengths near the ends of the
/// visible spectrum appear dimmer according to `ȳ(λ) = V(λ)`.
pub fn wavelength_display_rgb_weighted(wavelength_nm: f64) -> [f64; 3] {
    let xyz = cmf(Observer::Cie1931_2deg, wavelength_nm);
    xyz_to_display_rgb_inner(xyz, false)
}

/// Convert a CIE XYZ tristimulus to gamma-encoded sRGB in `[0, 1]`.
///
/// Applies `exposure` as a linear scale factor on `xyz`, gamut-maps by
/// desaturating toward D65 white at constant luminance, scales down uniformly
/// if any channel exceeds `1.0`, and applies the sRGB OETF.
pub fn xyz_to_display_rgb(xyz: [f64; 3], exposure: f64) -> [f64; 3] {
    if !exposure.is_finite() || exposure <= 0.0 {
        return [0.0; 3];
    }
    let scaled = [xyz[0] * exposure, xyz[1] * exposure, xyz[2] * exposure];
    xyz_to_display_rgb_inner(scaled, false)
}
