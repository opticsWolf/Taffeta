//! Integration tests for `taffeta-color`.
#![allow(clippy::unwrap_used)]

use navette::color::cie::illuminant_d65;
use navette::color::common::{REF_WHITE_D65, xyz_to_uv_prime};
use taffeta_color::{
    ColorError, KM_PHOTOPIC, Observer, ReferenceWhite, XyzMap, cct_mccamy, cmf, irradiance_w_mm2_to_illuminance_lux,
    lines_to_xyz, luminance_cd_m2, luminous_efficacy, luminous_flux_lines_lm, luminous_flux_lm, mesopic_flux_lm,
    radiance_w_mm2_sr_to_luminance_cd_m2, scotopic_flux_lm, spectral_irradiance_w_mm2_to_illuminance_lux,
    spectral_luminous_efficacy, spectrum_to_xyz, uv_prime, wavelength_display_rgb, wavelength_display_rgb_weighted, xy,
    xyz_to_display_rgb,
};

fn rgb_hue_deg(rgb: [f64; 3]) -> f64 {
    let max = rgb[0].max(rgb[1]).max(rgb[2]);
    let min = rgb[0].min(rgb[1]).min(rgb[2]);
    let delta = max - min;
    if delta < 1e-12 {
        return 0.0;
    }
    let h = if (max - rgb[0]).abs() < 1e-12 {
        ((rgb[1] - rgb[2]) / delta).rem_euclid(6.0)
    } else if (max - rgb[1]).abs() < 1e-12 {
        (rgb[2] - rgb[0]) / delta + 2.0
    } else {
        (rgb[0] - rgb[1]) / delta + 4.0
    };
    (h * 60.0).rem_euclid(360.0)
}

#[test]
fn cmf_observers_and_bounds() {
    assert_eq!(cmf(Observer::Cie1931_2deg, 300.0), [0.0, 0.0, 0.0]);
    assert_eq!(cmf(Observer::Cie1931_2deg, 900.0), [0.0, 0.0, 0.0]);
    assert_eq!(cmf(Observer::Cie1931_2deg, f64::NAN), [0.0, 0.0, 0.0]);

    for obs in [
        Observer::Cie1931_2deg,
        Observer::Cie1964_10deg,
        Observer::Cie2006_2deg,
        Observer::Cie2006_10deg,
    ] {
        let c = cmf(obs, 555.0);
        assert!(c[1] > 0.9, "expected ybar near 1 at 555 nm for {obs:?}");
    }
}

#[test]
fn wavelength_display_rgb_spectrum_progression_and_bounds() {
    // Check bounds across 380..=780 nm and beyond.
    for wl in (350..=800).step_by(2) {
        let rgb = wavelength_display_rgb(wl as f64);
        for &ch in &rgb {
            assert!(
                (0.0..=1.0).contains(&ch) && ch.is_finite(),
                "channel {ch} out of [0, 1] at {wl} nm"
            );
        }
    }

    // 555 nm is green-dominant.
    let g555 = wavelength_display_rgb(555.0);
    assert!(g555[1] > g555[0] && g555[1] > g555[2], "555 nm: {g555:?}");

    // Spot-check landmarks: violet, blue, cyan, green, yellow, red.
    let violet = wavelength_display_rgb(400.0);
    assert!(violet[2] > violet[1] && violet[0] > violet[1], "violet: {violet:?}");
    let blue = wavelength_display_rgb(455.0);
    assert!(blue[2] > blue[0] && blue[2] > blue[1], "blue: {blue:?}");
    let cyan = wavelength_display_rgb(490.0);
    assert!(cyan[1] > 0.7 && cyan[2] > 0.7 && cyan[0] < 0.3, "cyan: {cyan:?}");
    let yellow = wavelength_display_rgb(575.0);
    assert!(
        yellow[0] > 0.8 && yellow[1] > 0.8 && yellow[2] < 0.2,
        "yellow: {yellow:?}"
    );
    let red = wavelength_display_rgb(650.0);
    assert!(red[0] > red[1] && red[0] > red[2], "red: {red:?}");

    // Hue decreases monotonically from blue-violet (410 nm) to the sRGB red
    // primary (~610 nm); beyond 610 nm it stays red-dominant (wrapping near 0°/360°).
    let mut prev_hue = rgb_hue_deg(wavelength_display_rgb(410.0));
    for wl in (415..=610).step_by(5) {
        let hue = rgb_hue_deg(wavelength_display_rgb(wl as f64));
        assert!(
            hue <= prev_hue + 1e-9,
            "hue not monotonically decreasing at {wl} nm: {hue} > {prev_hue}"
        );
        prev_hue = hue;
    }
    for wl in (615..=780).step_by(5) {
        let c = wavelength_display_rgb(wl as f64);
        assert!(c[0] > c[1] && c[0] > c[2], "not red-dominant at {wl} nm: {c:?}");
    }

    // Physical mode preserves relative V(lambda) brightness.
    let w555 = wavelength_display_rgb_weighted(555.0);
    let w420 = wavelength_display_rgb_weighted(420.0);
    assert!(w555[1] > w420[2]);
}

#[test]
fn equal_energy_and_d65_chromaticity() {
    // Equal-energy spectrum across 380..=780 nm (1 nm step).
    let wl: Vec<f64> = (380..=780).map(|w| w as f64).collect();
    let power = vec![1.0; wl.len()];
    let ee_xyz = spectrum_to_xyz(&wl, &power, Observer::Cie1931_2deg).unwrap();
    let ee_xy = xy(ee_xyz);
    assert!(
        (ee_xy[0] - 1.0 / 3.0).abs() < 1e-3 && (ee_xy[1] - 1.0 / 3.0).abs() < 1e-3,
        "equal-energy xy = {ee_xy:?}"
    );

    // D65 illuminant integrated against CIE 1931 2-deg CMF.
    let (d65_wl, d65_spd) = illuminant_d65();
    let d65_xyz = spectrum_to_xyz(d65_wl, d65_spd, Observer::Cie1931_2deg).unwrap();
    let d65_xy = xy(d65_xyz);
    assert!(
        (d65_xy[0] - 0.3127).abs() < 1e-4 && (d65_xy[1] - 0.3290).abs() < 1e-4,
        "D65 xy = {d65_xy:?}"
    );

    // McCamy CCT near 6504 K.
    let cct = cct_mccamy(d65_xy);
    assert!((cct - 6504.0).abs() < 50.0, "D65 CCT = {cct}");

    // u'v' for REF_WHITE_D65.
    let (up, vp) = uv_prime(REF_WHITE_D65);
    assert!((up - 0.1978).abs() < 1e-4 && (vp - 0.4683).abs() < 1e-4);

    // Single discrete line equals cmf(lambda) * weight.
    let line_xyz = lines_to_xyz(&[(532.0, 2.5)], Observer::Cie1931_2deg);
    let expected = cmf(Observer::Cie1931_2deg, 532.0);
    for k in 0..3 {
        assert!((line_xyz[k] - 2.5 * expected[k]).abs() < 1e-12);
    }

    // Non-uniform grid validation.
    let bad = spectrum_to_xyz(&[500.0, 490.0], &[1.0, 1.0], Observer::Cie1931_2deg);
    assert!(matches!(bad, Err(ColorError::NonIncreasingWavelengths { index: 1 })));

    // xyz_to_display_rgb of D65 at exposure 1.0 is neutral white [1, 1, 1].
    let white_rgb = xyz_to_display_rgb(REF_WHITE_D65, 1.0);
    for ch in white_rgb {
        assert!((ch - 1.0).abs() < 1e-3, "white_rgb = {white_rgb:?}");
    }
}

#[test]
fn photometry_peak_and_flat_efficacy() {
    // 555 nm (and 555.016 nm) at 1 W gives ~683 lm within 0.1%.
    let flux_555 = luminous_flux_lines_lm(&[(555.0, 1.0)]);
    assert!(
        (flux_555 - KM_PHOTOPIC).abs() / KM_PHOTOPIC < 1e-3,
        "555 nm flux = {flux_555} lm"
    );
    let flux_peak = luminous_flux_lines_lm(&[(555.016, 1.0)]);
    assert!(
        (flux_peak - KM_PHOTOPIC).abs() / KM_PHOTOPIC < 1e-3,
        "555.016 nm flux = {flux_peak} lm"
    );
    assert!((luminous_efficacy(555.0) - flux_555).abs() < 1e-12);

    // Flat spectrum across 380..=780 nm: compute and pin equal-energy efficacy.
    let wl: Vec<f64> = (380..=780).map(|w| w as f64).collect();
    let power = vec![1.0; wl.len()];
    let efficacy = spectral_luminous_efficacy(&wl, &power).unwrap();
    // Pinned value on CIE_sle_photopic_V (1 nm, 380..=780 nm):
    assert!(
        (179.0..=185.0).contains(&efficacy),
        "flat 380..780 efficacy = {efficacy} lm/W"
    );
    assert!(
        (efficacy - 182.457_836_057_514_07).abs() < 1e-9,
        "efficacy = {efficacy}"
    );

    // Scotopic and mesopic flux through navette's PhotometryEngine.
    let scotopic = scotopic_flux_lm(&wl, &power).unwrap();
    let mesopic = mesopic_flux_lm(&wl, &power, 0.5).unwrap();
    let photopic = luminous_flux_lm(&wl, &power).unwrap();
    assert!(scotopic > photopic);
    assert!(mesopic > photopic && mesopic < scotopic);

    // Unit helpers.
    let lux = irradiance_w_mm2_to_illuminance_lux(1.0e-6, 555.0);
    assert!((lux - flux_555).abs() < 1e-9);
    let spec_lux = spectral_irradiance_w_mm2_to_illuminance_lux(&wl, &vec![1.0e-6; wl.len()]).unwrap();
    assert!((spec_lux - photopic).abs() < 1e-9);
    let lum = radiance_w_mm2_sr_to_luminance_cd_m2(1.0e-6, 555.0);
    assert!((lum - flux_555).abs() < 1e-9);
    assert!((luminance_cd_m2(1000.0, 0.1) - 10_000.0).abs() < 1e-9);
    assert_eq!(luminance_cd_m2(1000.0, 0.0), 0.0);
}

#[test]
fn xyz_map_uniformity_and_dark_exclusion() {
    // Uniform white map -> delta u'v' = 0 and delta E 2000 = 0.
    let uniform = XyzMap::from_xyz(2, 2, vec![REF_WHITE_D65; 4]).unwrap();
    let u_summary = uniform.max_delta_uv_prime(ReferenceWhite::MapMean);
    assert_eq!(u_summary.excluded_cells, 0);
    assert!(u_summary.max_delta_uv_prime < 1e-12);

    let de = uniform.delta_e2000_map(REF_WHITE_D65);
    assert_eq!(de.excluded_cells, 0);
    for v in de.values {
        assert!(v.unwrap() < 1e-12);
    }

    let lum_u = uniform.luminance_uniformity();
    assert!((lum_u.min_over_max - 1.0).abs() < 1e-12);

    // One cell shifted by a known chromaticity, plus one dark cell excluded.
    let shifted_xyz = [0.90, 1.0, 0.80];
    let expected_duv = {
        let (u0, v0) = xyz_to_uv_prime(&REF_WHITE_D65);
        let (u1, v1) = xyz_to_uv_prime(&shifted_xyz);
        (u1 - u0).hypot(v1 - v0)
    };
    let map = XyzMap::from_xyz(
        2,
        2,
        vec![
            REF_WHITE_D65,
            REF_WHITE_D65,
            shifted_xyz,
            [0.0, 1e-9, 0.0], // below 1e-6 * 1.0
        ],
    )
    .unwrap();

    let summary = map.max_delta_uv_prime(ReferenceWhite::Xyz(REF_WHITE_D65));
    assert_eq!(summary.excluded_cells, 1);
    assert!((summary.max_delta_uv_prime - expected_duv).abs() < 1e-12);

    let dmap = map.delta_uv_prime_map(ReferenceWhite::Xyz(REF_WHITE_D65));
    assert_eq!(dmap.excluded_cells, 1);
    assert!(dmap.values[3].is_none());
    assert!((dmap.values[2].unwrap() - expected_duv).abs() < 1e-12);

    // Spectral maps accumulation and display image.
    let m1 = [1.0, 0.5];
    let m2 = [0.5, 1.0];
    let smap = XyzMap::from_spectral_maps(&[460.0, 555.0], &[&m1, &m2], 2, 1, Observer::Cie1931_2deg).unwrap();
    let wmap =
        XyzMap::from_weighted_spectral_maps(&[460.0, 555.0], &[1.0, 1.0], &[&m1, &m2], 2, 1, Observer::Cie1931_2deg)
            .unwrap();
    assert_eq!(smap, wmap);
    let img = smap.display_rgb_image();
    assert_eq!(img.len(), 2);
}
