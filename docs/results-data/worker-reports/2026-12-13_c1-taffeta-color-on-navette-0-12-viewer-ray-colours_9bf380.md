# C1: taffeta-color on navette 0.12, viewer ray colours

Task `task_5bd7e89bf380`, first message 2026-12-13. Exported from the Orca inbox.

## worker_done: C1 complete: taffeta-color crate and viewer ray colours on navette 0.12

2026-12-13T17:45:27Z · from `structworker_0c82987d-4634-4f5e-af95-83a348ecc05e` to `run:run_50cc0fa66d3a`

Created crates/taffeta-color backed by navette 0.12.0, wired it into the workspace and viewer/taffeta-view (replacing wavelength_color in viewer/taffeta-view/src/rays.rs), and verified fmt, clippy, doc, taffeta-py, viewer cargo check, and workspace tests. All 1038 workspace tests pass (5 new in taffeta-color, 0 failed, 55 ignored), clippy and rustdoc are warning-free, viewer cargo check succeeded, and McCamy CCT and trapezoidal luminous flux match D:\User\Documents\Rust\Taffeta\.references\colour; no code was adapted from colour-science. Nothing is left uncommitted except the working-tree changes for review on branch opticsWolf/c1-colour at C:\Users\Main\orca\workspaces\Taffeta\c1-colour.

Branch: opticsWolf/c1-colour
Worktree: C:\Users\Main\orca\workspaces\Taffeta\c1-colour
git diff --stat:
 Cargo.lock                      |  8 ++++++++
 Cargo.toml                      |  2 ++
 NOTICE.md                       |  2 +-
 viewer/Cargo.lock               | 25 +++++++++++++++++++------
 viewer/Cargo.toml               |  1 +
 viewer/taffeta-view/Cargo.toml  |  1 +
 viewer/taffeta-view/src/rays.rs | 11 ++---------
(plus untracked crates/taffeta-color/)

Public API (taffeta_color):
- Observer { Cie1931_2deg, Cie1964_10deg, Cie2006_2deg, Cie2006_10deg }, ColorError
- cmf, wavelength_display_rgb, wavelength_display_rgb_weighted, xyz_to_display_rgb
- spectrum_to_xyz, lines_to_xyz, xy, uv_prime, cct_mccamy
- KM_PHOTOPIC (683.002), KM_SCOTOPIC (1700.05), luminous_flux_lm, luminous_flux_lines_lm, luminous_efficacy, spectral_luminous_efficacy, scotopic_flux_lm, mesopic_flux_lm, irradiance_w_mm2_to_illuminance_lux, spectral_irradiance_w_mm2_to_illuminance_lux, radiance_w_mm2_sr_to_luminance_cd_m2, luminance_cd_m2
- DEFAULT_RELATIVE_LUMINANCE_THRESHOLD (1e-6), ReferenceWhite, ChromaticityUniformity, DeltaMap, LuminanceUniformity, XyzMap (from_xyz, from_spectral_maps, from_weighted_spectral_maps, max_delta_uv_prime, max_delta_uv_prime_with_threshold, delta_uv_prime_map, delta_uv_prime_map_with_threshold, delta_e2000_map, delta_e2000_map_with_threshold, luminance_uniformity, display_rgb_image, display_rgb_image_with_exposure)

Pinned reference values:
- D65 xy (navette illuminant_d65 integrated with CIE 1931 2deg): (0.3127, 0.3290) within 1e-4
- 555 nm and 555.016 nm at 1 W: 683.002 lm within 0.1%
- Equal-energy flat spectrum (380..=780 nm, 1 nm step) efficacy: 182.45783605751407 lm/W

Gamut-mapping rule:
- Multiply XYZ by navette M_XYZ_TO_SRGB to linear sRGB; desaturate toward Y * (M_XYZ_TO_SRGB * REF_WHITE_D65) at constant luminance Y by the largest s in [0, 1] keeping all channels >= 0; in wavelength_display_rgb divide by max channel before gamma_srgb so peak is 1.0, while in wavelength_display_rgb_weighted and xyz_to_display_rgb scale down uniformly only when max > 1.0 before gamma_srgb.

Viewer & notes:
- viewer/ cargo check succeeded (0 errors; updated viewer/Cargo.lock to navette 0.12.0).
- Scotopic CIE table (380..=780 nm) is resampled onto photopic V(lambda)'s 1 nm grid (360..=830 nm) for navette PhotometryEngine. Python numpy was not installed for running colour-science directly, so McCamy CCT and photometry formulas were verified by reading colour/temperature/mccamy1992.py and colour/colorimetry/photometry.py.
