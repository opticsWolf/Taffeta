# Viewer colour report

## Display and analysis

Ray colours and their 380–780 nm legend sample
`taffeta_color::wavelength_display_rgb`. The navette-backed implementation
desaturates toward D65 at constant luminance before the wavelength mode's
peak-brightness normalization. The source swatch integrates the spectral
power distribution to XYZ. Detector cells use the hero-weighted XYZ or M1
spectral quadrature, with true colour and exposure from `XyzMap`.

The dashboard offers D65, a Gaussian RGB LED triplet and a narrow Gaussian
RGB laser triplet. Hero analysis runs on the background executor with six
independent scrambled Sobol batches of 1,024 launches and four wavelengths
per launch. It checks cancellation between 128-launch chunks. Facet scenes
use seeded weighted roulette to control repeated coating branches. The
cascade grid covers detector-local x from −40 to 0 mm and y from −10 to
10 mm, the portion reached by the out-coupling mirrors. The analysis uses a
finite uniform rectangular pupil around each display preset's launch bundle.

Nearest is the default for reflective presets. The dispersive slab starts
with shared-bandwidth KDE. CIC and 64-point equal-power M1 quadrature are
available for all four planar waveguide presets. M1 checks cancellation between
eight-wavelength chunks and reports an interaction-limit warning if it hits
the bound. The source, D65 and eyebox mean can each serve as reference white.
The ΔE00 map defaults to chroma only. For each lit cell, the viewer scales
the chosen white to the cell's Y and uses that matched white as both the
comparison colour and the CIELAB reference. This sets the lightness
difference to zero and makes the chroma-only result independent of brightness
for a fixed chromaticity. **Include lightness** switches to the engine's full
ΔE00 against one fixed white. The D65 cascade had a full ΔE00 maximum of
48.7 with a Δu′v′ maximum of 0.0031, so that full result mainly showed the
roughly 40-fold range in Y.

The summary and the full ΔE00 and luminance standard errors come from
`ColourMap`. Chroma-only ΔE00, Δu′v′ and valid CCT use leave-one-batch-out
estimates rebuilt from the same per-batch XYZ. Dark cells have no chromaticity
and appear masked in the chromaticity-dependent maps. M1 has no Monte Carlo
confidence intervals.

## Dependencies

`gpui-px` and `gpui-d3rs` 0.5.10 are ISC-licensed crates.io releases and both
use upstream `gpui` 0.2. The former viewer `gpui-kit` 0.13.0 uses
`gpui-pre` 0.3.16, whose element and window types are incompatible. The viewer
moves its native shell to crates.io `gpui` 0.2.2, `gpui-component` 0.5.1 and
`gpui-component-assets` 0.5.1 (Apache-2.0). `cargo tree -i gpui` shows one
shared GPUI package for all widgets and charts. `xcap` 0.10.1 (Apache-2.0)
captures the complete dashboard window after it renders. Existing viewport-only
screenshots still use the wgpu readback. The engine sources and root lockfile
were untouched.

## Captures and measurements

Captured with the release build on Windows, Ryzen 9 5950X and RTX 3090. The
load-to-map timer starts before preset construction and includes window and
GPU initialization. The trace timer starts when the colour request is submitted
and ends when the UI-free report is ready. Viewer render time measures CPU
time inside `Viewer::render` while the job runs. Animation-frame intervals
measure successive GPUI frame callbacks during these captures.

| Preset and source | Load to first map | Colour job | Viewer render mean / max | Animation-frame interval |
|---|---:|---:|---:|---:|
| Cascade, D65 | 869 ms | 55.5 ms | 0.17 / 0.29 ms, 2 samples | No complete interval |
| Cascade, RGB laser | 791 ms | 51.7 ms | 0.10 / 0.14 ms, 2 samples | No complete interval |
| Facets, D65 (initial verification) | 1,064 ms | 375.5 ms | 0.07 / 0.15 ms, 4 samples | 139.4 ms mean, 2 intervals |

The short cascade jobs completed before a full animation-frame interval could
be observed. The facets sample measures startup cadence in this capture and
is too small to characterize sustained frame pacing.

- [Cascade with D65](screenshots/cascade-colour.png) shows a white source swatch
  and 192 lit cells. All lit cells are within 0.004 Δu′v′ of D65, and the
  chroma-only ΔE00 maximum is 3.89.
- [Cascade with RGB laser](screenshots/cascade-colour-laser.png) resolves the
  three source peaks and shows the integrated cool-white output away from D65.
  All lit cells exceed 0.004 Δu′v′, so that threshold has no crossing here.

The first capture exposed overlapping spectrum ticks, dense heatmap labels,
and a cropped summary. The revised captures use the same compact formatter
on both detector axes, preserve the full CIE horseshoe, and show a white-centred
inset with equal u′ and v′ scales. The inset spans ±2 JND for the D65 cascade
and ±7 JND for the RGB laser so its shifted cluster is visible.
The Cooke viewport-only screenshot also saved in release during the initial
verification.

## Verification and limitations

- The viewer tests cover D65 white to 1/255, the out-of-gamut monochromatic
  case at fixed luminance, both legend endpoints, cancellation, uncertainty and
  lit-cell delivery through the available planar paths. A two-cell regression
  test holds chromaticity constant across different Y and checks that
  chroma-only ΔE00 stays below 1e-9 while full ΔE00 exceeds 1.
- The viewer test, Clippy and format gates passed. The root workspace test,
  Clippy, documentation and format gates also passed.
- The published gpui-px release failed to build with GPUI disabled because its
  chart modules import GPUI unconditionally. The first stock-GPUI capture also
  failed when frame invalidation was requested outside a rendered view. The
  shared native GPUI configuration and window refresh callback resolved those
  failures. Stock GPUI's dependency tree emits a future-incompatibility notice
  for `proc-macro-error2` 2.0.1.
- These are quick-look measurements on synthetic presets. Cell-scale hero
  variance remains visible at sparse edges. M1 trades sampling uncertainty for
  quadrature and trace-limit error, particularly at diffractive features.
  Luminance uses relative Y. Native window capture and frame timings were
  verified on Windows.
