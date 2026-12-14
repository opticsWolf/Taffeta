# Taffeta Viewer

Run the viewer with `cargo run -p taffeta-viewer --release -- --preset cooke`.
Drag with the left button to orbit, drag with the middle or right button to pan,
scroll to zoom and press **F** to fit. Hover for a surface name, click to select
it, and press **S** to toggle a longitudinal section.
Press **R** to toggle rays. The ray controls filter fields and wavelengths,
change the color mode, and set the waveguide energy floor. The wavelength
legend shows the navette display colours from 380 to 780 nm.

Use the toolbar to switch presets, change orientation, fit the optics, toggle a
section or take a PNG of the viewport. The toolbar saves PNGs to `screenshots/`
under the working directory. To capture a preset from the command line and
close the app after the frame is saved, run
`cargo run -p taffeta-viewer --release -- --preset cooke --screenshot cooke.png`.

Preset identifiers are `singlet`, `achromat`, `cooke`, `fold`, `slab`,
`cascade`, `facets` and `facets-2d`.

## Waveguide colour

Use **Colour** to switch between the viewport and the colour dashboard on a
waveguide preset. Loading a waveguide starts an analysis in the background.
Choose **D65**, **RGB LED** or **RGB laser**, and select D65, the source or the
eyebox mean as the reference white. The status shows trace progress and offers
**Cancel** while tracing. Changing a setting replaces the running request.

The source swatch represents the integrated spectrum. The eyebox image starts
at auto exposure. Use **−** and **+** for half-stop changes and **Auto** to
reset. Hover a heatmap cell to read its value and standard error. ΔE00 starts
in chroma-only mode. Choose **Include lightness** to compare against one fixed
white instead of matching the white to each cell's Y. The CIE diagram also
shows a white-centred inset with the JND circle. The charts
use detector-local millimetres. Luminance is relative CIE Y because the viewer
presets have no absolute flux or solid-angle calibration. CCT is shown where
the engine reports it as valid. The summary gives 95% confidence intervals
for hero batches. M1 uses deterministic quadrature, so its intervals are
unavailable.

**Nearest** is the default for sharp aperture edges in the reflective presets.
**CIC** trades some edge bias for lower variance. **Shared KDE** is the default
for the dispersive slab and uses one spatial bandwidth across all XYZ channels.
**M1** uses 64 equal-power wavelengths for the planar presets. See the
[eyebox estimator decision table](../../docs/colour-eyebox-report.md#3-smooth-colour-maps-equal-time-comparison--sharp-edge-bias)
and the [viewer colour report](colour-report.md).

From `viewer/`, capture the dashboard using `--colour` or choose its source
with `--colour-source d65|led|laser`. The command waits for the analysis before
saving the window.

```powershell
cargo run --release -p taffeta-viewer -- --preset cascade --colour --screenshot taffeta-viewer/screenshots/cascade-colour.png
```

Drop a sequential `.zmx` file onto the window, or run
`cargo run -p taffeta-viewer --release -- --file design.zmx`. The loader
accepts standard and even-asphere surfaces and uses the built-in glass
catalogue. It reports a diagnostic for unsupported surface records, glass,
coatings, solves and pickups. The file's entrance pupil sizes the ray fan
and its clear semi-diameters define the displayed surfaces.

## Dependencies

| Crate | Purpose |
|---|---|
| `taffeta-core` | Shared double-precision vector and matrix types in the UI-free library |
| `taffeta-seq` | Resolved sequential prescriptions |
| `taffeta-waveguide` | Waveguide scene geometry and surface roles |
| `taffeta` | Optical builders, coatings, glass catalogue and Zemax import through `taffeta-io` |
| `earcutr` | Pure Rust triangulation of polygonal apertures and obscurations |
| `taffeta-view` | Camera and optical display data |
| `taffeta-color` / `navette` 0.12.0 (MPL-2.0) | Standard observer, spectrum integration and display gamut mapping |
| `gpui` 0.2.2 (Apache-2.0) | Shared native window, input and image compositing backend |
| `gpui-component` / `gpui-component-assets` 0.5.1 (Apache-2.0) | Native controls, theme and icons |
| `gpui-px` 0.5.10 (ISC) | Spectrum line and scalar heatmaps |
| `gpui-d3rs` 0.5.10 (ISC) | Scales, axes, colours, legend strips and marching squares |
| `xcap` 0.10.1 (Apache-2.0) | Full window PNG capture for the colour dashboard |
| `wgpu` | Off-screen 3-D rendering |
| `bytemuck` | GPU buffer serialization |
| `pollster` | Wait for GPU device initialization |
| `image` | Pixel buffer for GPUI image compositing and PNG screenshots |

Both viewer crates live in `viewer/`, a side project with its own Cargo
workspace, outside the engine's workspace. Build and run from `viewer/`:
`cargo run --release -p taffeta-viewer`.
