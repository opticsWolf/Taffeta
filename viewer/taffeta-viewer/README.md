# Taffeta Viewer

Run the viewer with `cargo run -p taffeta-viewer --release -- --preset cooke`.
The four cameras start in perspective, XY, XZ and YZ. Choose a projection in
each header. Click **Maximize** or double-click the header to toggle a single
view. Click an axis tip in the orientation control to align the camera, click
the facing axis again to flip, or drag the control to orbit. The home icon
fits that viewport and restores its starting orientation. Left-drag orbits the
perspective view and pans orthographic views.
Middle- or right-drag pans any view. Scroll to zoom, press **F** to fit all
cameras, and press **S** to toggle a longitudinal section. Picking in any
camera updates the system tree and inspector.
Press **R** to toggle rays. Open **Ray tracer → Ray display** to filter fields
and wavelengths, change the color mode, or set the waveguide energy floor. The wavelength
legend shows the navette display colours from 380 to 780 nm.

The toolbar saves window captures as PNGs in `screenshots/` under the working
directory. Use `--window-screenshot FILE` to capture and close from the CLI.
`--screenshot FILE` also supports the legacy single-camera output when the
viewport is open. The light and dark theme button remembers the chosen palette.

Preset identifiers are `singlet`, `achromat`, `cooke`, `fold`, `slab`,
`cascade`, `facets`, `facets-2d` and `pentaprism`.

## Waveguide colour

Use **Colour** to open the dashboard in the bottom dock on a waveguide preset.
**Sources** and **Hero batches** use the same dock. Drag its upper divider
to resize it or use its maximize icon to focus on the pane.
Loading a supported waveguide starts an analysis in the
background. Resize the split between the spectrum and detector maps by dragging
its divider. Choose the spectrum from the **Source** dropdown. The **Sources**
pane previews catalogue illuminants and lets you create custom RGB emitters.
The **Ray tracer** tab selects the solver, accepts presets, and reruns the
analysis after a short debounce. The **Hero batches** pane shows the wavelengths,
sampling density, and weights for the configured hero trace.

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
with `--colour-source NAME`. Use a catalogue name such as `d65`, `led`, `laser`,
or `FL2`, or refer to a saved source with `custom:NAME`. The command waits for the analysis before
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

Select an optic and press Enter in an inspector field to apply an edit. Use
**Undo** or **Redo** to restore up to 64 validated edits to the current
prescription. The viewer retessellates the scene and reruns the trace.
The [refinement report](refine-report.md) lists the supported edit types,
verification results, and screenshots.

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
