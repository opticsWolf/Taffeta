# Taffeta Viewer

Run the viewer with `cargo run -p taffeta-viewer --release -- --preset cooke`.
Drag with the left button to orbit, drag with the middle or right button to pan,
scroll to zoom and press **F** to fit. Hover for a surface name, click to select
it, and press **S** to toggle a longitudinal section.
Press **R** to toggle rays. The ray controls filter fields and wavelengths,
change the color mode, and set the waveguide energy floor.

Use the toolbar to switch presets, change orientation, fit the optics, toggle a
section or take a PNG of the viewport. The toolbar saves PNGs to `screenshots/`
under the working directory. To capture a preset from the command line and
close the app after the frame is saved, run
`cargo run -p taffeta-viewer --release -- --preset cooke --screenshot cooke.png`.

Preset identifiers are `singlet`, `achromat`, `cooke`, `fold`, `slab`,
`cascade`, `facets` and `facets-2d`.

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
| `gpui-kit` | Native window, input, image compositing and widgets |
| `wgpu` | Off-screen 3-D rendering |
| `bytemuck` | GPU buffer serialization |
| `pollster` | Wait for GPU device initialization |
| `image` | Pixel buffer for GPUI image compositing and PNG screenshots |

Both viewer crates live in `viewer/`, a side project with its own Cargo
workspace, outside the engine's workspace. Build and run from `viewer/`:
`cargo run --release -p taffeta-viewer`.
