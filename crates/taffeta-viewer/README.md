# Taffeta Viewer

Run the viewer with `cargo run -p taffeta-viewer --release -- --preset cooke`.
Drag with the left button to orbit, drag with the middle or right button to pan,
scroll to zoom and press **F** to fit. Hover for a surface name, click to select
it, and press **S** to toggle a longitudinal section.
Press **R** to toggle rays. The ray controls filter fields and wavelengths,
change the color mode, and set the waveguide energy floor.

## Dependencies

| Crate | Purpose |
|---|---|
| `taffeta-core` | Shared double-precision vector and matrix types in the UI-free library |
| `taffeta-seq` | Resolved sequential prescriptions |
| `taffeta-waveguide` | Waveguide scene geometry and surface roles |
| `taffeta` | Optical builders, coatings and glass catalogue for presets |
| `earcutr` | Pure Rust triangulation of polygonal apertures and obscurations |
| `taffeta-view` | Camera and optical display data |
| `gpui-kit` | Native window, input, image compositing and widgets |
| `wgpu` | Off-screen 3-D rendering |
| `bytemuck` | GPU buffer serialization |
| `pollster` | Wait for GPU device initialization |
| `image` | Pixel buffer for GPUI image compositing |

Both viewer crates are opt-in workspace members.
