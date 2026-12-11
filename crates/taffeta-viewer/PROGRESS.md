# Viewer progress

## 2026-12-11 · V0

- Added the UI-free `taffeta-view` library and GPUI Kit desktop app as opt-in
  workspace members.
- The app renders a ground grid and XYZ axes on its own wgpu device and
  displays the readback as a GPUI image. The image is cached by camera and
  viewport size. Mouse orbit, pan, scroll zoom and **F** to fit are wired up.
- Three tests cover orbit, screen-to-world rays and aspect-aware fitting. The
  release app opened a native window on Windows.
- Existing-crate accessors added: none.
- Next: surface tessellation, lens solids and scene extraction from the
  sequential and waveguide engines.
