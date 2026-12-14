# Viewer progress

## 2026-12-11 · V0

- Added the UI-free `taffeta-view` library and GPUI Kit desktop app as opt-in
  workspace members.
- The app renders a ground grid and XYZ axes on its own wgpu device and
  displays the readback as a GPUI image. The image is cached by camera and
  viewport size. Mouse orbit, pan, scroll zoom and **F** to fit are wired up.
- Three tests cover orbit, screen-to-world rays and aspect-aware fitting.
  Workspace tests passed (852 passed, 37 ignored) and the release app opened a
  native window on Windows.
- V1 adds surface tessellation, lens solids and scene extraction from the
  sequential and waveguide engines.

## 2026-12-11 · V1

- Added adaptive sag meshes and analytic normals, including circular, annular,
  rectangular, elliptical and polygonal apertures. Lens and plate walls share
  their rim vertices with both caps.
- Extracts lenses, stops, images, mirrors, plates, grating patches, facets,
  prism interfaces and detectors. Added the Cooke, 40-mirror cascade and
  40-facet prescriptions. The cascade's optically open edges are closed in
  the display solid.
- Ten viewer-library tests passed, including sag and normal comparisons at
  1e-9, oriented edge incidence, fixture counts and grating metadata. Workspace
  tests passed (859 passed, 37 ignored), Clippy was clean, and all three
  presets opened in release.
- Added read-only `Interaction::regions` and `Interaction::diffractive` with
  forwarding implementations for the coated and waveguide wrappers.
- V2 shades the meshes, picks exact optical surfaces and adds sections.

## 2026-12-11 · V2

- The wgpu viewport renders analytic meshes with a depth buffer, 4× MSAA,
  Blinn–Phong shading and back-to-front glass and detector blending.
- Hover shows the element and surface. Left-click highlights the element
  selected by `Surface::intersect`. **S** clips a longitudinal section.
- Eleven viewer-library tests passed, including analytic picking and section
  clipping. Workspace tests passed (860 passed, 37 ignored), Clippy was clean,
  and Cooke, cascade and facets opened in release.
- V3 draws traced hits as ray fans and waveguide paths.

## 2026-12-11 · V3

- Sequential rays use nine-sample meridional fans per field and wavelength.
  The controls filter either dimension and switch between spectral and field
  colors.
- Waveguide rays use bounded deterministic path records and actual detector
  hits. The display coalesces shared segments, colors by log energy and caps
  the strongest visible segments at 12,000. The slider sets the energy floor.
- Thirteen viewer-library tests passed, including exact sequential and
  waveguide trace-point comparisons. Workspace tests passed (862 passed,
  37 ignored), Clippy was clean, and all three presets opened in release.
- V4 adds preset and view controls, an element tree, an inspector and PNG capture.

## 2026-12-11 · V4

- Added the resizable GPUI element tree and inspector, preset and orientation
  controls, fit, section and ray toggles, and a frame-time and geometry status
  bar. Selecting a surface in the tree highlights it in the viewport.
- All eight built-in prescriptions build and trace. The inspector reports
  geometry, aperture, glass index, coating, grating parameters and facet tilt
  and reflectance as applicable.
- The app captured `screenshots/cooke.png`, `screenshots/cascade.png`,
  `screenshots/facets.png` and `screenshots/facets-2d.png` in release.
- Fourteen viewer-library tests passed. Workspace tests passed (863 passed,
  37 ignored), Clippy was clean, and all eight presets opened in release.
- Added read-only `Geometry::base_conic`, `Geometry::radial_coefficients`
  and `Coating::name`.
- V5 wires the existing Zemax conversion into the viewer with strict surface
  diagnostics.

## 2026-12-11 · V5

- Added `--file` and file drop for sequential Zemax prescriptions. The viewer
  reuses `taffeta-io` decoding and the facade's sequential conversion. It
  preserves clear semi-diameters and passes the entrance pupil to the ray fan.
- Standard and even-asphere surfaces use the built-in glass catalogue.
  Unsupported surface types, coatings, glass and unresolved solves or
  pickups produce diagnostics with the source surface number.
- Seventeen viewer-library tests passed. Workspace tests passed (866 passed,
  37 ignored), Clippy was clean, and the Windows release app opened Cooke and
  captured the imported singlet in `screenshots/plano-convex-zmx.png`.
  The release CLI identified the source surface of a rejected file.
- Optional silhouette outlines and the V6 roadmap remain future work.

## 2026-12-14 · Display colour

- Waveguide presets run cancellable hero-wavelength analyses with D65, RGB LED
  and RGB laser spectra. The dashboard renders the source spectrum, exposed
  eyebox sRGB, four heatmaps, the CIE 1976 diagram and a confidence-interval
  summary. Wavelength ray mode has a 380–780 nm legend.
- Nearest, CIC and shared-bandwidth KDE use independent hero batches. The
  planar presets also support M1 spectral quadrature. Colour metrics and
  uncertainty preparation live in the UI-free viewer library.
- The viewer and the chart crates now share GPUI 0.2.2. The engine sources
  and root workspace dependencies are untouched. See the
  [colour report](colour-report.md) for measurements and verified captures.
- The ΔE00 heatmap now defaults to a white matched to each cell's luminance,
  with jackknife standard errors and a toggle for the full lightness-inclusive
  metric. The CIE diagram keeps the full locus and adds a white-centred inset.
  Both detector axes use compact ticks. The two cascade captures were refreshed.
