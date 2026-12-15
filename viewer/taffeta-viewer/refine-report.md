# Viewer refinement

The viewer uses the gpui-component shell and one token set for the light and
dark palettes. The active palette drives native controls, pane headers, chart
axes, the spectrum and chromaticity curves, and the viewport background and
grid. The gpui-component title bar follows the viewer palette, including on
Windows. Wavelength colours, the detector sRGB image and metric colour scales
retain their data-driven colours. UTF-8 labels preserve Δ, ′, and ·.
`taffeta-viewer --check-glyphs` lists the non-ASCII label text and checks
glyph coverage with the selected font. The Windows capture used Segoe UI.

The viewport starts with perspective, top (XY), side (XZ) and front (YZ)
cameras. The orthographic views use parallel rays for picking. Each camera
keeps its own pan, zoom and projection when another cell is maximized. Picking
updates the system tree and inspector from any visible cell. All four views
share the scene buffers, device and queue. A view redraws when its camera,
dimensions, render options or scene change. The offscreen backend reuses a
bounded cache of render targets keyed by pixel dimensions.
Orthographic cells fit the mesh bounds in their own screen plane, with
separate depth and zoom ranges. The Side view displays the optical Z axis
horizontally. Each cell has a fit button. Ray display filters are collapsed
inside the Ray tracer tab, leaving the viewports clear.

The right pane offers the waveguide stochastic, beam and hero colour solvers.
The controls convert to the engine's `TraceConfig`, `BeamConfig` and
`HeroConfig`, with solver-specific enablement and validated ranges.
**Reset defaults** restores the library limits, and **Run** bypasses the
300 ms input debounce. The pane scrolls below fixed tabs and names the active
settings. Numeric fields accept scientific notation. The control variate uses a scalar beam baseline for a
fixed-wavelength polarized roulette run. The two coefficients available are
the library's unit coefficient and pilot-optimal coefficient. Colour, Sources
and Hero batches share a resizable bottom dock with its own maximize and
restore control. The viewports stay visible in the docked layout. The spectrum,
chromaticity, detector maps and colour differences each have a resizable,
independently scrollable section. The split fractions, theme, named trace
presets and custom sources are stored in the per-user `taffeta-viewer`
configuration directory.

The grouped source dropdown shares identifiers with `--colour-source`.
Navette supplies D65 and the named CIE illuminants, including its measured
fluorescent, discharge and LED tables. The viewer also supplies RGB LED and
RGB laser presets. Custom RGB sources expose peak wavelength, FWHM,
optional long-wavelength FWHM for a split Gaussian, and relative integrated power.
Duplicating a tabulated illuminant preserves its table and provides an editable
wavelength shift. The editor lists locked catalogue entries and custom
entries separately. The preview shows the live spectrum, integrated sRGB and
CIE x/y chromaticity. **Use in trace** accepts a valid draft.

The hero pane shows the wavelengths, PDF and weight per unit launch flux for
each configured spectral packet. An explicit hero run traces one such packet
through each independently sampled pupil batch. Eight rows at a time get
separate tick lanes with bidirectional table/plot hover. The muted bars in a
large schedule count all wavelengths in 80 bins. The curves share one
wavelength band and are normalized to unit area over that band. Markers sit
in a dedicated strip, and the hero wavelength uses a taller and wider tick.
A fixed wavelength appears as a delta in the table.

Inspector edits update the engine prescription. The viewer validates the
candidate and builds its geometry before committing the change. Undo and redo
retain up to 64 edits per loaded design. The inspector supports rigid placement,
conic and radial-asphere radius and conic constant, analytic aperture sizes,
catalogue materials, simple-surface coatings and prism wall behaviour. The
pentaprism preset exposes the last control on real prism faces. Sequential
position and rotation use coordinate breaks in the original sequential chain.
The form provides X/Y/Z inputs and a searchable material catalogue. Each
parameter appears once.
Shared regional patches, solved apertures, fixed polygon boundaries and
interaction-owned coatings expose their restrictions in tooltips.

## Frame times

The release build measured the 40-mirror cascade on Windows with a Ryzen 9
5950X and an RTX 3090. The median covers 21 forced redraws per layout after
five warmup frames. Each timing includes wgpu submission, synchronous readback
and creation of the GPUI image for every visible cell. Display presentation
falls outside the timer.

| Visible cells | Median redraw |
|---|---:|
| 1 maximized | 3.26 ms |
| 4 cells | 2.51 ms |

Reproduce the measurement with `taffeta-viewer --preset cascade --dark --benchmark-views`.

## Screenshots

| View | Capture |
|---|---|
| Four cells | [Dark](screenshots/refine-grid-dark.png), [light](screenshots/refine-grid-light.png) |
| Maximized perspective cell | [Dark](screenshots/refine-max-dark.png), [light](screenshots/refine-max-light.png) |
| Ray tracer with enabled and disabled controls | [Dark](screenshots/refine-config.png), [light](screenshots/refine-config-light.png) |
| Docked colour maps, spectrum and chromaticity | [Dark](screenshots/refine-colour.png), [light](screenshots/refine-colour-light.png) |
| Docked source editor with custom RGB settings and catalogue | [Dark](screenshots/refine-sources.png), [light](screenshots/refine-sources-light.png) |
| Docked 64-batch plot and table with the all-batch histogram | [Dark](screenshots/refine-hero.png), [light](screenshots/refine-hero-light.png) |
| Cooke triplet surface fields | [Dark](screenshots/refine-inspector.png), [light](screenshots/refine-inspector-light.png) |
| Pentaprism wall controls | [Dark](screenshots/refine-prism.png), [light](screenshots/refine-prism-light.png) |

## Verification and limits

- The viewer passed formatting, Clippy with warnings denied, all 38 workspace
  tests and the release build. Tests cover serializing presets and sources,
  solver-specific enablement, source flags, engine-equivalent hero batches,
  configured hero, polarized beam and control-variate traces, and analytic inspector edits
  with undo/redo. Additional tests cover orthographic framing, PDF
  normalization, and exact scientific-notation input for large integers.
- The main workspace passed formatting, Clippy, tests and documentation in
  the initial refinement. The review fixes are confined to `viewer/`.
  The original engine changes expose three existing capabilities to the viewer.
  `taffeta_color::named_illuminant` uses the existing navette dependency,
  `HeroImportance::pdf` gives the exact continuous sampling density, and
  `WallBehaviour::{interaction, role}` lets the inspector use the same
  behavior as the prism and plate builders.
- `dirs` 5.0.1, `serde` 1.0.230, `serde_json` 1.0.157 and `tempfile`
  3.27.0 are new direct viewer dependencies. Each is MIT OR Apache-2.0
  and was already present transitively in the viewer lockfile.
- The configurable solver drives the detector analysis for the cascade, slab
  and facet presets. The 3-D overlay shows the representative prescription
  ray fan and retraces that fan on inspector edits. The stochastic path
  supports nearest-cell and CIC accumulation.
  Shared KDE is available on hero traces.
- The inspector edits the in-memory design. Importing the same file again
  reloads the prescription from disk. Changes to simple coatings use bare
  interfaces or ideal reflection fractions. Imported coating stacks and
  polygon vertices retain their library representations.
- Screenshot capture uses the viewer's xcap path. Orca's Windows accessibility
  provider failed to start this executable during initial refinement. The
  reviewed captures show both themes, the dock and the editable fields. The
  viewer tests verify the resulting prescription changes. Tooltips for
  disabled tracer fields use the same applicability rules as the controls.
- Cargo reports the existing future-incompatibility notice for transitive
  `proc-macro-error2` 2.0.1.
