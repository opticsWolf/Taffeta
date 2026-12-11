# Taffeta viewer: plan

Branch `viewer`, cut from `main` at `d1f754b` (Phase H), 2026-12-11.

The goal is a simple desktop app, pure Rust, that shows Taffeta's optical
elements and assemblies in 3-D, together with the rays traced through them:
- lens systems;
- mirrors and prisms;
- waveguide plates with gratings and facet arrays;
- detectors and eyeboxes.

It is a viewer, not an editor. It reads systems that Taffeta already builds and
draws them exactly.

## Decisions, with the reasons

### 1. The UI shell: gpui-kit (the owner's choice), 3-D through wgpu into a GPUI image

The shell is **GPUI through `gpui-kit`** (longbridge, Apache-2.0; crates.io
`gpui-kit`, which brings `gpui`, `gpui-base`, `gpui-component` and the default
assets). Its components cover the panels:
- a tree for the element list;
- a dock or resizable panels;
- forms or descriptions for the inspector;
- a toolbar, a slider and a status bar.

egui is not used.

GPUI draws 2-D only: quads, paths, text and images. It has no 3-D viewport. The
3-D scene is therefore rendered by **wgpu, off-screen, on its own device**, into
a texture of the viewport's size. The frame is read back and handed to GPUI as
an image element (`ImageSource::Render` / `RenderImage`, or the equivalent the
pinned gpui version offers).
- It is re-rendered only when the camera, the scene or the viewport size
  changes, not every frame.
- At 1–2 megapixels the read-back costs a few milliseconds, which is fine for a
  viewer.
- All of it sits behind a small `Viewport` trait in the app. A zero-copy shared
  surface (the GPUI-3D community approach: the same GPU device as GPUI,
  composited without a copy) can replace it later without touching the rest.

GPUI's mouse and keyboard events (drag, scroll, modifiers, keys) drive the
camera in `taffeta-view`, and a click becomes a picking ray.

Version pinning: pin `gpui-kit` to one release in `Cargo.toml` (0.13.x at the
time of writing). gpui still changes between releases. Use the gpui that
gpui-kit re-exports; do not add a second, separate `gpui` dependency.

All the optics-to-geometry work still lives in the **UI-free crate**
`taffeta-view`, so the shell stays thin.

### 2. No CAD kernel

Taffeta surfaces are analytic: a sag `z = sag(x, y)` over an aperture, placed by
a `Frame`. A viewer can tessellate them directly, and the mesh can be checked
against the sag itself. A B-Rep kernel (truck, OpenCASCADE, fornjot) would
approximate what Taffeta already knows exactly, and OpenCASCADE is C++, so it is
out on the pure-Rust rule. truck stays a candidate only for a later STEP export
(V6).

### 3. Pure Rust

Every dependency is a Rust crate. No C or C++ libraries are linked: no
OpenCASCADE, no SDL, no Qt. wgpu talks to the system's graphics driver (DX12,
Vulkan or Metal), which is fine. A file dialog, if added, is `rfd`, with its
xdg-portal backend on Linux so it needs no GTK.

### 4. Exact picking

A click in the viewport becomes a ray from the camera. Picking intersects it
with the scene through Taffeta's own `Surface::intersect`, not through the mesh,
so the picked point and normal are exact.

## Crates

| crate | what | depends on | in `default-members` |
|---|---|---|---|
| `viewer/taffeta-view` | UI-free: scene extraction from Taffeta systems, tessellation, lens solids, ray polylines, camera maths, picking | taffeta-core, -seq, -waveguide, taffeta | no |
| `viewer/taffeta-viewer` | the app binary: gpui-kit shell, off-screen wgpu renderer, panels | taffeta-view, gpui-kit, wgpu, bytemuck, glam, pollster | no |

Both crates live in `viewer/`, a side project with its own Cargo workspace and
lock file (decided by the owner at the merge, 2026-12-11). The root workspace
excludes the folder, so `cargo test --workspace` never builds a GPU stack, and the
engine's dependency tree has no gpui-kit or wgpu in it. The viewer uses the engine
crates by path; build it from `viewer/` with `cargo run --release -p taffeta-viewer`.

## Milestones

Each milestone ends with:
- `cargo clippy -p taffeta-view -p taffeta-viewer --all-targets` clean;
- `cargo test -p taffeta-view` green;
- the app building and starting;
- a dated entry in `viewer/taffeta-viewer/PROGRESS.md`: what works, a
  screenshot path if one was taken, and what is next.

### V0: scaffold

- The two crates.
- A window with an empty 3-D viewport: a ground grid and the xyz axes, with
  orbit, pan and zoom on the mouse, and a fit-all key.
- The camera maths (view and projection matrices, orbit about a target,
  screen-to-world ray) lives in `taffeta-view`, with unit tests.

### V1: geometry, the heart of it (`taffeta-view`)

- **One surface.** A triangle mesh for any `taffeta_core::Surface`:
  - sample the aperture in local x and y (a polar grid for circular and annular
    apertures, a rectangular grid for rectangular ones);
  - take z from `sag`;
  - transform by the surface's `Frame`;
  - per-vertex normals from the geometry's own `normal`.

  Resolution is adaptive to curvature and aperture, with a cap.
- **Lens solids.** Two consecutive refracting surfaces with glass between them
  become a closed solid: front cap, back cap, and an edge strip joining the two
  rims (a cylinder for a round lens, flat sides for a rectangular one). Flat-edge
  or flange geometry is not modelled; the strip is the rim-to-rim ruled surface.
- **A sequential system.** A `SequentialSystem` / `ResolvedSystem` becomes a
  list of elements, each with a role and a colour:
  - lenses (solids);
  - mirrors (one surface, coloured as metal);
  - the stop (a ring);
  - the image plane (a thin rectangle or disc);
  - coordinate breaks: not drawn, but applied.
- **A waveguide scene.** A `taffeta_waveguide::Scene` becomes elements:
  - the plate (both faces and the edge walls as one solid);
  - grating regions (patches on their face, coloured by role: in-coupler, fold,
    out-coupler);
  - facets (thin quads, coloured by reflectance);
  - prisms or wedges;
  - detectors and eyeboxes (a translucent rectangle).

  This covers `SlabBuilder`, `CascadeBuilder` and `FacetArrayBuilder` products.
- **Tests:**
  - every mesh vertex lies on its sag to 1e-9 mm;
  - mesh normals agree with `Geometry::normal` to 1e-9;
  - lens solids are watertight (every edge is shared by exactly two triangles);
  - element counts and roles are right for the Cooke triplet, the 40-facet array
    and the 40-mirror cascade.

### V2: rendering (`taffeta-viewer`)

- An off-screen wgpu pipeline whose frame is shown as a GPUI image (decision 1):
  - depth buffer and MSAA;
  - Blinn–Phong shading with a headlight;
  - glass drawn translucent (alpha, sorted back to front per element), metal
    opaque, detectors as a translucent tint;
  - optional silhouette edges.
- Exact picking (decision 4). A hover shows the element and surface name; a
  click selects and highlights.
- A section view: clip half the scene on a plane through the optical axis, so a
  lens's cross-section reads like a layout drawing.

### V3: rays

- **Sequential.** A ray fan or grid per field and wavelength through the
  system, drawn as polylines from the per-surface hit points of the seq trace.
  Colour by wavelength (visible spectrum to RGB) or by field.
- **Waveguide.** `PathRecord`s from a deterministic or roulette trace, drawn as
  segments. Colour by energy on a log scale, with a slider for the energy floor
  and a cap on segment count, because a 40-facet tree is large.
- Rays are toggled per field and wavelength.
- Tests in `taffeta-view`: the polyline points equal the traced hit points.

### V4: the app around it

- **Left panel:** a tree, system → elements → surfaces.
- **Right panel:** a read-only inspector for the selection:
  - radius, conic and coefficients;
  - thickness and material, with the index at the primary wavelength;
  - coating name;
  - aperture;
  - for a grating, period and orders;
  - for a facet, tilt and reflectance.
- **Toolbar:**
  - presets;
  - view presets (iso, top, side, along the axis) and fit all;
  - section on or off;
  - rays on or off;
  - a screenshot to PNG.
- **Status bar:** frame time, triangles, rays.
- **Presets** are built in code from the `taffeta` facade and the fixtures the
  tests already use:
  - a singlet, an achromat and the Cooke triplet;
  - a fold mirror;
  - the grating slab expander;
  - the 40-mirror cascade;
  - the 40-facet array, and its 2-D variant.
- **Command line:** `cargo run -p taffeta-viewer --release -- --preset cooke`.

### V5: loading files

- `.zmx` through `taffeta-io`. Its reader produces a format-neutral model, and
  `taffeta-io` does not build a traceable system from it yet.
- Write the smallest adapter from the model to a `SequentialSystem` that covers
  standard and even-asphere surfaces, thicknesses, glasses from the catalogue
  and semi-diameters.
- Anything it cannot build is shown as an error naming the surface, and is
  never skipped silently.
- If the adapter grows beyond a viewer's scope, stop and report.

### V6: later, not in this branch's first pass

- A zero-copy GPUI viewport (shared device and surface) in place of the read-back.
- STEP export through truck.
- Editing parameters with a live re-trace.
- Spot diagrams and the eyebox map in a side panel.

## Rules for the work

- **Pure Rust** (decision 3). New dependencies are listed with their reason in
  the crate's README.
- **Existing crates stay as they are.** If the viewer needs something that is
  not public, add the smallest read-only accessor to that crate and list it in
  `PROGRESS.md`. No changes to tracing behaviour or numbers; every existing test
  must pass unchanged.
- **Do not edit `docs/plan-2026-12.md`.** Main's Phase I work is going on in the
  other worktree.
- Code style: follow the workspace's clippy settings. Doc comments on public
  items, as in the other crates.
- Commit on the `viewer` branch at the end of each milestone, with a clear
  message. Never push and never merge into `main`; the owner decides that.
- Never use heredocs to write code; use file tools.
