# `taffeta-export`: glTF, 2-D sections and STL (A8, F9)

The new crate `crates/taffeta-export` writes a system for viewing and for
mechanical work. The analytic surfaces stay the source of truth. No tracer reads
a file that this crate writes. STEP came later, see its
[report](step-export-report.md).

| Step | Commit | Content |
|---|---|---|
| X1 | `c7eb8c7e` | tessellation to a tolerance, GLB and glTF; the viewer uses the crate |
| X2 | `e30f664c` | 2-D sections as SVG, DXF, PNG and PDF |
| X3 | `b46da892` | STL |
| Entry points | `00a07ad3`, `fe22419a` | the program `taffeta-export`, the Python functions |
| Fix | `a1aeec92` | a wrong "faces cross" refusal, found with real lenses |

![The example doublet](a8-doublet.svg)

## 1. How to use it

```sh
cargo run -p taffeta-export -- lens.component.json lens.glb --image-mm 92
```

```python
taffeta.export_file(system, "lens.svg", taffeta.ExportOptions(fields=[0.0, 5.0]))
```

- The file ending names the format. No writer replaces a file unless told to
  (`--overwrite`, `overwrite=True`).
- `save` and `export_file` return what the file leaves out, one sentence each.
- In Rust, `encode` gives the bytes. In Python, `export_bytes` and `export_text`
  do.

## 2. Design

### 2.1 Tessellation

- `mesh.rs`, `scene.rs` and `rays.rs` moved out of the viewer. The viewer keeps its
  own picking, as the trait `Picking`, and its fixed display resolution.
- `within(tolerance_mm)` refines the longest edges until the sampled distance to
  the surface is below the tolerance. Rim points lie on the true rim.
- The distance is measured at samples in each triangle. **It is not proven between
  the samples.** The tests sample more densely than the refinement does.
- More than 2,000,000 triangles is an error.
- A lens with two different semi-diameters gets a conical edge.

### 2.2 glTF

- Axes are those of Taffeta. Only the unit changes, from mm to m.
- Each lens is a node with its glass index in `KHR_materials_ior`. Rays are lines.
  `KHR_materials_volume` is not written.
- The JSON is written with `serde_json`, not `gltf-json`: fewer dependencies, and
  a fixed key order. The crate `gltf` is a test dependency only.

### 2.3 2-D sections

- The default plane is YZ. `--plane xz`, or an origin and two directions in Rust
  and Python, choose another.
- Spheres are true arcs. Other conics are exact in SVG as ellipses or
  parabolas. A hyperbola is split into parabolas within 1e-6 mm. Everything else is a
  polyline within the curve tolerance, 1e-3 mm by default. SVG marks those with
  `data-error-mm`.
- The plane must hold the local z direction of a curved surface. A tilted one is
  left out and named in a note. A flat surface can be cut by any plane.
- A plane that cuts nothing is an error. Rays that leave the plane are not drawn,
  and a note counts them. The notes are in the file as well.
- SVG has true size, 1 unit = 1 mm. DXF is R12: it opens almost everywhere,
  but it has no unit field, no ellipse and no spline. So the unit is a comment, and
  conics other than circles are polylines.
- Text is escaped: XML entities in SVG, `\U+XXXX` in DXF. A test uses names
  with markup, quotes, line breaks and non-ASCII letters.
- Lengths have 9 decimals, so rounding is at most 5e-10 mm.
- PNG and PDF are rendered from the same SVG. `usvg` turns arcs into cubics, with an
  error of about 1e-4 mm. Take dimensions from SVG or DXF.
- PNG and PDF use an embedded cut of Roboto (35 KB). They never read system fonts.

### 2.4 STL

- Binary, in mm. It holds every closed solid. `--solid NAME` picks one.
- Not written, and listed by name with the reason: single surfaces such as
  mirrors, the stop and detectors; the filled gap of a joint; open bodies such
  as a Mangin mirror or a prism built from single faces.
- A system without any solid is an error, not an empty file.
- Coordinates are 32-bit floats, as the format asks. That rounds by less than 6e-8
  of the value.

### 2.5 Repeatable output

There is no date, no random number and no hash order in a file. Two runs gave 48
equal files. Another platform may differ in the last digit, because its sine and
cosine may. That was not checked.

## 3. Checks

### 3.1 glTF

- Khronos validator 2.0.0-dev.3.10, run locally: **0 errors, 0 warnings, 0 infos, 0
  hints** for the GLB and the glTF of singlet, doublet, Cooke triplet with rays,
  folded system, waveguide and assembly. The same for the GLBs of 70 lenses from
  `data/lenses`.
- The crate `gltf` reads the files back. The tests compare names, vertices and indices.

### 3.2 Tessellation error

Largest distance found by dense sampling, over all surface kinds:

| Tolerance | Largest distance |
|---|---|
| 0.1 mm | 3.94e-2 mm |
| 0.01 mm | 4.15e-3 mm |
| 0.002 mm | 8.3e-4 mm |
| 0.03 mm, hemisphere | 1.16e-2 mm |

### 3.3 Radii in SVG and DXF

| Quantity | Largest difference | Limit from rounding |
|---|---|---|
| arc radius against the prescription | 3.0e-10 mm | 5e-10 mm |
| arc centre | 4.8e-10 mm | 5e-10 mm |
| exact curve against the surface | 3.6e-15 mm | – |
| sampled curve, tolerance 0.01 mm | 4.2e-3 mm | – |
| sampled curve, tolerance 1e-4 mm | 4.9e-5 mm | – |

Systems: singlet, doublet, Cooke, folded; three planes, mirrored ones too. If the
plane passes beside the vertex, the arc has the radius of that cut,
√(R² − h²), and a note says so.

`ezdxf` audit: 0 errors and 0 repairs in the 6 example DXFs and in 94 DXFs of real
lenses.

### 3.4 STL

Every solid is closed (each edge is used once in each direction) and has a
positive volume, so it is wound outwards.

| Solid | Tolerance | Relative volume error |
|---|---|---|
| singlet, 1259.6428 mm³ | 0.02 mm | −2.36e-3 |
| | 0.005 mm | −6.03e-4 |
| | 0.001 mm | −1.49e-4 |
| lens with R ± 15 mm | 0.01 mm | −4.0e-4 |
| waveguide plate | flat | below 1e-6 |

The sign is right: a mesh of a convex solid lies inside it.

### 3.5 Real lenses

The program ran over all 1,974 files in `data/lenses`, in 30 s, at 0.05 mm.

| Format | Written | Refused |
|---|---|---|
| SVG, DXF, GLB | 1,960 each | 13 declare no stop, 1 has an impossible aperture |
| STL | 1,949 | 11 have no solid, 13 have faces that cross, 1 has an impossible aperture |

- **No stop:** rays cannot be aimed. The message says that `--rays 0` leaves them out.
- **Faces cross:** I checked all 13 against the prescription with separate
  arithmetic. Twelve have a negative edge thickness, from -0.04 to -7.8 mm. The other is a
  prism whose round, tilted faces meet.
- **Impossible aperture:** `stereo-microscope-objective-200-mm-na-0-12-kurata-1998.json`
  states a semi-diameter of 25 mm on a radius of 21.0069 mm (C3, `s2`).

An earlier, smaller run found that a meniscus whose steep face has the larger rim was
refused by mistake. That is fixed and tested, and the numbers above are from after the fix.

### 3.6 The pictures

I looked at each PNG:

- **Singlet:** biconvex lens, nine rays in three colours, spherical aberration
  at the image.
- **Doublet:** two cemented parts with labels above and below, a sharp focus.
- **Cooke:** three lenses, the stop on the back of the second, three fields. Blocked
  rays end at the lens that blocks them.
- **Folded:** lens, stop, mirror at 45°, the image above.
- **Waveguide, XZ:** plate, ten facets, the coupler at the bottom, the eyebox.
- **Assembly:** two lenses on one axis.

The PDF of the doublet has the page size of the SVG, 95.911 × 37.560 mm. I looked at
it as well.

## 4. Dependencies

`cargo tree` before and after:

| Crate | Before | After |
|---|---|---|
| all nine engine crates | – | identical |
| `taffeta-py` | 124 | 127: `taffeta-export`, `earcutr`, `itertools` |

No engine crate depends on `taffeta-export`. The main lock file has no `gpui` and no
`wgpu`, and no version in it changed.

- `resvg` 0.45.1 and `svg2pdf` 0.13.0 share one `usvg`. They are the newest pair that
  builds with Rust 1.88. `cargo +1.88.0 check` passes with both features.
- `taffeta-export` has 131 crates without features, 171 with `png`, 185 with `pdf`
  or both.
- **Licences:** MIT, Apache-2.0, BSD-2, BSD-3, Zlib, ISC, BSL-1.0, 0BSD, Unlicense or MIT,
  MPL-2.0 (our own and `navette`). `unicode-ident` and `unicode-properties` add
  Unicode-3.0. All are permissive or already in use. ISC, from `earcutr`, is new here.
- `licenses/Export-dependencies.txt` has the texts of `earcutr`, `tiny-skia`,
  `arrayref` and Roboto. It ships in the wheel.
- No code came from Opossum or from OpticsLab's `cad.rs`.

### Wheel size

Windows, release, no PGO:

| Wheel | Bytes | Against before |
|---|---|---|
| before | 4,918,415 | – |
| **without PNG and PDF (default)** | 5,213,762 | +6 % |
| `png` | 6,263,883 | +27 % |
| `pdf` | 6,640,617 | +35 % |
| both | 6,861,796 | +40 % |

**PNG and PDF are off by default.** Both add 1.65 MB and 51 crates, and SVG has the same
drawing. A wheel without them raises a `TaffetaError` that names the feature and the
build command. `export_formats()` lists what a wheel can write.

## 5. Commands

| Command | Result |
|---|---|
| `cargo fmt --all --check` | clean |
| `cargo clippy --workspace --all-targets -- -D warnings` | clean |
| the same for `taffeta-export` and `taffeta-py` with `png`, `pdf` | clean |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | clean |
| `cargo check -p taffeta-py` | clean |
| `cargo +1.88.0 check -p taffeta-export -p taffeta-py --all-targets`, both features | clean |
| `cargo test -p taffeta-export --features png,pdf` | 31 passed, 0 failed |
| `cargo test -p taffeta-export -p taffeta-py` | 31 passed, 0 failed |
| `cd viewer && cargo test --workspace --locked` | 38 passed, 0 failed |
| viewer: `cargo clippy --all-targets -- -D warnings`, `cargo check`, both `--locked` | clean |
| `pytest tests`, default wheel | 285 passed, 0 failed |
| `pytest test_export.py test_examples.py`, wheel with both features | 29 passed, 0 failed |
| `mypy --strict tests` | clean |

No engine crate changed, so their tests were not run again.

## 6. Limits

- Not run: Linux, macOS, Python 3.10. The sdist was built, but no wheel was built from it.
- The viewer was built and tested, not opened. `cargo fmt --check` in `viewer/`
  reports `presets.rs`, which this work did not touch.
- No CAD program opened the DXF or the STL. `ezdxf` and the tests did.
- "Faces cross" is checked at the mesh points only.
- A cement layer that a document states as its own medium is drawn and named as a
  lens, for example "Lens 2" in `example-achromat.component.json`. It is also a solid
  in the STL, 5 µm thick there.
- Waveguide rays are capped: 4,000 segments in a section, 50,000 in glTF. In Python only
  paths that reach a detector with more than 1e-4 of the energy are drawn.
- A public wheel with `png` or `pdf` needs the MIT notices of the other crates too.

Changed after this report: a cement layer of at most 0.1 mm between two lenses is
named "Cement" and is not a solid in the STL. The owner opened the DXF, STL and glTF
samples in a CAD program. What came of it is in the [STEP report](step-export-report.md).

## 7. Questions for the owner

1. Is a wheel without PNG and PDF the right default? The other choice costs 1.65 MB.
2. Should a cement layer be named "Cement", and be left out of the STL as the filled
   gap of an assembly joint is?

3. The lens file with the impossible aperture (3.5) is a data defect. Should it be fixed in the
   catalogue? I did not touch `data/`.

## 8. Proposed amendments

I did not edit these.

- **`docs/followup-plan-0.2.x.md`, F9:** mark X1 to X3 as done and link this report. F10 can
  start from `Layout` and `svg::to_svg`.
- **`docs/implementation-plan-0.2.0.md`, A8:** mark as done, with STEP still open.
- **`docs/plan-2026-12.md`, Export:** say that the JSON is written with `serde_json`, that DXF is
  R12, and that PNG and PDF are opt-in in the wheel.
- **`docs/results.md`:** add a section with these rows.

| Quantity | Value | Tolerance | Test |
|---|---|---|---|
| Mesh distance, all surface kinds | 4.15e-3 mm | 0.01 mm | `tests/tessellation.rs` |
| Arc radius in SVG and DXF | 3.0e-10 mm | 5e-10 mm | `tests/layout.rs` |
| STL volume of a singlet at 0.001 mm | −1.49e-4 relative | – | `tests/stl.rs` |
| Khronos validator, 6 examples | 0 errors, 0 warnings | 0 | run by hand |
