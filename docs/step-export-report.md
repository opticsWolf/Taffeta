# STEP export, and one STL file for each part

Made on 2026-12-24, after the owner opened the samples of the
[export crate](a8-export-report.md) in a CAD program. A CAD program read the STL of
the doublet as one object, and the STL of the folded system had no mirror. Both follow
from what STL is: triangles without names, and closed solids only.

## 1. How to use it

```sh
taffeta-export doublet.assembly.json doublet.step
taffeta-export doublet.assembly.json doublet.stl --separate
```

```python
taffeta.export_file(system, "doublet.step")
taffeta.export_solids(system, "doublet.stl")   # doublet-lens-1.stl, doublet-lens-2.stl
```

`.stp` works too. `--solid NAME` and `ExportOptions(solid=...)` pick one part in both
formats.

## 2. What a STEP file holds

AP214, millimetres, one product for each part below one product for the system. A CAD
program therefore shows "Lens 1" and "Lens 2" apart.

| Element | Written as |
|---|---|
| lens, waveguide plate | a solid |
| mirror, facet, prism face, single interface | a surface without thickness |
| stop, image, detector, grating region, cement, filled gap of a joint | left out, with a note |

| Face | Written as | Exact |
|---|---|---|
| plane; sphere with a round aperture on its axis | plane, sphere | yes |
| conic, asphere, Forbes, axicon on its axis | a spline profile swept about the axis | within 1e-6 mm |
| biconic, toroid, XY, Zernike, Zernike on another shape, any face off its axis | a cubic spline patch, cut at the rim | within 1e-6 mm |
| Powell roof | two patches that meet at the ridge | within 1e-6 mm |
| edge between equal round rims; between two exact circles | cylinder; cone | yes |
| any other edge | straight lines between the two rims | within 1e-6 mm |

A spline is refined until it is within 1e-6 mm at every checked point, two between
neighbouring samples in each direction. Between those points nothing is proven. A face
that does not get there is left out, and the note names it. The known case is a sharp
axicon with its tip beside the centre of the aperture.

A Fresnel face is its smooth substrate, as in the other formats. The writer is
`taffeta-export/src/step.rs`, without a new dependency.

## 3. Checks

The tests read each file as text: every reference exists, every loop is closed, and every
edge of a solid is used once in each direction.

`scripts/step-check.py` reads the files with OpenCASCADE, the kernel of FreeCAD. It is not
part of CI. Results on Windows:

| Files | Result |
|---|---|
| 73 test bodies: 12 shapes, 8 pairs of rims in three positions, roofs, a wedge, a knife edge, a telescope | all valid |
| 12 shapes as a lens: volume against an integral of the sag | within 3e-8; the Powell roof 7e-7, which is the error of the integral |
| points of the true surfaces, up to 84 on each lens | at most 4.7e-7 mm from the body |
| 1,974 files of `data/lenses` | 1,960 written in 11 s, all valid |

The other 14 are 13 with crossing faces and one with an impossible aperture; see
[3.5](a8-export-report.md#35-real-lenses). The median file has 36 KB, the largest 2.3 MB.

## 4. Defects found on the way, in all 3-D formats

- **Twisted edge.** A lens with a round front and a rectangular back, or with polygons
  turned against each other, had a twisted edge in glTF and STL. A sample lost a third of
  its volume. Rims are now joined by their angle about the axis.
- **Missing mirror.** A mirror that is also the stop was not drawn, only its stop ring.
  The primary mirror of the WIYN telescope was missing. Two gratings of the library were
  too.

## 5. Limits

- Between rims of different shape there is no single right edge. The mesh and the STEP
  file differ there by up to 7 % in volume.
- One CAD kernel has read the files. Others may treat them differently.
- The parts carry no colour and no glass name.
- The date in the file is fixed, so that equal systems give equal files.
