# F10 drawing sheet: scope of the first version

Given by the owner on 2026-12-24. **On hold** until the owner supplies the text of
ISO 10110 and ISO 12123. The notation below is a draft and has to be checked against
the edition that is supplied.

## What it is

A tabular drawing sheet in the style of ISO 10110-10 for one **singlet**: spherical,
plano or aspheric. SVG and PDF, built on `taffeta_export::layout`, with entry points in
Rust, Python and the command line. PDF needs the `pdf` feature, which stays out of the
default wheel.

## Content

**Frame and title block.** A4 or A3 landscape, scale, millimetres, projection symbol
(first angle by default, third angle on request), reference wavelength, part name or id,
revision, date, author, and a reference to ISO 10110-11 for what is not specified.

**Section view.** The optical axis past both vertices. The true profile, for an asphere
its own sag curve. Diameter and centre thickness with tolerances, edge thickness as a
reference dimension, the clear aperture on both faces, protective bevels. Marks for
surface 1, surface 2 and an aspheric face. On an asphere also the vertex datum.

**Table**, left surface, material, right surface:

| Column | Fields |
|---|---|
| Surface | radius with CX or CC, or a reference to the asphere block; clear aperture; `3/` form; `4/` centring; `5/` imperfections; coating |
| Material | name and catalogue; n_d and V_d with tolerances; `0/` stress birefringence; `1/` bubbles and inclusions; `2/` homogeneity and striae |

`6/` and the surface texture appear only when the document states them. A field that is
not specified stays empty or shows a dash. No tolerance is ever invented.

**Asphere block** (ISO 10110-12). The sag formula the engine uses, printed in full; the
radius, the conic constant and every coefficient that is not zero; a sag table with 10 to
20 rows from the axis to the edge of the clear aperture, with the departure from the
best-fit sphere.

## Not in the first version

Leader-line callouts, prisms, assemblies and cemented doublets, and blank drawings after
ISO 12123.

## Done when

1. Symbols, separators, signs and units are checked against the supplied text.
2. The SVG and the PDF of a spherical and an aspheric singlet have been looked at: no
   overlapping text, correct profile and scale.
3. A budget from inverse tolerancing (F8) appears on the sheet, value for value.

## Differences to settle

- The plan asked for a doublet example. This scope leaves cemented doublets out and
  replaces it. The first version ships a spherical and an aspheric singlet instead.
- F8 budgets radius or power, irregularity, tilt, decenter, thickness, index and Abbe
  number. It does not budget the diameter or an asphere's slope. Those come from the
  document or stay empty.
