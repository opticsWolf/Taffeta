# Format 1: `taffeta.component/1` and `taffeta.assembly/1`

Status: draft, frozen for review. Schemas in `crates/taffeta-io/schemas/`, Rust DTOs in
`crates/taffeta-io/src/document/`, examples in `crates/taffeta-io/tests/data/`. The relation
resolver and the frame cross-check described in §1 live in
`crates/taffeta-io/src/document/placement.rs` behind `resolve_placements`, which returns the
placements and every diagnostic together; `validate_assembly` checks structure — missing
placement, relation cycles, unknown addresses — and `taffeta::document` is what turns the
resolved placements into a traceable system.

The root format is tracer-first. Anything a ray tracer does not need is either optional
(`tolerances`, `fabrication`, `meta`) or absent. Nothing in the format requires a thin-film
evaluation, a CAD kernel or a drawing parser to load. A component declares `kind: "stack"`, the
only kind version 1 defines; see *What is deliberately not here* for `solid`.

## The five structural decisions

### 1. Placement has one source of truth

An instance carries either a `frame` (absolute, in the assembly root frame) or `relations`
(declarative, e.g. `face_contact`). When it carries both, **relations decide**: they are resolved
in DAG order, and the authored frame is then checked against the result, warning (`W010`) when the
translation exceeds `conventions.frame_agreement_tolerance_mm` or the optical axis turns by more
than `conventions.frame_agreement_tolerance_arcsec`. One code covers both kinds of disagreement
and the message names both figures. A mismatch never blocks loading: importers emit frames and
rounding must not be fatal.

- Relations are the authoring path; frames are what importers emit.
- A cycle in the relation graph is an error (`E016`), never a silent fallback to the frame.
- An instance with neither is an error (`E014`).
- The schema allows both, because rejecting the pair would force every importer to strip the
  frame it computed; the loader keeps it as a cross-check instead.

**Orientation.** A relation also decides which way the part faces, and it is the only thing that
does: a tilt in an authored frame is checked, never obeyed.

- `face_contact` makes the instance coaxial with its target. Its rotation is the target's,
  followed by a half turn about local x when `flip` is true.
- `axis_coincident` and `concentric` do the same for orientation and force the lateral offset to
  zero, but they do not touch: the axial coordinate stays free, and the instance's own `frame`
  supplies that one number. With no frame there, the part is underdetermined and that is `E027`.
  `concentric` differs from `axis_coincident` in intent only in version 1 — both align the axes,
  and the outer-cylinder centering it promises is a fabrication datum, not a placement.

**The contact rule is on-axis vertex to vertex.** For faces `a` (on the target) and `b` (on the
instance), with `z_a` and `z_b` their vertex heights inside their own components:

```text
origin = T_target([0, 0, z_a + gap]) - R_self([0, 0, z_b])
```

`R_self` is the target's rotation, turned by the half turn when `flip` is set. `gap` belongs to
the joint: a cemented interface's `bond_thickness_mm` when one spans the two faces, otherwise the
relation's own `gap_mm`, otherwise zero.

**Not in version 1: edge or mechanical contact.** That case depends on the sag of both faces and
on where the edge is, so it needs a geometry the format does not carry; a `face_contact` is always
vertex to vertex.

### 2. Cemented doublets, two ways, one rule

Both are legal, and they are not the same document:

- **One catalog SKU** — a single `component` with four surfaces and an internal cement layer:
  `to_next_mm: 0.005` plus `medium_after: {"ref": "NOA61"}` between surfaces 1 and 2.
  See `example-achromat.component.json`.
- **A custom assembly** — two components, one `interfaces[]` entry with
  `kind: "cemented"`. See `example-doublet.assembly.json`.

**Interface rule.** A component is a closed part: it begins and ends in the assembly's ambient
medium, which is why `E004` forbids a trailing `medium_after` on its last surface. An interface
therefore owns the **gap between two parts**, never anything inside either one:

- a `cemented` interface fills the gap between `L1`'s last face and `L2`'s first face with
  `cement`, and its `bond_thickness_mm` is the **single statement** of that gap: a
  `face_contact` between the same two faces inherits it, and a `gap_mm` that contradicts it by
  more than `frame_agreement_tolerance_mm` is an error (`E026`). A pair has one gap, not two;
- no face's `medium_after` is touched. On a surface inside a part it is that part's own glass, so
  replacing it would turn the element into cement; on the last surface it does not exist;
- the interface applies its coating policy to the two mating faces: `drop` (default — a cement
  layer against a coated face is a defect unless the shop says otherwise), `keep`, or `replace`
  with one coating.

The component files are never rewritten by this. `example-l2.component.json` still declares
`ar_bbar` on the face it cements, because the coating is a property of the part; the assembly's
`drop` policy is what removes it at the joint, and `example-doublet.assembly.json` is the case
that exercises it. Its `face_contact` states no `gap_mm` at all: the interface's
`bond_thickness_mm: 0.005` is the one place the 5 um appears, and `L2` resolves to
`[0, 0, 7.005]`.

### 3. Absorption is an interaction

A baffle, beam dump or blackened stop is `{"type": "absorbing"}`. The tracer terminates the ray
and never evaluates a Fresnel term or a stack to compute `R = T = 0`. Modelled as a coating, it
would cost a full thin-film evaluation per hit and would drag dispersion into a surface that has
none.

### 4. Apertures are 2-D, not CSG

`aperture` is an outer `shape` minus `obscurations`, in surface-local x/y:

```json
{"outer": {"type": "circle", "radius_mm": 75.0},
 "obscurations": [{"type": "circle", "radius_mm": 20.0}]}
```

Leaf shapes are `circle`, `rectangle`, `ellipse`, `polygon` and `half_plane`, and they compose
by `intersection` — a D-shaped lens is a circle intersected with a half-plane. Subtraction is
expressed by an obscuration, not a nested difference. This covers holes in Cassegrain primaries,
truncated lenses, spider vanes and slotted stops without a solid-modelling kernel. Full 3-D
solids stay out of scope.

### 5. Strict, with two named escape hatches

Every plain object has `additionalProperties: false` (JSON) and `deny_unknown_fields` (Rust), so
`raduis_mm` fails loudly. Two hatches are reserved, and the tracer ignores both:

- `meta` on documents, surfaces, instances and interfaces — SKUs, part numbers, inventory keys.
- `fabrication` — edge thickness, chamfer, drawing notes. Tolerances are *not* here: a diameter
  tolerance has exactly one home, in `tolerances`, so an importer and a tolerancing script cannot
  read two different values for the same edge.

Neither can change traced geometry. A tool that needs more gets a sub-schema of `fabrication`
or a key in `meta`; it never forks the format.

One honest limitation: serde cannot apply `deny_unknown_fields` to a tagged enum, so unknown
keys inside `geometry`, `interaction`, `shape` and `datum` are caught by the JSON Schema, not by
`serde_json`. Validate against the schema at the boundary; deserialize afterwards.

## ISO 10110, stored as numbers

Tolerances are structured fields. A drawing exporter formats callouts from them; a tolerancing
engine perturbs from them. No field holds a callout string. The one exception is the deprecated
free-text form of `5/C` and `5/L`, which still loads for one release so that documents written
before the fields were structured keep reading; warning `W012` says so on every file that uses it.

Parts 2, 3 and 4 were merged into **ISO 10110-18:2018**, which kept the codes `0/`, `1/` and `2/`
unchanged. The rows below still name the part each code came from, because that is what a shop
drawing and a glass catalogue quote.

| ISO 10110 | Where | Fields |
|---|---|---|
| -1 (Ø, Ø_e) | `component.outline` | `shape` (a `circle` for a round part) |
| -1 (λ) | `conventions` | `reference_wavelength_nm` |
| -2 (`0/`) | `medium.tolerances` | `stress_birefringence_nm_per_cm` |
| -3 (`1/`) | `medium.tolerances` | `bubbles: {count, grade_mm}` |
| -4 (`2/`) | `medium.tolerances` | `inhomogeneity_class`, `striae_class` |
| 12123 | `medium.tolerances` | `delta_n`, `delta_vd_pct` |
| -5 (`3/`) | `surfaces[i].tolerances.form` | `power_fringes` / `power_nm`, `irregularity_fringes` / `irregularity_nm`, `rot_sym_fringes` / `rot_sym_nm`, `rms_t_nm`, `rms_i_nm`, `rms_a_nm`, `test_wavelength_nm` |
| -6 (`4/`) | `surfaces[i].tolerances.centering` | `tilt_arcmin`, `decenter_mm`, `datum_ref` |
| -7 (`5/`) | `surfaces[i].tolerances.imperfections` | `count`, `grade_mm`, `coating_blemish: {count, grade_mm}`, `long_scratches: {count, grade_mm}`, `edge_chips_mm` |
| -8 | `surfaces[i].tolerances.texture` | `grade` (`P1`–`P4`, `G`), `rq_nm` |
| -17 (`6/`) | `surfaces[i].tolerances.lidt` | `mode`, `value`, `unit`, `wavelength_nm`, `pulse_ns` |
| -11 / 2768 | `component.tolerances` | `general_mechanical`, `untoleranced`, `diameter_mm`, `center_thickness_mm` |
| -6 (`4/t`) | `interfaces[i].tolerances` | `cement_wedge_arcmin`, `bond_thickness_mm` |

The `5/` grade number A is not a size: A² is the permitted imperfection area in mm², so A is the
square root of that area. The same holds for the bubble grade in `1/ N × A`. The bubble `count` is
a number of bubbles per part; a catalogue's per-100 cm³ class is a melt property and a different
measure.

### Outline versus aperture (Ø and Ø_e)

A drawing shows two diameters, and Format 1 keeps them apart. `component.outline` is the part
diameter Ø — the outer boundary the shop grinds, with `tolerances.diameter_mm` as its tolerance.
`surfaces[i].aperture` stays the effective aperture Ø_e of that surface: the clear area the beam may
use, which may be smaller than the part and may be obscured, decentred or cut. The tracer reads the
apertures and never the outline, so an outline changes no traced geometry; `validate_component`
only refuses an aperture that reaches past it (`E028`) and warns when a diameter tolerance has no
outline to apply to (`W011`).

### The four traps, closed

1. **Test wavelength.** `conventions.test_wavelength_nm` defaults to 546.07 (the mercury
   e-line). A per-surface `form.test_wavelength_nm` overrides it. A file that omits both is
   interpreted as the ISO default rather than as an unknown. The design wavelength the drawing
   also has to state is a separate field, `conventions.reference_wavelength_nm`, and it has *no*
   default: the wavelength fringes are counted at and the wavelength a design is quoted at are
   routinely different, and guessing one from the other would invent a number.
2. **Power fringes versus radius tolerance.** `3/A` and `±ΔR` are mutually exclusive: the schema
   rejects the pair (`allOf`/`not`), and `SurfaceTolerances::double_counts_radius` plus error
   `E006` catch a document built through the API. A power stated in nm counts exactly as a fringe
   count does: `power_nm` next to `radius_mm` is the same double count.
3. **Fringes versus nanometres.** Each of the three codes A, B and C is stated in one unit, not
   both: `power_fringes` or `power_nm`, never the pair. The schema rejects it (`not`/`required`)
   and `E029` catches a document built through the API, naming the code. Nanometres are the
   preferred unit from ISO 10110-5:2015 on, and a fringe count is admissible only with a stated
   wavelength. One fringe of surface height is half a wavelength, which is what
   `FormTolerances::in_nanometres` converts with against the effective test wavelength.
4. **Datums.** Every `centering` block requires `datum_ref`, and the reference must exist in the
   document's `datums` (`E005`, `E023`). A tilt or decenter without an axis is not a tolerance.

## Diagnostics

`validate_component` / `validate_assembly_with` return `Diagnostic { severity, code, path,
message }`. Errors block loading, warnings do not. Codes are stable: `E001`–`E010` component
structure, `E011`–`E027` assembly structure and placement, `E028`–`E029` component tolerance
conflicts, `W001`–`W012` warnings (redundant frame, unread `replace_with`, unresolved component,
unstated standard, frame disagreement, an untoleranced diameter, a deprecated callout).

The codes added for the ISO 10110 additions:

| Code | Meaning |
|---|---|
| `E028` | A surface aperture reaches past the component's `outline`. Decided exactly for a circle inside a circle, allowing for `aperture.decenter_mm`; any other pair of shapes is compared by bounding boxes. |
| `E029` | One ISO 10110-5 code stated both in fringes and in nm, for example `power_fringes` with `power_nm`. The message names the code (A, B or C). |
| `W011` | `tolerances.diameter_mm` is present but the component states no `outline`, so the tolerance has no nominal value to apply to. |
| `W012` | A `coating_blemish` or `long_scratches` written as a free-text string. That form is deprecated and will be removed; the message gives the `{count, grade_mm}` replacement. |

The placement codes, added with the resolver:

| Code | Meaning |
|---|---|
| `E016` | A relation cycle. Never a fallback to the frame. |
| `E026` | A `gap_mm` that contradicts the cemented interface's `bond_thickness_mm`. The interface owns the gap. |
| `E027` | `axis_coincident` or `concentric` with no authored frame, so the axial coordinate is free and nothing supplies it. |
| `W010` | The relations and the authored frame disagree, in translation past `frame_agreement_tolerance_mm` or in axis direction past `frame_agreement_tolerance_arcsec`. One code, both figures in the message, never fatal. |

`resolve_placements(doc, load)` is the one function that derives frames. It returns
`Resolved { placements, diagnostics }`: `placements` is `None` when any error stopped the
resolution, because half a graph would place parts against the wrong reference, and the
diagnostics come back either way so a warning survives a successful resolve.
`validate_assembly` calls it, and so will the `Row` bridge. The resolver needs the components, so
it takes the same loader closure the address checks use; a component it cannot resolve costs that
instance its placement rather than inventing one.

## Validating

The schemas are JSON Schema 2020-12 and reference each other by `$id`
(`https://taffeta.dev/schema/taffeta.common/1`, `…/taffeta.fabrication/1`). Register all four
files by `$id` before validating a document, for example with Python's `jsonschema` plus
`referencing`, or with any validator that accepts a schema registry.

The Rust side has no schema dependency: it deserializes the same documents, runs the structural
checks above and resolves the placements. The two are kept in step by the shared examples in
`crates/taffeta-io/tests/data/`, which are valid under the schema, parse into the DTOs, and
resolve; a reverse alignment test in `tests/schema_alignment.rs` also requires every property a
schema declares to be exercised by an example or listed as deliberately unexercised.

## Additive Format 1 fields

Optional fields can extend Format 1 without a format bump. Existing files read
unchanged. A strict older reader rejects a new field with an `unknown field`
error or a reference-form error. The schema rejects unknown fields inside
references as well as at the document root.

One exception concerns older builds. Taffeta builds before catalogue scoping
(commit `3511905` and earlier) read references without schema validation. They
ignore an unknown key inside a medium reference. Such a build reads
`{"ref": "BAF2", "catalogue": "SCHOTT"}` as a bare `BAF2` and resolves it
across every loaded catalogue, without a warning. A root-level
`catalogue_order` is still rejected with `unknown field`. Validate against the
schema when an older build has to read a scoped file.

## The bridge into the engine

`taffeta::document` is the only place these documents become traceable geometry:

- `component_rows(&component, &catalogue)` turns one `stack` component into engine `Row`s, and
  returns in `ComponentBuild::materials` the models and aliases it adds. Build the rows against
  `ComponentBuild::catalogue(&catalogue)`, which registers those and leaves the caller's catalogue
  untouched;
- `assembly_system(&assembly, load, &catalogue)` resolves the placements, then builds one
  `SequentialSystem` from the whole assembly, in placement order;
- `component_rows_with_coatings` and `assembly_system_with_coatings` also
  take a `taffeta_coatings::CoatingCatalogue`. All four functions support
  explicit stacks and fallback layers.

The cemented gap becomes the previous part's trailing row thickness and the cement becomes that
row's medium, so the 5 µm of `bond_thickness_mm` appears in exactly one place in the traced chain.
An assembly with no image plane leaves the last row at zero thickness and says so.

`Row` carries a radius, a conic, an even asphere, a mirror flag, one grating, one circular
semi-diameter, one medium and an optional coating. A `Finding` records a
grating vector away from x, orders other than the design order, and any
non-circular or decentered aperture carried by its extent. Version 1 also refuses what a sequential chain cannot represent at all — an absorbing
face, an ideal thin lens, a biconic/freeform base, an instance off the axis, and two instances
that overlap along it — because a surface that passes light when the file says it stops is worse
than an error.

### Media

A bare reference such as `{"ref":"BAF2"}` uses the document's optional
`catalogue_order`, an array such as `["SCHOTT", "crystals"]`. The bridge
first looks for exact spelling across that list, then looks again with
ASCII case folded. Catalogue identifiers also ignore ASCII case. Within
the winning spelling rank, the first listed catalogue wins. The bridge
reports the winner and every other match at that rank. An omitted or empty
order searches all loaded catalogues. The most recent registration wins a
tie in an unrestricted search or within a single catalogue.

For a component inside an assembly, its own `catalogue_order` takes
precedence when present. Otherwise it inherits the assembly order. Cement
references use the assembly order. An explicit reference such as
`{"ref":"BAF2","catalogue":"SCHOTT"}` searches only that catalogue. If it
misses, the bridge uses the fallback if supplied or returns an error naming
the catalogue.

The `.zmx` importer uses the file's `GCAT` list with the same spelling and
collision rules. On a miss in a nonempty `GCAT` list, it searches the
other loaded catalogues and reports a finding if one supplies the glass.
Glass models derived from the file's hints are registered in `document`.

| the document says | the row carries | the finding |
| --- | --- | --- |
| `{"ref": "N-BK7"}`, which the catalogue holds | that entry | none |
| `n_d` and `V_d`, with `n_d > 1` | a normal-line `ModelGlass` fitted at `d`, `C`, `F` and `g`, valid 400–700 nm | `modelled from n_d = 1.5168, V_d = 64.17 (normal-line glass)` |
| `n_d` only | a constant index | `no V_d given, so the index is constant` |
| `n_d ≤ 1`, or a `V_d` no fit accepts | a constant index | the reason, in the same words |
| a name the catalogue lacks and no fallback | nothing | it is an error, as for a glass |

An inline medium is the document overriding the catalogue, so it is modelled from its own numbers
even when a catalogue glass carries the same name. The bridge registers the model in the
`document` catalogue of its working library under a key that carries the declared name *and* the numbers — `N-BK7 (nd=1.6,
vd=50)` — so it can neither replace the catalogue's `N-BK7` for every other component nor merge
with a second melt of one name. `component_rows` returns those materials in
`ComponentBuild::materials`; build the rows against `ComponentBuild::catalogue(&base)` and their
names resolve. `assembly_system` does that for the whole assembly, cements included.

Two components may declare one name with two sets of numbers. Each surface then keeps its own
values and one `MediumConflict` finding names both: a name that means two glasses is a fact about
the file, not something to resolve silently in favour of whichever instance came first.

A cement is a medium like any other, so a cemented interface whose cement the catalogue lacks and
whose fallback is absent is an error naming the row the gap would follow. It is not traced as air:
a joint the file says is cemented is not a joint in air, and nothing in the result would show the
difference. Both example cements — the doublet's interface and the achromat's bond layer — carry
`{"fallback": {"nd": 1.56, "vd": 40}}`, so they load against the shipped `presets()`, which is a
glass catalogue and holds no cement. Those numbers are approximate NOA61 values, for the fallback
only, and each file says so in its `fabrication.notes`.

### Coatings

A named `coating_ref` uses the same lookup and ambiguity reporting rules as
glass, including an optional `catalogue` field. A miss uses the reference's
`fallback.layers` if supplied. Without a fallback, a miss is a build
error unless the reference has `"optional": true`. An optional miss
traces the bare interface and emits `CoatingDropped`. The examples mark
their illustrative coating names optional so they can be traced with the
shipped glass presets alone.

The bridge attaches the resolved stack to the surface and evaluates it at
trace time. A stack entry supplied by a coating catalogue names its layer
materials in the glass library. Explicit layers and fallback layers
accept the full `medium_ref` forms. At an assembly interface,
`replace` attaches the replacement to the first face listed in `between`
and clears the second face.

## What is deliberately not here

- **`kind: "solid"`.** A prism is faces meeting at edges with total internal reflection inside one
  glass body, not a run of surfaces along an axis. Version 1 defines `kind: "stack"` only and the
  schema rejects `"solid"`, so a Porro cannot be written as a stack and traced wrong. The value is
  reserved: adding it later extends the enum instead of breaking every component already written.
- **Booleans on solids.** 2-D apertures only.
- **Solves and pickups.** That is a design document, not a component of record.
- **Units.** Everything is mm and nm; there is no unit field to get wrong.
- **Measured dispersion.** A medium is a catalog name or `nd`/`vd`, and `nd`/`vd` becomes a
  normal-line model glass; a melt's own coefficients belong to the material catalog.
- **Evaluated coating coefficients.** A coating is a name or a stack; evaluation is the tracer's.
