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
does: a tilt in an authored frame beside relations is checked, never obeyed. An instance with a `frame`
and no relations sits exactly where the frame says, tilt included.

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

**The order the light meets the parts.** Without mirrors the parts are met in order along z and
nothing has to be said. With a mirror on the way that is no longer true, so the assembly lists the
surfaces in `light_path`:

```json
"light_path": ["corrector", "primary/0", "secondary/0", "corrector"]
```

An entry is an address, `<instance>/<surface>`; a bare instance id stands for all its surfaces,
first to last. A part the light passes twice is one instance and is listed twice. An assembly with a
mirror before its last part and no `light_path` is refused instead of guessed at.

**Object and image.** What lies in front of the first part and behind the last one belongs to the
assembly:

```json
"object": {"distance_mm": 120.0, "medium": {"ref": "WATER"}},
"image": {"frame": {"decenter_mm": [0, 0, 84.2]}, "geometry": {"type": "conic", "radius_mm": -50}}
```

`object.distance_mm` counts from the object plane to the first vertex the light meets; without it the
object is at infinity. `image.frame` places the image surface like an instance, and `image.geometry`
bends it. A `medium` at either end says that the lens works in water, in immersion oil or against the
inside of an eye; without one that end is in air. Both blocks and all their fields are optional. A
bare component has neither, because the same part can be used at any distance.

**The stop.** `"stop": true` on a surface makes it the aperture stop, with its `aperture` as the stop
size. The loader also reads the older `"meta": {"stop": true}`.

**Tilted and decentered surfaces.** A surface's own `frame` moves that surface alone, measured from
its station on the component axis: a wedge, the faces of a prism, the off-axis section of a
parabola. `to_next_mm` keeps counting along the component axis.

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
`raduis_mm` fails loudly. One object closes with `unevaluatedProperties: false` instead —
`medium.tolerances` — because half of its fields reach it through a `$ref` to the shared
imperfection block, and `additionalProperties` cannot see properties a sibling schema evaluates.
Two hatches are reserved, and the tracer ignores both:

- `meta` on documents, surfaces, instances and interfaces — SKUs, part numbers, inventory keys.
- `fabrication` — edge thickness and finish, chamfer, drawing notes. Tolerances are *not* here: a
  diameter tolerance has exactly one home, in `tolerances`, so an importer and a tolerancing script
  cannot read two different values for the same edge.

Neither can change traced geometry. A tool that needs more gets a sub-schema of `fabrication`
or a key in `meta`; it never forks the format.

One honest limitation: serde cannot apply `deny_unknown_fields` to a tagged enum, so unknown
keys inside `geometry`, `interaction`, `shape` and `datum` are caught by the JSON Schema, not by
`serde_json`. Validate against the schema at the boundary; deserialize afterwards.

## ISO 10110, stored as numbers

Tolerances are structured fields. A drawing exporter formats callouts from them; a tolerancing
engine perturbs from them. No field holds a callout string. Two deprecated forms still load for one
release, so that documents written before the fields were structured keep reading: the free-text
`5/C` and `5/L` allowance, which warns `W012`, and `texture.rq_nm`, which warns `W013`.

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
| -18 (`00/ 01/ 02/`) | `medium.tolerances.blank` | the same imperfection fields, for the raw blank |
| -18 (`10/ 11/ 12/`) | `component.tolerances.assembly_material` | the same imperfection fields, for the finished cemented assembly |
| -18 (§7.4.3–7.4.5) | `medium.tolerances` | `striae_wavefront_class` (the §7.4.3 class table), `striae_directions` (the §7.4.5 test directions) |
| -18 (§8) | `medium.tolerances`, `.blank`, `assembly_material` | `no_requirement` |
| 12123 | `medium.tolerances` | `delta_n`, `delta_vd_pct`, `lot_variation_n`, `lot_variation_vd_pct` |
| -5 (`3/`) | `surfaces[i].tolerances.form` | `power_fringes` / `power_nm`, `irregularity_fringes` / `irregularity_nm`, `rot_sym_fringes` / `rot_sym_nm`, `rms_t_nm`, `rms_i_nm`, `rms_a_nm`, `test_wavelength_nm`, `area` |
| -6 (`4/`) | `surfaces[i].tolerances.centering` | `tilt_arcmin`, `decenter_mm`, `datum_ref` |
| -7 (`5/`) | `surfaces[i].tolerances.imperfections` | `count`, `grade_mm`, `coating_blemish: {count, grade_mm}`, `long_scratches: {count, grade_mm}`, `edge_chips_mm`, `area` |
| -8 | `surfaces[i].tolerances.texture` | `grade` (`P1`–`P4`, `G`), `roughness: {parameter, value_nm, band_per_mm}`, `waviness: {value_nm, band_per_mm}`, `psd: {kind, a, b, band_per_mm}`, `rms_slope_urad: {value, areal, band_per_mm}`, `lay`, and the deprecated `rq_nm` |
| -17 (`6/`) | `surfaces[i].tolerances.lidt` | `mode`, `value`, `unit`, `wavelength_nm`, `pulse_ns` |
| -5 slope | `surfaces[i].tolerances.slope` | `peak`, `rms`, `unit` (`urad`, `mrad`, `arcmin`, `arcsec`), `sampling_length_mm`, `sampling_interval_mm`, `evaluation` (`1d`, `2d`), `area` |
| -14 (`13/`) | `component.tolerances.wavefront`, `assembly.tolerances.wavefront` | `wavelength_nm`, `pass` (`single`, `double`), `power_nm`, `irregularity_nm`, `rot_sym_nm`, `rms_t_nm`, `rms_i_nm`, `rms_a_nm`, `area`, `object_point`, `image_point`, `target_zernike_nm` |
| -9 (requirement) | `surfaces[i].coating_spec` | `function`, `requirements: {quantity, limit, value_pct, band_nm, aoi_deg, polarization}`, `area`, `imperfections` |
| -1, -5, -7, -14 (test areas) | `form.area`, `imperfections.area`, `slope.area`, `wavefront.area`, `coating_spec.area` | `shape` with `decenter_mm`, or `subaperture_diameter_mm` with `all_subapertures` |
| -11 / 2768 | `component.tolerances` | `general_mechanical`, `untoleranced`, `diameter_mm`, `center_thickness_mm`, `assembly_material` |
| -6 (`4/t`) | `interfaces[i].tolerances` | `cement_wedge_arcmin`, `bond_thickness_mm` |
| none (assembly) | `instances[i].tolerances`, `groups[i].tolerances` | `centering: {tilt_arcmin, decenter_mm, datum_ref}`, `axial_mm`, `roll_arcmin`, `pivot_mm`; see [Assembly tolerances](#assembly-tolerances) |
| -1, -9 (edge) | `fabrication.edge` | `thickness_mm`, `texture` (`ground`, `fine_ground`, `polished`), `blackened`, `protective_treatment` |
| -1 (chamfer) | `fabrication.chamfer`, `surfaces[i].fabrication.chamfer` | `face_width_mm` or `face_width_range_mm`, `angle_deg`, `protective` |

The `5/` grade number A is not a size: A² is the permitted imperfection area in mm², so A is the
square root of that area. The same holds for the bubble grade in `1/ N × A`. The bubble `count` is
a number of bubbles per part; a catalogue's per-100 cm³ class is a melt property and a different
measure.

### Material scopes (ISO 10110-18)

Part 18 states the same three codes at three scopes, and Format 1 keeps them apart instead of one
`scope` field, because a drawing routinely states two of them at once:

- `medium.tolerances` — the **finished part**, codes `0/ 1/ 2/`. Its imperfection fields are
  flattened into the block, so the JSON keys are where they have always been and a document
  written before Part 18 support still reads.
- `medium.tolerances.blank` — the **raw blank**, codes `00/ 01/ 02/`, with the same imperfection
  fields. The blank is ground into the part, so the two scopes are two statements and neither
  overrides the other: a bubble the blank may carry may be ground away.
- `component.tolerances.assembly_material` — the **finished cemented assembly**, codes
  `10/ 11/ 12/`. It sits on the component because the codes describe the joint as a whole. An
  **assembly** document (`taffeta.assembly/1`) does not get this field: its material scope is
  deferred, so the material a multi-part assembly is made of is stated per component for now.

Index and dispersion tolerances (`delta_n`, `delta_vd_pct`) and the delivery-lot variation
(`lot_variation_n`, `lot_variation_vd_pct`) belong to one melt, not to a scope, so they stay at the
top of `medium.tolerances` and appear in neither `blank` nor `assembly_material`.

**Striae, one requirement two ways.** `striae_class` is the density class; `striae_wavefront_class`
is the wavefront-deviation class, whose table is ISO 10110-18 §7.4.3. Format 1 stores the class
number and never the table's limits, because the table belongs to the standard. Stating both is one
requirement stated twice, so it is error `E030`. `striae_directions` gives the directions in the
component frame along which the requirement is tested (§7.4.5): `x` and `y` across the aperture,
`z` along the optical axis.

**"No requirement" is a statement.** `no_requirement` lists the codes the drawing explicitly
exempts (`stress_birefringence`, `bubbles`, `inhomogeneity`, `striae`), which differs from leaving a
field absent: absent says nothing, the list says the shop need not meet the code. Listing a code
that also carries a value is error `E031`, and the schema states that rule too, so both the JSON
Schema and the loader reject it. A `striae` exemption covers the class, the wavefront class and the
directions together, because they state one requirement.

### Surface texture (ISO 10110-8)

A `grade` is a callout on its own — `P1`–`P4` for a polished surface, `G` for a matt one — and both
may be present: `G` with a `roughness` is how a ground surface with a stated limit is drawn. The
numeric blocks are:

- `roughness` — `{parameter, value_nm, band_per_mm}`, with `parameter` one of `Rq`, `Ra`, `Sq` or
  `Sa`. The band is optional and recommended: two roughness values taken over different bands are
  not comparable, so a figure without a band is one a shop cannot check.
- `waviness` — the rms waviness `{value_nm, band_per_mm}`, the mid-spatial-frequency counterpart.
- `psd` — the limit `PSD(f) < a / f^b` over `band_per_mm`, with `f` in 1/mm and `kind` `line` or
  `area`. The PSD is in nm²·mm for a line profile and nm²·mm² for an area, so the unit of `a`
  follows from the kind and `b` — the PSD's unit times `(1/mm)^b`, that is nm²·mm^(1−b) for a line
  and nm²·mm^(2−b) for an area.
- `rms_slope_urad` — `{value, areal, band_per_mm}` in µrad, where `areal: true` means the areal
  SΔq and `false` or absent means the profile Rdq.
- `lay` — the direction of the tool marks, using the ISO 1302 symbols Part 8 reuses: `parallel`,
  `perpendicular`, `crossed`, `multidirectional`, `circular`, `radial`, `particulate`.

Every `band_per_mm` is `0 ≤ f_min < f_max`; a band that is not is error `E032`. The schema can only
say that both limits are non-negative — JSON Schema cannot compare two array items — so the order
is the loader's check.

`rq_nm` is the deprecated alias of `roughness: {parameter: "Rq", value_nm}` with no band. It still
reads, it warns `W013` (it states no band, so nothing can be checked against it), and it is error
`E033` next to a `roughness` block, which states the one limit twice.
`Texture::roughness_rq_nm()` returns the Rq figure from either form, so a caller need not know which
one the document uses; a stated `Ra`, `Sq` or `Sa` is a different quantity and is not returned.

### Edges and chamfers (ISO 10110-1 and -9)

`fabrication.edge` carries the cylindrical surface: the finish (`texture`: `ground`, `fine_ground`
or `polished`), `blackened`, and a free-text `protective_treatment`. The last one is a fabrication
note rather than a tolerance — a shop writes "edge lacquer" — which is why a string is the right
type there and nowhere else in the tolerance blocks.

`fabrication.chamfer` states its width one way or the other: `face_width_mm` for a plain chamfer, or
`face_width_range_mm: [min, max]` for the range a protective chamfer is drawn with (`0.2`–`0.5`, for
example), plus `protective` to mark it as that chamfer. Exactly one of the two widths belongs; both
or neither is error `E034`, and a range that is not `0 ≤ min ≤ max`, or a negative width, is error
`E035`. In Rust `face_width_mm` is `Option<f64>`, because a width that may be absent has to be
representable without a sentinel: `Chamfer::width_mm()` returns the stated width or the low end of
the range, and `Chamfer::states_one_width()` is the rule above.

There is no new field for a **chamfer per edge**: `fabrication` already exists on the component and
on each surface, so a specific edge's chamfer is that surface's `fabrication.chamfer`, and the
component-level one is the general callout.

### Test areas (ISO 10110-1 §5.6, -5 §5.2.6 and §5.2.7, -7, -14 §5.3 and §5.4)

A tolerance holds over the surface's clear aperture Ø_e unless the drawing says otherwise, and those
"unless" cases are common: "figure in any 10 mm subaperture", "wavefront over Ø 20", a coating that
stops 3 mm short of the edge. `area` is that statement, one shared definition used by `form`,
`imperfections`, `slope`, `wavefront` and `coating_spec`, and it is exactly one of two forms:

```json
{"shape": {"type": "circle", "radius_mm": 10.0}, "decenter_mm": [-1.0, 0.0]}
{"subaperture_diameter_mm": 10.0, "all_subapertures": true}
```

- The **shape** form is an explicit region in surface-local x/y, and `decenter_mm` moves it. A
  D-cut lens uses it to keep the figure callout clear of the flat.
- The **subaperture** form is a circular patch of `subaperture_diameter_mm`. With
  `all_subapertures: true` the tolerance holds in *every* patch of that size inside Ø_e — the
  "any 10 mm" of a shop drawing; false or absent means one patch, centred on the axis unless
  `decenter_mm` moves it. `all_subapertures` belongs to this form only.

In Rust both forms are fields of one `TestArea` struct rather than variants of an untagged enum, so
the loader can *report* a document that states both or neither instead of serde failing with no
code: error `E036` is that report, and `TestArea::states_one_form()` is the rule. The struct keeps
`deny_unknown_fields`, so a misspelled `decenter_mm` is still an error at the API edge; the schema
states the same rule with a `oneOf`, so a mixed area never validates either. `TestArea::subaperture()`
hands a caller `(diameter, centre)` whichever form the document used.

A region that reaches past the surface's aperture is **warning** `W014`, not an error: a shop may
deliberately test a larger area (a full-part interferogram, a coupon), and the tolerance then has no
aperture to hold it. The comparison reuses the bounding-box helpers that `E028` uses for an aperture
against the outline — a circle inside a circle exactly, anything else by bounding box — and it
allows for the aperture's own `decenter_mm`.

### Slope tolerances (ISO 10110-5)

`tolerances.slope` bounds the gradient of the figure rather than the figure itself, which is why it
is a callout beside `3/` and not another way of writing it:

```json
{"peak": 25.0, "rms": 5.0, "unit": "urad", "sampling_length_mm": 1.0,
 "sampling_interval_mm": 0.1, "evaluation": "2d", "area": {"subaperture_diameter_mm": 8.0}}
```

At least one of `peak` and `rms` is stated, each greater than zero (`E037`); `sampling_length_mm` is
required and the interval, when given, is positive and shorter than it (`E038`). `unit` is one of
`urad`, `mrad`, `arcmin` and `arcsec`, and `SlopeTolerances::in_microradians()` returns both values in
µrad whatever the drawing states, so an analysis never compares a slope in arcseconds with one in
radians by accident. `evaluation` is `1d` (a profile scan, the default and the 2015 edition's form)
or `2d` (the circular subpupils the 2026 edition adds).

### Wavefront deformation, code `13/` (ISO 10110-14:2018)

Windows, doublets and assemblies are usually specified by the wavefront they deliver, not by the
figure of each face, and that is `tolerances.wavefront`: on a component
(`component.tolerances.wavefront`) and on an assembly (`assembly.tolerances.wavefront`, the only
property of the assembly's `tolerances` block for now).

**The values are wavefront, not surface height.** One reflection doubles the surface error it sees,
so 100 nm of surface irregularity is 200 nm of wavefront. `form` is where the surface figure belongs
and this block is where the wave that leaves the part belongs; a document that mixes them is wrong by
a factor of two for a mirror.

- `wavelength_nm` is the test wavelength, and at least one of `power_nm` (A), `irregularity_nm` (B),
  `rot_sym_nm` (C), `rms_t_nm`, `rms_i_nm` and `rms_a_nm` must be stated (`E039`).
- `pass` is `single` (default) or `double`. A shop routinely tests a mirror in autocollimation, so
  the drawing has to say which pass its number is for. Format 1 stores the specified value and never
  converts: `pass` is a statement about the number, not a factor applied to it.
- `area` is a test area; `object_point` is exactly one of `{"at_infinity": {"field_angle_deg": [x, y]}}`
  for a collimated input and `{"position_mm": [x, y, z]}` for a finite one, in the component or
  assembly frame; `image_point: {"position_mm": [x, y, z]}` is the point it is evaluated at.
- `target_zernike_nm: [{noll, coefficient_nm}]` is the design's own residual, in nm of wavefront,
  which a measurement subtracts before the limits are compared. Noll indices count from 1 and each
  term appears once (`E040`); `uniqueItems` cannot say that — it compares whole objects — so the
  loader is what checks it.

### Coating requirement (ISO 10110-9:2016)

`coating` names the design stack. `surfaces[i].coating_spec` is what the drawing *requires* of it:

```json
{"function": "antireflection",
 "requirements": [
   {"quantity": "R", "limit": "max", "value_pct": 0.5, "band_nm": [450.0, 650.0],
    "aoi_deg": 0.0, "polarization": "average"},
   {"quantity": "R", "limit": "average_max", "value_pct": 0.25, "band_nm": [450.0, 650.0]}],
 "area": {"shape": {"type": "circle", "radius_mm": 12.0}},
 "imperfections": {"count": 4, "grade_mm": 0.1}}
```

`quantity` is `R`, `T` or `A`; `limit` is `max`, `min`, `average_max` or `average_min`; `value_pct`
is a percentage from 0 to 100; `band_nm` is `0 < min ≤ max` in nm, equal ends meaning a single line;
`aoi_deg` is the angle of incidence in degrees from 0 up to but not including 90, default 0; and
`polarization` is `s`, `p` or `average` (default `average`). A requirement outside those ranges is
`E041`, and a `coating_spec` with no requirement at all is `E042`: a coating named with no number
says nothing a shop can hold. `imperfections` is the *same* `Imperfections` type the surface uses,
because Part 9 §6 refers to Part 7 rather than restating it. A requirement on an **absorbing** face
is warning `W015`: nothing evaluates a stack there, so the requirement has nothing to hold.

No code evaluates a stack against these requirements in version 1. The coating LUT is where that
check goes: it can compute R, T and A over a band at an angle for a named stack, and comparing those
numbers with `requirements` is exactly the missing step.

### Deferred ISO 10110 fields

- **Catalogue tolerance steps.** A drawing may quote a manufacturer's tolerance step or class for
  `n_d` and `V_d` instead of a signed delta. The step tables are manufacturer-specific and not part
  of Part 18, so Format 1 stores the signed delta and the delivery-lot variation only.
- **The homogeneity focus term.** Its exact meaning needs the standard's text, so it is not
  modelled rather than guessed at. `inhomogeneity_class` stays the class number.
- **The assembly-document material scope.** `taffeta.assembly/1` has no `assembly_material` field in
  version 1; the codes `10/ 11/ 12/` are stated on the cemented component itself.
- **Part 5's rare forms.** The Zernike residual form (a simple mid-spatial-frequency spec), the
  Zernike coefficient table for surface figure, local curvature, and permission for a trimmed PV
  (`PVr`, `PV%`) are all deferred: each needs the standard's own tables or a trimming rule, and none
  of them is what a shop writes on a first drawing. Note the difference from
  `wavefront.target_zernike_nm`, which is Part 14's *target* aberration list in nm of wavefront and
  is in version 1; Part 5's forms specify the surface.
- **Separate X and Y slope for cylinders (`AX:AY`).** `slope` is one pair of values over one area.
  A cylinder that may deviate differently along its two meridians needs the pair split, which is a
  new shape of field rather than a new value, so it waits for Part 5's full text.
- **Part 7's rare forms.** The visibility method, scratch-and-dig notation, the maximum-width
  notation, concentration rules and test-method suffixes are deferred. Version 1 stores the count
  and the grade, which is what `5/ N × A` states.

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
   For A, `taffeta::tolerance` reads that height as a parabola's over the test diameter D and
   changes the curvature by Δc = 8·ΔPV/D². This is Taffeta's convention, not a quotation of
   ISO 10110-5. On a steep surface it changes the axial sag by more than the stated height:
   0.75 % at R = 100 mm, D = 20 mm, and 11 % at R = 16.4 mm, D = 12 mm.
4. **Datums.** Every `centering` block requires `datum_ref`, and the reference must exist in the
   document's `datums` (`E005`, `E023`). A tilt or decenter without an axis is not a tolerance.

## Assembly tolerances

A surface's tolerances say how a part is made. The fields here say how finished parts sit in the
assembly. `example-mounted-pair.assembly.json` uses all of them.

```json
"datums": {"M": {"kind": "mechanical_axis"}},
"instances": [
  {"id": "L1", "component": {"path": "l1.component.json"}, "frame": {"decenter_mm": [0, 0, 0]},
   "tolerances": {
     "centering": {"tilt_arcmin": 1.0, "decenter_mm": 0.02, "datum_ref": "M"},
     "pivot_mm": 3.5}},
  {"id": "L2", "component": {"path": "l2.component.json"},
   "relations": [{"kind": "face_contact", "to": "L1/1", "self_face": 0, "gap_mm": 7.5}],
   "tolerances": {"axial_mm": {"plus": 0.03, "minus": -0.03}, "roll_arcmin": 30.0}}
],
"groups": [
  {"id": "cell", "members": ["L1", "L2"], "frame": {"decenter_mm": [0, 0, 8]},
   "tolerances": {"centering": {"tilt_arcmin": 2.0, "decenter_mm": 0.05, "datum_ref": "M"}}}
]
```

**One part.** An instance moves as a rigid body, with all its surfaces. A part the light passes twice
is one instance, so it moves once, for both passes.

| Field | Error | Limit |
|---|---|---|
| `centering.tilt_arcmin` | lean of the part's axis, about the datum point | total angle, in any direction |
| `centering.decenter_mm` | shift across the axis | total distance, in any direction |
| `axial_mm` | shift along the axis | `plus` and `minus` |
| `roll_arcmin` | turn about the axis, about the datum point | ± the value |

The **datum point** is the origin of the instance's frame, which is the vertex of its first surface.
`pivot_mm` moves it along the part's axis, for example to the seat of the lens. The axes of the errors
are those of the instance's frame. `datum_ref` names an entry of the assembly's `datums`. All kinds
except `surface_axis` stand for the nominal axis of the part or group; an assembly has no surface of
its own, so `surface_axis` gives a finding.

**Groups.** `groups[]` lists parts that move together: a cell, or a whole barrel. `members` are
instances or groups stated earlier in the list, so groups can be nested. A part or group belongs to at
most one group. A group's `frame` gives its datum point and axes, in the root frame of the assembly.
Without a `frame` the group uses the datum frame of its first member. Parts that are cemented together
belong to the same group (`E050`). A group moves no part of the nominal system: the frame is only the
datum of its errors.

**Order.** The error of one body is, in the axes of its datum and with the rightmost factor first,

```text
E = slide · decenter · tilt about the moved datum point · roll
```

For a part in nested groups the errors combine as `E_barrel · E_cell · E_part`. The part's own error is
measured inside its cell, and the cell's error carries it along. Errors of surfaces and thicknesses come
first: a part moves with the shape it was made with, from the place the thicknesses in front of it give.

**Axial errors and air gaps.** The nominal placement decides what `axial_mm` means:

- A part placed by `face_contact` stands on another part. Its `axial_mm` **is the tolerance of that air
  gap**, and a positive error makes the gap larger. The parts that stand on it by `face_contact` move
  with it, and so on down the chain. Their own gaps keep their lengths.
- A part with its own `frame`, or placed by another relation, stands by itself. Its `axial_mm` is an
  error along its own axis, positive towards the root's +z. Parts behind it stay, unless they stand on
  it. The gaps on both sides take up the change.

There is no second field for an air gap, so no gap is counted twice. Only `axial_mm` is passed on to
the parts behind. A tilt, decenter or roll moves the part itself and what is cemented to it. An error of
`to_next_mm` belongs to the glass of a part and still moves every surface behind it.
The object and the image stay where they are.

**Cemented joints.** Parts joined by `cemented` or `optical_contact` are one solid. The part that does
not stand on another member carries the solid: its mounting tolerances move all of it.

- `cement_wedge_arcmin` is the lean of the second part against the first, about the vertex of its
  cemented face. Everything that hangs behind the joint leans with it. The cement becomes a thin prism.
- `bond_thickness_mm` in the joint's tolerances is the error of the bond, and the only error of that gap.
- A `centering` on the carried part is measured against the carrier. Its tilt is the same error as the
  wedge, so with a stated wedge only the wedge counts. Its `axial_mm` is never used; state the bond.
- The wedge is an error of assembly. The `centering` of a cemented face is an error of the part. Both
  are used as they are stated. Do not state a wedge in both.

`taffeta::tolerance` samples these fields. A tilt, a decenter and a wedge are drawn like the tilt of a
surface: uniform over a disc with the limit as its radius. An axial error and a bond error are drawn
like a thickness: a normal distribution cut off at the limits, which are two standard deviations from
the centre. The roll has the same default. All of these can be changed. `MountingErrors::Reported`
turns every field of this section into a finding.

## Operating points

`scenarios[]` lists named operating points of an assembly: which parts are pumped, and how hard. They
are not hardware. An assembly is passive until a scenario is chosen, and a part that a scenario does not
list is passive in it. `example-amplifier.assembly.json` uses most of the fields; its numbers are examples.

```json
"scenarios": [
  {"id": "full_power", "pumped": [
    {"instance": "rod",
     "gain": {"type": "small_signal", "peak_per_mm": 0.06,
              "pump": {"across": {"type": "super_gaussian", "radius_mm": 1.5, "order": 4},
                       "absorption": {"per_mm": 0.08, "direction": [0, 0, 1]}}},
     "saturation": {"fluence_j_per_mm2": 0.02,
                    "corner_mm": [-3, -3, 0], "cell_mm": [0.25, 0.25, 5], "counts": [24, 24, 5]}}]}
]
```

Lengths are in the frame of the instance: `z` runs along the part and the origin is the vertex of its
first surface. So the pump moves and turns with the part.

| `gain.type` | the gain of one pass |
| --- | --- |
| `per_pass` | `factor`, whatever the length |
| `small_signal` | `exp` of `peak_per_mm` times the integral of the pump along the light |
| `spectral` | the same from cross sections and the ions in the upper and the lower level, at the wavelength of the light |

- `pump` is `across` times `absorption`, or a `grid`. Omitted means one everywhere. A `super_gaussian` is
  `exp(-(r/radius)^order)`, so its radius is the `1/e` radius. `absorption` follows Beer and Lambert's law
  from the point `entrance_mm`, and it is not cut off in front of that point.
- `host_loss_per_mm` is the absorption of the host. Omitted means what the medium's own extinction
  coefficient gives. It acts only in pumped parts. Elsewhere the glass absorbs only when bulk absorption is
  switched on, and then with its own coefficient.
- `cross_sections` needs a `source`. Give both columns, or one of them and `mccumber`. A wavelength outside
  the list is an error, not zero.
- `saturation` makes strong light use up the gain. The part then needs a whole pulse
  (`taffeta_seq::amplify`); a trace of single rays refuses it. The box should be the pumped part.

`taffeta::scenario::scenarios(&assembly)` reads the block, and `assembly_gain(&assembly, &build, &resolved,
"full_power")` puts one scenario into the sequential system. A pumped instance needs one medium inside.

## Diagnostics

`validate_component` / `validate_assembly_with` return `Diagnostic { severity, code, path,
message }`. Errors block loading, warnings do not. Codes are stable: `E001`–`E010` component
structure, `E011`–`E027` assembly structure and placement, `E028`–`E042` component tolerance,
test-area, slope, wavefront and coating conflicts, `E043`–`E047` light path, surface numbers, object and image, `E048`–`E050` groups and mounting numbers, `E051`–`E052` operating points, `W001`–`W015` warnings (redundant frame, unread
`replace_with`, unresolved component, unstated standard, frame disagreement, an untoleranced
diameter, two deprecated forms, a test area past the aperture, a requirement on an absorbing face).

The codes added for the ISO 10110 additions:

| Code | Meaning |
|---|---|
| `E028` | A surface aperture reaches past the component's `outline`. Decided exactly for a circle inside a circle, allowing for `aperture.decenter_mm`; any other pair of shapes is compared by bounding boxes. |
| `E029` | One ISO 10110-5 code stated both in fringes and in nm, for example `power_fringes` with `power_nm`. The message names the code (A, B or C). |
| `W011` | `tolerances.diameter_mm` is present but the component states no `outline`, so the tolerance has no nominal value to apply to. |
| `W012` | A `coating_blemish` or `long_scratches` written as a free-text string. That form is deprecated and will be removed; the message gives the `{count, grade_mm}` replacement. |

The codes added for Part 18 material scopes, Part 8 texture and Part 1/-9 fabrication:

| Code | Meaning |
|---|---|
| `E030` | One striae requirement stated by both methods: `striae_class` and `striae_wavefront_class`. ISO 10110-18 gives one requirement two ways of saying it, so the pair is a contradiction rather than two limits. Reported at the block: `medium.tolerances`, `medium.tolerances.blank` or `tolerances.assembly_material`. |
| `E031` | A code in `no_requirement` that the same block also gives a value. §8's statement says the code need not be met, so it cannot also carry a limit. The message names the code, and the schema states the same rule. |
| `E032` | A spatial-frequency band that is not `0 ≤ f_min < f_max`, in `roughness`, `waviness`, `psd` or `rms_slope_urad`. |
| `E033` | `texture.rq_nm` together with a `texture.roughness` block: the deprecated alias and the block state the same roughness. |
| `E034` | A chamfer with both widths (`face_width_mm` and `face_width_range_mm`) or with neither. Also in the schema, as a `oneOf`. |
| `E035` | A chamfer width that is not one: a negative `face_width_mm`, or a `face_width_range_mm` that is not `0 ≤ min ≤ max`. |
| `W013` | `texture.rq_nm` is used. It is the deprecated alias of the roughness block, and it states no band, so no measurement can be checked against it. |

The codes added for test areas, slope, wavefront and the coating requirement:

| Code | Meaning |
|---|---|
| `E036` | A `test_area` that states both forms or neither, or a `shape` form that also carries `all_subapertures`. Exactly one form belongs, and the schema says so with a `oneOf`; this is the report for a document built through the API. |
| `E037` | A slope tolerance with neither `peak` nor `rms`, or one of them not greater than zero. |
| `E038` | A slope sampling geometry that is not one: `sampling_length_mm` not greater than zero, or `sampling_interval_mm` not in `(0, sampling_length_mm)`. |
| `E039` | A wavefront block with no value: none of `power_nm`, `irregularity_nm`, `rot_sym_nm`, `rms_t_nm`, `rms_i_nm`, `rms_a_nm`. The wavelength and the test geometry say how it was measured, not how large it may be. |
| `E040` | A `target_zernike_nm` term with a Noll index below 1, or a repeated index. `uniqueItems` compares whole objects, so the repeated index is the loader's check. |
| `E041` | A coating requirement outside its ranges: `value_pct` not in `[0, 100]`, a `band_nm` that is not `0 < min ≤ max`, or `aoi_deg` not in `[0, 90)`. |
| `E042` | A `coating_spec` with an empty `requirements`: a coating named with no limit says nothing a shop can hold. The schema requires at least one item. |
| `W014` | A test area that reaches beyond the surface's clear aperture. A shop may deliberately test a larger area, so this is a warning; the comparison is the `E028` bounding-box rule and it allows for the aperture's decenter. |
| `W015` | A `coating_spec` on a surface whose `interaction` is `absorbing`. Nothing evaluates a stack at a face that ends the ray, so the requirement has nothing to hold. |

The codes added for light paths, tilted surfaces and the newer shapes:

| Code | Meaning |
|---|---|
| `E043` | A `light_path` entry that is not an address, or names an instance the assembly does not have. A surface the component does not have is `E024`, as for any other address. |
| `E044` | Numbers a surface cannot be built from: a normalization radius that is not positive, a Noll index below 1, a cone with no slope, a negative roof slope, an ideal lens with no focal length, a grating with no period, or a value that is not finite in `frame` or `gradient_after`. |
| `E045` | `gradient_after` without `medium_after`. The medium gives the index at the vertex, and the gradient only the departure from it. |

The codes added for the object, the image and central stops:

| Code | Meaning |
|---|---|
| `E046` | An `object.distance_mm` or `image.frame` that is not finite, or an image `geometry` or `aperture` without the `frame` that places it. |
| `E047` | An `aperture` with neither an `outer` boundary nor an obscuration. |

The codes added for groups and mounting:

| Code | Meaning |
|---|---|
| `E048` | A group that is not one: no name, a name that is taken, no members, a member that does not exist or is stated later, or a member of two groups. |
| `E049` | A number that cannot be a group's frame or tolerance, or a part's `roll_arcmin` or `pivot_mm`: not finite, a negative limit, or a band with its ends the wrong way round. |
| `E050` | A cemented or contacted joint with one part inside a group and the other outside it. The group would tear the joint apart. |

The codes added for operating points:

| Code | Meaning |
|---|---|
| `E051` | A scenario without a name of its own, or one that pumps something that is not an instance, or an instance twice. |
| `E052` | Numbers no gain can be built from: a negative factor or loss, a pump radius that is not positive, an order below 1, a grid whose values do not fit its cells, cross sections that do not fit their wavelengths, or a `saturation` on a constant factor. |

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
An assembly whose `image` has no `frame` leaves the last row at zero thickness and says so.

The rows carry every shape, ideal lens, grating, diffractive lens and gradient the format has, with
the stated numbers, and circles, rings, rectangles, ellipses and polygons as clear apertures, decentered or
not. An aperture without `outer` and with one obscuration is a central stop on its own. A `Finding` records orders other than the design order, and an aperture of any other shape.

| `geometry.type` | the shape |
| --- | --- |
| `plane`, `conic`, `asphere` | the usual surfaces of revolution |
| `biconic`, `toroidal`, `acylindrical_roof` | two different sections in x and y: cylinders, toric lenses, Powell lenses |
| `xy_polynomial`, `zernike`, `forbes_qcon`, `forbes_qbfs` | freeforms and orthogonal aspheres on a conic |
| `zernike_departure` | Zernike terms on any other shape, with their own centre |
| `axicon` | a cone, with a sharp or a rounded tip |
| `fresnel` | facets with the slope of a smooth profile, on a flat or curved substrate |

Three limits remain. A Fresnel surface has the slope of its facets but not their height, so the
shadowing at the steps is not traced. A gradient medium with a mirror or an inert plane inside it
is refused unless the profile is purely radial and the surface sits straight on the axis. An
absorbing face is refused, as are two parts that overlap along the axis of a straight stack,
because a surface that passes light when the file says it stops is worse than an error.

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
