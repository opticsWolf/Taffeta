# Task: Format 1 additions for ISO 10110, step T7a P1

Task `task_3e288f049cbd`, first message 2026-12-13. Exported from the Orca inbox.

## worker_done: T7a P1 done: outline, reference wavelength, nm form, untoleranced, structured imperfections; all checks clean

2026-12-13T16:00:29Z · from `term_cb7d01a2-6152-451f-878b-d127d7dd9e3a` to `run:run_50cc0fa66d3a`

T7a P1 (ISO 10110 additions to Format 1) is implemented, verified and left uncommitted in the working tree. Nothing else was touched, no format version bump, and every existing example still loads with the same result.

WHAT WAS ADDED, AND WHERE

1. Nominal part outline.
   Schema: `component.properties.outline` and a new `$defs.outline` (object, `additionalProperties: false`, required `shape` -> the existing `$defs.shape`), in `taffeta.component-1.schema.json`.
   Rust: `OutlineSpec { shape: ShapeSpec }` and `ComponentDocument.outline: Option<OutlineSpec>` in `document/component.rs`.
   `tolerances.diameter_mm` is documented in both places as applying to this outline; the tracer never reads the outline.
   Validation: `E028` when a surface's `aperture.outer` reaches past the outline - exact for a circle inside a circle (allows for `aperture.decenter_mm`), bounding boxes for every other pair of shapes. `W011` when `diameter_mm` is present but `outline` is absent.
   Examples: `example-l1.component.json` and `example-achromat.component.json` now carry an outline (circle r = 12.7, flush with their apertures).

2. Reference wavelength.
   Schema: `conventions.reference_wavelength_nm` (number, `exclusiveMinimum: 0`, no default) in `taffeta.common-1.schema.json`.
   Rust: `Conventions.reference_wavelength_nm: Option<f64>`, documented as the ISO 10110-1:2019 design wavelength, distinct from the fringe test wavelength.
   Example: the achromat carries 587.6 nm next to its 546.07 nm test wavelength.

3. Surface form in nanometres.
   Schema: `form.power_nm`, `form.irregularity_nm`, `form.rot_sym_nm`, plus three `not`/`required` pairs in `form.allOf` so one code cannot be stated in both units; `surface_tolerances.allOf` gained two more `if`/`then` clauses so `power_nm` next to `radius_mm` is rejected exactly as `power_fringes` is.
   Rust: the three `Option<f64>` fields on `FormTolerances`, `FormTolerances::in_nanometres(test_wavelength_nm) -> FormInNanometres { power_nm, irregularity_nm, rot_sym_nm }` (fringe count x lambda/2, a field already in nm returned as written), `SurfaceTolerances::double_counts_radius` now covers `power_nm`, and `E006`'s message says "in fringes or in nm".
   Validation: `E029`, naming code A, B or C, when both units are present.
   Example: `example-dcut-lens.component.json` uses all three nm fields; the fringe examples (achromat, l1, l2, mirror) are unchanged.

4. Untoleranced values.
   Schema: `component_tolerances.untoleranced`, enum `["ISO 10110-11"]`.
   Rust: `UntolerancedStandard` (one serde-renamed variant, `Iso10110Part11`) and `ComponentTolerances.untoleranced: Option<UntolerancedStandard>`, in `document/tolerances.rs`.
   Example: the achromat states it.

5. Structured imperfections.
   Schema: `imperfections.coating_blemish` and `imperfections.long_scratches` are now `oneOf: [$defs/imperfection_allowance {count, grade_mm}, string]` with the object branch first.
   Rust: `ImperfectionAllowance` (untagged: `Graded { count, grade_mm }` or `Legacy(String)`), used for both fields.
   Validation: `W012` for the string form, naming the field and pointing at the structured replacement.
   Examples: the achromat uses a structured `coating_blemish`, the primary mirror a structured `long_scratches`; the new test `a_free_text_imperfection_allowance_is_a_deprecation_warning` loads the old string form and asserts `W012`.

6. Docstring corrections: the `5/` imperfection grade, the `1/` bubble grade (A squared is the permitted area in mm2, so A is its square root in mm - not a size or diameter), the bubble `count` (per part; a catalogue's per-100 cm3 class is a different measure) and `texture.rq_nm` ("RMS roughness Rq in nm", field not renamed), in both the Rust doc comments and the schema descriptions.

7. `docs/format-1.md`: note that Parts 2, 3 and 4 were merged into ISO 10110-18:2018 with codes `0/ 1/ 2/` kept; new table rows for the outline, the reference wavelength, the nm form fields, `untoleranced` and the structured imperfections; a new "Outline versus aperture" section; the nm-versus-fringes rule added as a fourth trap (heading retitled "The four traps, closed"); `E028`, `E029`, `W011`, `W012` added to the diagnostics text. `crates/taffeta-py/CHANGELOG.md` was left alone because it does not cover taffeta-io format changes.

NEW DIAGNOSTIC CODES
E028 aperture beyond outline (error, path `surfaces[i].aperture.outer`).
E029 one ISO 10110-5 code in both fringes and nm (error, path `surfaces[i].tolerances.form`, message names A/B/C).
W011 diameter tolerance without an outline (warning, `tolerances.diameter_mm`).
W012 free-text `coating_blemish` / `long_scratches` (warning, deprecated, removed next release).

VERIFICATION (repository root)
cargo fmt --all -- --check: clean.
cargo test --workspace: 1007 passed, 0 failed, 55 ignored (baseline before the change was 998 passed, 0 failed, 55 ignored, so 9 tests were added: 3 in `document/tolerances.rs`, 6 in `document/validate.rs`; the one pre-existing unit test that this task deliberately extends is the double-count test).
cargo clippy --workspace --all-targets -- -D warnings: 0 warnings.
RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps: clean.
cargo check -p taffeta-py: ok.
Example validation: Python jsonschema 4.26.0 with referencing is installed, so I registered all four schemas by `$id` and validated each of the 8 `tests/data/*.json` files the way `docs/format-1.md` describes - all 8 pass. I also checked the negative cases there: both units for a code, `power_nm` next to `radius_mm`, a partial `{count}` allowance, an extra key inside the allowance, a bad `untoleranced` value, an outline with a wrong member and a zero reference wavelength are all rejected, while the legacy string form and the structured form both validate.

FILES CHANGED (git diff --stat, 13 files, 766 insertions, 42 deletions)
 crates/taffeta-io/schemas/taffeta.common-1.schema.json        | 114 +++++-
 crates/taffeta-io/schemas/taffeta.component-1.schema.json     |  16 ++
 crates/taffeta-io/src/document/common.rs                      |  20 +-
 crates/taffeta-io/src/document/component.rs                   |  22 ++
 crates/taffeta-io/src/document/mod.rs                         |   3 +-
 crates/taffeta-io/src/document/tolerances.rs                  | 182 ++++++++--
 crates/taffeta-io/src/document/validate.rs                    | 340 +++++++++++++++++-
 crates/taffeta-io/tests/data/example-achromat.component.json  |   4 +-
 crates/taffeta-io/tests/data/example-dcut-lens.component.json |   5 +-
 crates/taffeta-io/tests/data/example-l1.component.json        |   1 +
 crates/taffeta-io/tests/data/example-primary-mirror...json    |   6 +-
 crates/taffeta-io/tests/schema_alignment.rs                   |   2 -
 docs/format-1.md                                              |  63 +++-

INTERPRETATIONS
- The bounding-box fallback (E028) treats a half-plane whose normal is not axis-aligned as unbounded in both axes, so the intersection with a bounded shape carries the extent. The comparison is documented in the code as a superset test: it can miss a corner that pokes out when a rotated cut is paired with an over-large shape, but it never invents an error for the round case, which is decided exactly.
- `FormInNanometres` is a small public struct returned by `in_nanometres`; "returns Option<f64> per code" is met by one field per code, and it is exported from `document` for the drawing exporter T7 needs.
- The plan's phrase "add the nm-versus-fringes rule to 'The three traps'" required retitling that heading to "The four traps, closed"; no other text references the old name.
- Nothing was committed, and `okfgraph.toml`, `literature/` and `.references/` were left untouched.

