# Mounting errors in tolerancing: report

- Date: 2026-12-25
- Base commit: `2b957735`, branch `opticsWolf/w5-mounting`
- Scope: mounting errors of parts, groups of parts, cement wedge and bond
  thickness, in `taffeta::tolerance`, in Format 1 and in Python.

## 1. Result

The assembly callouts of a Format 1 document are now sampled. Before, each gave a
finding only.

For the Cooke triplet of the Python examples, with example values for the mounting:

| | Lenses alone | Lenses and mounting |
|---|---|---|
| Yield | 0.782 [0.756, 0.806] | 0.281 [0.255, 0.310] |
| On axis, mean ± spread (waves) | 0.1447 ± 0.0042 | 0.1573 ± 0.0141 |
| At 5°, mean ± spread (waves) | 0.2416 ± 0.0169 | 0.2526 ± 0.0362 |
| Tolerances / dimensions | 27 / 39 | 39 / 59 |

Both runs draw the same errors for the lenses. The difference is the mounting.

The largest contributors at 5° change as well:

| Rank | Lenses alone (waves) | Lenses and mounting (waves) |
|---|---|---|
| 1 | 0.0207 tilt of C3, surface 2 | 0.0587 **decenter of C2** |
| 2 | 0.0186 tilt of C2, surface 1 | 0.0455 **decenter of C3** |
| 3 | 0.0134 irregularity of C2, surface 2 | 0.0207 tilt of C3, surface 2 |
| 4 | 0.0109 tilt of C2, surface 2 | 0.0186 tilt of C2, surface 1 |

The mounting values are **examples, not a recommendation**: each lens 1.5′ tilt,
0.01 mm decenter and ±0.02 mm air gap; the cell 3′, 0.05 mm and ±0.1 mm. The limits
of 0.15 and 0.26 waves are those of `tolerance_yield.py` and are no specification.
The script is `crates/taffeta-py/examples/mounting_yield.py`.

## 2. What was built

- **`taffeta-seq`**: a surface perturbation can carry a rigid motion of its part.
- **Format 1**: `groups`, `roll_arcmin` and `pivot_mm`, all optional. The schema, the
  loader and new codes `E048` to `E050` check them. Old documents load as before.
- **`taffeta::tolerance`**: six new kinds of tolerance: mount tilt, mount decenter,
  axial position, roll, cement wedge and bond thickness. They work in sensitivities,
  RSS, Monte Carlo, yield, refocus and budgets.
- **Python**: `ToleranceOptions(roll=..., mounting=...)`, the new kinds, stubs, tests
  and the example.
- **`docs/format-1.md`**: a new section, "Assembly tolerances".

## 3. Model and assumptions

### One part

All surfaces of a part move as one rigid body. The error is, with the rightmost
factor first:

```text
E = slide · decenter · tilt about the moved datum point · roll
```

The datum point is the origin of the part's frame, which is the vertex of its first
surface. `pivot_mm` moves it along the axis. A part the light passes twice is one body,
so it moves once for both passes.

### Groups

Groups can be nested. A part in a cell in a barrel moves by
`E_barrel · E_cell · E_part`. So a part's error is measured inside its cell. Errors of
surfaces and thicknesses come first, and the datum point of a part follows them.

### Spacing

The nominal placement decides which parts move:

- A part placed by `face_contact`: its `axial_mm` is the tolerance of that air gap.
  Parts that stand on it by contact move with it.
- A part with its own frame: only that part moves, and the gaps on both sides change.

There is no second field for an air gap, so nothing is counted twice. Object and
image stay in place.

### Cemented joints

Parts in a cemented joint are one solid. The mounting of the first part moves all of
it. The wedge leans everything behind the joint about the vertex of the cemented face.
The joint's bond tolerance is the only error of the gap.

Stated twice means counted once:

- A tilt of the carried part next to a cement wedge is reported as `double_counted`.
- An `axial_mm` of the carried part is never used. The finding points to the bond.
- A cemented face with its own centering error next to a wedge is a different error:
  one leans a single surface, the other the whole part. Both are sampled, and a
  `check` finding says so.

### Distributions

| Error | Default | Option |
|---|---|---|
| tilt, decenter, wedge | uniform over a disc; the limit is its radius | `centering`: also per axis |
| axial position, bond | normal, cut off at the limits, which are 2σ | `thickness` |
| roll | normal, cut off at the limits, which are 2σ | `roll` |

Tilt and decenter follow what the code already does for surface tilt.

### Random numbers

Mounting errors come after all errors of the parts. The parts get their Sobol
dimensions first and mounting errors take what is left. So the draws of the parts do
not change when mounting errors are added.

### Budgets

A budget chooses a mounting tolerance only if the caller gives a rule for its kind or
its path. Without a rule a stated value is used as stated, with a `not_budgeted`
finding. The cost weight is the caller's. The six new rows of standard values say
"provisional" in their `source`: I found no source for what a mount can hold or cost.

## 4. Checks

| Check | Independent reference | Largest difference |
|---|---|---|
| Triplet, 3 part errors plus a cell error, 4 rays | Optiland 0.7.1 | 3.7e-14 (mm and direction cosine) |
| Cemented doublet with mount, wedge, bond and decenter, 4 rays | Optiland 0.7.1 | 5.1e-14 |
| Each part of the triplet moved, `pivot_mm` 2, 0 and −3 | document with the part moved | 4.2e-13 mm |
| Mirror with a lens in double pass | the same | 9.4e-13 mm |
| Lens, 45° mirror, lens | the same | 6.8e-13 mm |
| Nested groups | the same | 2.9e-14 mm |
| Group of one part | that part alone | equal bit for bit |
| Group tilt about a point 40 mm away | tilts, decenters and slides of its members | below 1e-11 mm |
| Bond thickness, roll of a biconic lens | changed document | 0 |

The reference frames of the moved documents are not built by the engine's own formula.

First-order results. The error must fall by 8 when the angle or shift is halved:

| Check | Error at the smaller value | Ratio |
|---|---|---|
| Image shift of a thin lens equals its decenter (2 and 1 mm) | 1.7e-4 mm | 8.007 |
| Cement wedge α (2° and 1°), light in the second plate: (n₂ − n_c)/n₂ · α | 1.1e-7 rad | 8.002 |
| The same in air behind the plate: (n_c − 1) · α | 2.0e-6 rad | 8.008 |

In air the deviation of two flat plates is (n_c − 1)·α and not the index difference,
because the second plate leans as a whole and its rear face leans too. The index
difference appears inside the second plate. The test checks both. In air this is also
the formula (n − 1)·α of a thin prism, with the cement as the glass.

Statistics:

- Back focus, 2048 trials: spread 5.074e-3 mm, RSS 5.068e-3 mm.
- Image position with tilts and decenters: the ratio to RSS is 0.998.

Unchanged results. I built the base commit next to this branch and compared the
Cooke triplet and the shipped doublet, without mounting callouts: 200 trials each,
three metrics, all errors, values and sensitivities. The output is identical byte
for byte.

## 5. What changes for existing documents

**A document that already states mounting tolerances now gives a lower yield.** This is
the purpose of the task: stating the callout is the opt-in. The shipped doublet is such
a document. `MountingErrors::Reported`, or `mounting="reported"` in Python, gives the old
results and findings.

I also fixed a defect in `validate.rs`: the address in `relation.to` was checked
against the wrong component. It gave a false `E024` when the address was a bare
instance.

## 6. Refused or left out

These give a finding:

- A datum that is missing or a `surface_axis`.
- Wedge or bond on a joint that is not cemented, or that does not separate two parts.
- A roll of a part that is round about its datum axis (`no_effect`).
- A mounting error that cannot be built at its limit. One that pushes a part through
  its neighbour stays in, with a `check` finding.

These are errors: a group that tears a joint apart, bad group members, negative limits,
and a bond that would become thinner than zero.

Limits of the model:

- **The aim does not follow a decentered stop.** The default paraxial aiming uses the
  nominal pupil. In the example the stop is on C2. With `aiming="real"` its decenter
  gives 0.0532 waves instead of 0.0587, and the yield is 0.251 instead of 0.281. The
  ranking of the first three is the same. A paraxial aim that follows the stop would
  need a change in `aiming.rs`, which I did not touch.
- **RSS is too narrow on axis**: 0.0034 against 0.0141 waves. A decenter changes an
  on-axis RMS wavefront in second order, so its slope at zero is zero. Use Monte Carlo
  there. RSS had this limit before, but mounting errors make it larger.
- Errors of the image sensor and of the object are not included.
- With more than 32 dimensions a strong mounting error may get pseudo-random points.
  The result is still correct, but converges more slowly.
- Crossing parts are found at their vertices only, not at their edges.

## 7. Final checks

| Check | Result |
|---|---|
| `cargo fmt --all --check` | clean |
| `cargo clippy --workspace --all-targets`, warnings as errors | clean |
| `cargo doc --workspace --no-deps`, warnings as errors | clean |
| `cargo test --workspace` | 1614 passed, 0 failed, 100 ignored |
| `pytest` | 301 passed |
| `mypy --strict tests` | no issues in 29 files |

This branch adds no ignored test. New Rust tests: 20 in `tests/mounting.rs`, 8 in
`rigid_motion.rs`, and more in `taffeta-io`.

`test_overhead.py` was not run, as asked. No timing was measured.

## 8. Commands for later

The machine was busy, so nothing here has a timing. To measure the cost of mounting
errors on a quiet machine:

```text
cargo run --release -p taffeta --example tolerancing
cargo test --release -p taffeta --test tolerance -- --ignored --nocapture
python -m timeit -n 1 -r 5 -s "import sys; sys.path.insert(0, 'crates/taffeta-py/examples'); import mounting_yield" "mounting_yield.main()"
```

The first two have no mounting errors and should be compared with the base commit.
Each build with mounting errors adds a few frame products per moved surface.

## 9. Files outside the task's own area

- `crates/taffeta/src/format1.rs`: one line, `groups: Vec::new()`, for the new field.

The Optiland script is `crates/taffeta/docs/optiland_mounting_oracle.py`.

## 10. Proposed amendments

**`docs/results.md`**, tolerancing limits, replace the row on unsupported callouts:

> Report-only callouts: wavefront and slope callouts, lot variation, ISO 10110-11
> defaults. Mounting errors, cement wedge and bond thickness are sampled since
> 2026-12-25; see `mounting-tolerances-report.md`.

**`docs/results.md`**, manufacturing tolerances (T1–T6), add:

> Mounting errors of parts and groups, cement wedge and bond thickness are sampled.
> A triplet and a doublet agree with Optiland to 5.1e-14 mm. With example mounting
> values the Cooke yield falls from 0.782 to 0.281, and lens decenter becomes the
> largest contributor.

**`docs/followup-plan-0.2.x.md`**, open items: remove "mounting errors, cement wedge,
bond thickness". Add:

> | Tolerancing | paraxial aiming that follows a decentered stop | a design with the stop on a decentered lens |
> | | errors of the image sensor | a camera is toleranced |
> | | sourced standard values and costs for mounts | the owner has workshop data |

**`docs/plan-2026-12.md`**, "Mount tolerances" in the decisions of 2026-12-12: add

> Done on 2026-12-25; see `mounting-tolerances-report.md`.

**`crates/taffeta-py/CHANGELOG.md`**, next version:

> ### Added
>
> - **Mounting errors in tolerancing.** Tilt, decenter, axial position and roll of parts
>   and groups, cement wedge and bond thickness are sampled. `ToleranceOptions` has
>   `roll` and `mounting`.
> - **Format 1 `groups`, `roll_arcmin` and `pivot_mm`.**
>
> ### Changed
>
> - Documents that state mounting tolerances give other results than before.
>   `ToleranceOptions(mounting="reported")` restores them.

## 11. Decision for the owner

*Decided 2026-12-25: this stays the default.*

Mounting errors are sampled by default when a document states them. The alternative is
to keep them as findings and ask for `mounting="sampled"`. I chose the first, because a
stated tolerance that is silently optimistic about the yield is the worse default. It
is one `#[default]` in `MountingErrors`, plus the `mounting` default in the Python
binding and its stub.
