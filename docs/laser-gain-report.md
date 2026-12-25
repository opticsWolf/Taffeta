# Laser gain: models G1 to G4

Branch `opticsWolf/w5-gain`, with `dev` merged up to `ff8eed8f`. The specification is the section
"Deferred: laser gain models" of `plan-2026-12.md`.

A pumped part of a system now makes light stronger. How hard it is pumped is a named
operating point (a *scenario*) and not a property of the design. Without a scenario all results
are the same as before, bit for bit.

No run times were measured. The commands to run later are in section 9.

## 1. What was built

| Part | Where |
|---|---|
| Gain media, pump shapes, cross sections, scenarios, saturation | new crate `taffeta-gain` |
| Traces of single rays in lens systems, scalar, polarized and with ray differentials | `taffeta-seq/src/gain.rs` |
| Pulses that use up the gain | `taffeta-seq/src/pulse.rs` |
| Gain in the non-sequential tracer: scalar, polarized, hero wavelengths, differentials, roulette, weight windows | `taffeta-waveguide/src/gain.rs`, `trace_gain.rs` |
| Ghosts that gain on every crossing | `taffeta-seq/src/analysis/ghost/` |
| `scenarios` in assembly documents | `taffeta-io/src/document/scenarios.rs`, `taffeta/src/scenario.rs`, `docs/format-1.md` |
| Python | `taffeta-py/src/gain.rs`, `tests/test_gain.py` |

The scenario is handed to a trace: `Tracer::with_gain(&SceneGain)` in the non-sequential tracer,
and functions with `_with_gain` in their name in the sequential one. `Scene` and `ResolvedSystem`
did not change.

## 2. The models

**G1, constant factor.** Every crossing multiplies the energy by the same number. In a lens
system a reference plane inside the part does not start a new crossing.

**G2, small-signal gain.** The factor is `exp(∫ g ds)` along the real path. The pump is flat, a
top hat or a super-Gaussian `exp(−(r/w)^p)` across, and flat or falling by Beer and Lambert's law along
any direction. It can also be a grid of cells, which is summed exactly.

**G3, spectral gain.** `g = σe·N₂ − σa·N₁` from tables of cross sections, with linear
interpolation. A wavelength outside the table is an error. The McCumber relation can supply the
missing column. The code ships no cross sections, and documents must name a source for theirs.

**G4, saturation.** A pulse is a bundle of rays with a mesh of triangles over it, and an energy
per triangle. The part holds a grid of stored energy. Each layer of the grid is solved with the
Frantz-Nodvik formula on the mean light level in each cell. What the light gains leaves that cell,
and both sides use the same number. Passes run in the order of time. A pulse can be cut into slices
of time; the leading slice then sees more gain.

**Gain and host absorption** multiply on the same pass. In G4, half of the host's loss acts before
the gain of a layer and half after it. Without a host loss the number of layers does not matter.
With one, the error falls with the square of the layer thickness.

**Polarization.** The gain does not depend on it. The state of polarization is untouched.

**Energy ledger.** Results have a new entry `gained`. The ledger closes as `input + gained =`
everything else. For pulses it is `input + extracted = output + absorbed + surfaces + clipped`.

## 3. What you should know before using it

1. **The tracers have no bulk absorption outside pumped parts**, unless it is switched on
   ([since 2026-12-25](bulk-absorption-report.md)). This was so before. The
   extinction coefficient of a glass only acts on the reflection at its surfaces. The host's loss
   came with this work and acts in pumped parts only. So a part pumped with the factor 1 is darker
   than the same part without a scenario, by its host's loss. Decision 1 in section 11.
2. **Light that grows without limit.** A closed path that gains at least as much as it loses has
   no finite answer. The non-sequential tracer returns an error for it. A batch under roulette would
   not notice such a path, so it starts with a deterministic trace of its first, middle and last ray. A path
   that only other rays reach is not found, and a single `trace_one` under roulette has no such
   test.
3. **Roulette needs a weight window when the gain is high.** With reflectance `R` and gain `G` per
   leg the mean converges for `R·G < 1`, but the variance only for `R·G² < 1`. Between the two the
   error bar means nothing.
4. **The energy cutoff** looks at light before its next pass. A weak ghost in front of a strong
   amplifier can be cut. `with_cutoff_headroom` lowers the cutoff.
5. **Ghosts.** The power of each ghost is right by itself. Their sum over all orders need not have
   a limit, and the ghost analysis does not look for that. The non-sequential tracer does.
6. **The ghost screen** follows a pattern of 127 rays along the paraxial path and ranks with
   their mean gain. It does not see apertures. Where an aperture cuts the unpumped rim of the beam, the
   mean gain of the light that is left is higher. In one test case it was three times the
   screen's value. The traced powers do not depend on the screen.

## 4. Defects found on the way

- **Fixed, own code:** the formula for the extracted energy lost digits for weak light at high gain
  and failed for strong absorbers. It was rewritten and has tests.
- **Fixed, own code:** after a mirror the host's loss was taken from the medium in the mirror's own row.
  That row may name the metal behind the mirror, which the light never enters.
- **Not fixed, small, in `taffeta-core`:** the scalar Fresnel function `fresnel::power` drops the
  extinction coefficient of the first medium, and the function that also gives amplitudes keeps
  it. The two differ by about 2.5e-11 for `k = 3e-6`.

## 5. How it was checked

| Check | Result |
|---|---|
| Uniform slab against `exp(g₀·L)` | to rounding |
| Skew chords through super-Gaussian and absorbed pumps against SciPy | 3e-13 |
| Constant gain against the same medium with a negative extinction coefficient | to rounding |
| Pumped plate against the closed bounce series, scalar, s and p | to rounding |
| Both tracers on a pumped plate, light that crosses it 1, 3, 5 and 7 times: place, energy, state | 1e-12 |
| Uniform slab against Frantz-Nodvik, with 1, 7 and 40 layers | 1e-13 |
| Weak pulse against the small-signal traces | 1e-9 |
| Strong pulse takes the whole store | yes |
| Stored energy before = after + taken, in total (in each cell it holds by construction) | 1e-12 |
| Layers with host loss: order of convergence | 2; extrapolated value within 2e-7 of a SciPy solution |
| Five passes with 5 % loss between them against an independent Python recursion | 1e-13; 1e-12 in a folded lens system |
| A Gaussian beam over several passes against the recursion for each radius | second order, extrapolated within 2e-6 |
| A pulse cut in two takes the same as one | exact when every triangle stays in one column of cells; otherwise the difference falls with the cell size |

### A published amplifier

NASA Contractor Report 178144 (Laughman, Capuano and Wayne, 1986,
<https://ntrs.nasa.gov/citations/19860020664>) describes a CO₂ amplifier with a saturation fluence of
500 mJ/cm², a gain of 0.03 per cm and a length of 48 cm. Energies in mJ; the second row gives the energy
added:

| Pass | In | Report | Computed |
|---|---|---|---|
| First, 0.52 cm² | 20 / 30 / 40 / 50 | 76 / 108 / 138 / 166 | 75.6 / 108.2 / 138.3 / 166.2 |
| Second and third, 1.33 cm² | 76 / 108 / 138 / 166 | 688 / 836 / 945 / 1030 | 688.5 / 837.0 / 946.5 / 1031.2 |
| Gaussian beam, 3 % absorbed | 42 | 125 (measured: 130) | 125.1 |

The first pass agrees to the printed digit. In the second row three numbers are 1.0 to 1.5 mJ
above the printed ones, which is 0.2 % at most. The report's own formula gives our numbers, so we
suspect rounding in its intermediate steps.

### Ghosts

- With a constant factor `G` each ghost of a triplet has the passive power times `G` to the number
  of crossings, for all 15 ghosts of second order and all 190 of fourth order, with polarization and
  without. The light on each inner surface has the gain up to there and no more.
- **Against the non-sequential tracer** (`ghost_route_oracle.rs`): a pumped rod behind a folding
  mirror, and a pumped plate with a mirror on its back. The pump lies off the axis, is absorbed along
  the part, and the host absorbs. Every route agrees in power to 1.0e-13 and in place to 2e-13 mm.
  The ghosts of the rod carry 24 times the power they have in the passive system.
- Without a clipped rim the gain of the paraxial screen is within 15 % of that of the real rays.
- A pump that changes nothing gives the passive analysis bit for bit.

## 6. What is refused

- Traces of single rays, the non-sequential tracer and both ghost analyses refuse a part that
  saturates. A single ray does not know the light level.
- The control-variate traces refuse any gain.
- Beams, re-weighting, aiming, spots, wavefronts and the packet tracer take no gain at all, so they
  cannot ignore one unnoticed.
- A pumped part with a gradient index, and one in a gap that runs against the light.
- Light that turns round inside a saturating part, such as a zigzag path.
- In a pulse: rays that meet the pumped parts in different orders, and parts that do not
  saturate next to parts that do.

## 7. What is left out

- **There is no saturation in the non-sequential tracer.** It would need light-level maps in the
  volume of a scene.
- Spontaneous emission, pumping during the pulse, a delay in emptying the lower level, thermal
  lenses and continuous-wave rate equations.
- Two passes that meet in a part at the same moment are treated one after the other.
- A document's scenario can be put into the sequential system. There is no function yet that puts
  it into a scene.

## 8. Tests

| Check | Result |
|---|---|
| `cargo fmt --all --check` | clean |
| `cargo clippy --workspace --all-targets --locked -- -D warnings` | clean |
| `cargo doc --workspace --no-deps --locked` with `-D warnings` | clean |
| Workspace tests, optimization level 1 | 1768 passed, 0 failed, 101 ignored |
| `pytest tests --ignore tests/test_overhead.py` on the release wheel | 328 passed |
| `mypy --strict tests` | no issues in 31 files |
| JSON schema against the example documents and seven broken ones | the examples are accepted, the broken ones refused |

The workspace tests were built once by cargo. The test programs then ran four at a time with one
thread each, and the doc tests after them. The ignored tests are timings and long studies.

## 9. Timing commands for later

The claim to check: a trace without a scenario costs what it did. The non-sequential loops are
compiled once with and once without gain, and the sequential scalar trace takes a no-op type.
Compare this branch with `ff8eed8f`, each in its own worktree, one after the other on a quiet machine:

```
cargo test --release -p taffeta-seq --test hot_path -- --ignored --nocapture --test-threads=1
cargo test --release -p taffeta-seq --test packet -- --ignored --nocapture --test-threads=1
cargo test --release -p taffeta-seq --test ghost_routes -- --ignored --nocapture --test-threads=1
cargo test --release -p taffeta-waveguide --test broad_phase -- --ignored --nocapture --test-threads=1
cargo test --release -p taffeta-waveguide --test control_variates m2_bench_no_regression_throughput -- --ignored --nocapture --test-threads=1
```

`crates/taffeta-py/tests/test_overhead.py` was not run.

## 10. Files outside this task's own area

- `taffeta-io`: a few lines in `document/assembly.rs`, `document/mod.rs` and `document/validate.rs`
  connect the new block; the assembly schema and `tests/schema_alignment.rs` know it.
- `taffeta`: `AssemblyBuild` has a new public field `start_z_mm`, because a resolved system starts at
  `z = 0` wherever the assembly stands. One line each in `format1.rs` and the re-exports.
- `taffeta-seq/src/analysis/ghost/`: released for this task. `ScreenedGhost` has a new field `gain`.
- `taffeta-py`: `error.rs`, `lib.rs`, `sequential.rs`, `waveguide.rs`, `ghost.rs`, `ghost/route.rs`.
- `docs/format-1.md`: a section "Operating points" and the codes E051 and E052.

`aiming.rs`, `sensor.rs`, `eyebox.rs`, the waveguide's `beam/` and `taffeta-core` are unchanged, and
nothing is needed there.

## 11. Decisions needed

1. **Bulk absorption in unpumped parts.** *Decided 2026-12-25: an option, off by default, see the
   [report](bulk-absorption-report.md).* Should the tracers apply it everywhere? It would change
   passive results of absorbing glass, so it was not done. Until then, pump a part with the factor 1
   to see its host's loss.
2. **A `scenarios` block in documents for scenes**, or a function that puts an assembly's
   scenario into the non-sequential tracer: wanted?

## 12. Proposed amendments

**`plan-2026-12.md`**, heading of the section: "Laser gain models (G1 to G4 done 2026-12-25)", with
this first paragraph:

> Done on `opticsWolf/w5-gain`; see `laser-gain-report.md`. Left out: saturation in the
> non-sequential tracer, spontaneous emission, thermal lenses and rate equations.

**`results.md`**, one row:

> Laser gain G1 to G4: crate `taffeta-gain`, both tracers, pulses, ghosts, Format 1 scenarios, Python.
> The calculated values of a published CO₂ amplifier are reproduced within 0.2 % or half a printed
> digit; ghosts of pumped parts agree with the non-sequential tracer to 1e-13. Not timed.

**`followup-plan-0.2.x.md`**, new open items:

> - Time the traces without a scenario against `ff8eed8f` (commands in `laser-gain-report.md`).
> - Decide on bulk absorption in unpumped parts.
> - `fresnel::power` ignores the extinction coefficient of the first medium.

**`crates/taffeta-py/CHANGELOG.md`**, under "Added":

> - **Laser gain.** `GainMedium` describes a pumped part by a factor per pass, a gain coefficient with a
>   `Pump` shape, or `CrossSections`. `SystemGain` with `trace_with_gain` applies it in lens systems and
>   `SceneGain` with `Tracer.with_gain` in scenes. `Pulse`, `GainStore` and `amplify` let a strong pulse
>   use up the gain. `GhostScreen`, `GhostAnalysis` and `GhostRouteAnalysis` take `gain=`, and
>   `assembly_scenarios` reads operating points from documents. Errors are `GainError`.
> - `WaveguideBatch.gained`, `HeroTraceBatch.total_gained()` and `ScreenedGhost.gain`.
