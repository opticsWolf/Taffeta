# Detector Stokes: rotating the incident Stokes vector

## Summary

Detector-frame Stokes now starts from the per-hit incidence-basis Stokes vector
already produced in `trace.rs` and applies the cached 2×2 basis rotation in
`eyebox.rs`, instead of projecting the complex field onto the detector axes and
recomputing Stokes for every hit. The detector-axis cache remains keyed by the
three exact direction bit patterns and now stores the rotation coefficients
beside the axes. The old field-projection path survives only as the test-only
oracle `stokes_by_field_projection`.

`S0` is copied from `hit.stokes.s0` without arithmetic, so it stays byte-identical.
The remaining components are formed from cached `cos(2ψ)`, `sin(2ψ)` and the
handedness sign; no per-hit field projection, complex dot product or rescaling
division remains.

## Sign convention

Let `x, y` be detector axes in the hit's transverse plane, related to the
detector-local axes by the inverse shortest rotation from the propagation
direction to detector-local `+z`. Let `ŝ, p̂` be the tracer's incidence pair, and
let `(sx, sy) = (ŝ·x, ŝ·y)` (equivalently, the transported `ŝ` read along the
detector axes). Write `s' = (sx, sy)` and `p' = h(-sy, sx)`, where `h = +1` if
`(s', p')` is right-handed against detector `(x, y)` and `-1` if it is flipped.
With `c = sx² - sy² = cos(2α)` and `s = 2 sx sy = sin(2α)`, the exact map from
incidence Stokes to detector Stokes is

```text
S0' = S0
S1' = c S1 - h s S2
S2' = s S1 + h c S2
S3' = h S3
```

The tracer's `sp_basis_of_unit` convention gives `p̂ = ŝ × k̂`, so
`ŝ × p̂ = -k̂` and `h = -1` for the incidence pair (detector `x × y = +z`).
Thus the code applies

```text
S0' = S0
S1' = cos(2α) S1 + sin(2α) S2
S2' = sin(2α) S1 - cos(2α) S2
S3' = -S3
```

This is the standard rotation `S1' = cos(2ψ) S1 + sin(2ψ) S2`,
`S2' = -sin(2ψ) S1 + cos(2ψ) S2` for the right-handed pair, followed by the
handedness reflection of the incidence pair, which negates `S2` and `S3`. The
cache stores `sx² - sy²`, `2 sx sy` and `h` per exact incident direction.
When `c = 1`, `s = 0` and `h = +1` the rotation is skipped; the aligned normal
case with `h = -1` skips the rotation arithmetic and applies only the
handedness sign. The derivation was checked against the field-projection oracle
for both signs and against all existing detector-Stokes tests.

## Equivalence results

The old path is kept only under `#[cfg(test)]` as `stokes_by_field_projection`
in `eyebox.rs`. Every check reports `S0` bit-for-bit identical and the remaining
components within round-off (`<= 1e-14` relative per component / S0-scaled):

- Two-beam audit probe: printed
  `[1.0000000000000002, -1.0000000000000002, 0.0, 0.0]`, unchanged from
  `b12f53d`; test `detector_stokes_aligns_y_polarized_normal_and_oblique_hits`
  passes.
- Malus sweep at `0°, 15°, 70°, 125°, 180°` incidence and all polarizer angles,
  including the `-z` half-turn at `180°`: test
  `detector_stokes_obeys_malus_law_and_preserves_unpolarized_light_at_wide_angles`
  passes; orthogonal pairs keep `|S1|, |S2|, |S3| < 1e-14`.
- Python facet Stokes check: rebuilt the release wheel from this branch and ran
  `crates/taffeta-py/tests/test_facets.py` (`11 passed`) and `test_reweight.py`
  (`3 passed`). Comparing old `b12f53d` wheel and new wheel on the reduced facet
  fixture for four Jones states, every S0 channel is byte-identical (uint64 bit
  comparison) and the maximum absolute difference over S0–S3 is `0.0`.
- Randomized equivalence test
  `rotating_incidence_stokes_matches_field_projection_for_random_states`:
  3 detector frames × 256 directions × 8 random complex polarization states
  (6,144 hits), including exact `+z`, exact `-z`, near-normal and tilted
  directions. S0 bits match on every hit; worst S0-scaled component difference
  was `1.14e-15` (`<= 1e-14`).

## Benchmark

Harness: existing ignored `reweight_incidence_perf` test (`beam_reweight`), release
mode, fresh process per sample, `RAYON_NUM_THREADS=1`, pinned to logical CPU 31
at high priority. Nine interleaved paired samples, alternating baseline/after
and after/baseline order, each process reporting the 366-hit Stokes deposit and
the 321-hit scalar deposit control on the 40-facet point fixture. Baseline is
`b12f53d`; after is this branch. Medians over nine samples; brackets are
`[min, max]`.

| Operation | Baseline (`b12f53d`) | After | After / baseline |
|---|---:|---:|---:|
| Stokes deposit, 366 hits (µs) | 8.1448 [8.0908, 8.9033] | 6.1348 [6.0175, 6.2182] | 0.7532 |
| Scalar deposit, 321 hits (µs), control | 2.7094 [2.6890, 4.5268] | 2.7673 [2.7511, 2.9066] | 1.0214 |

The Stokes deposit fell by about 25% (`-2.01 µs` per 366-hit batch). The scalar
deposit control moved by about 2% (within noise; one baseline sample was a
4.53 µs host outlier, and the medians are used for the ratio). Point-trace
medians were 2,505.4 µs → 2,474.6 µs for polarized and 1,515.1 µs → 1,490.5 µs
for scalar, unchanged within code-placement noise.

Model and host: DeepSeek V4.1 Flash 1214; AMD Ryzen 9 5950X (16 cores / 32
threads), Windows 11 Pro build 26300, Rust 1.100.0 on MSVC.

## Verification gate

- `cargo fmt --all --check`: exit 0, no output.
- `cargo clippy --workspace --all-targets -- -D warnings`: finished clean.
- `cargo test --workspace`: 1,232 passed, 0 failed, 80 ignored across the
  workspace, including doctests and the new randomized equivalence test.
- `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps`: finished with no
  warnings.
- `cargo check -p taffeta-py`: finished clean.
