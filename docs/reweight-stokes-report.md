# Scalar reweighting and detector Stokes

## Scalar reweighting

The table tracks incidence cosine and side through scalar tracing, merging,
and evaluation. Public designs still assign one absolute weight to all
queries under each event key. The [audit decision](coating-side-audit.md#resolution-of-3)
describes the query and override contracts, the refusal for inconsistent
delivered queries, and the independent polarized spectral path.

The zero-cutoff eight-facet fixture reproduced all original trace beam counts
and powers. The former scalar table powers at depths 12–14 came from using a
single default weight at normal and oblique incidence. The fixed table uses
the default at each hit. Maximum absolute scalar cell errors for
`MergePolicy::None` and `MergePolicy::Signature` and the spectral XYZ cell
errors are from full retrace comparisons.

| Depth | Beams | Scalar power, audit → fixed | Scalar cell error, None | Scalar cell error, Signature | Spectral XYZ cell error |
|---:|---:|---:|---:|---:|---:|
| 10 | 2 | 0.047183619088395 → 0.047183619088395 | 1.73e-18 | 2.05e-17 | 8.67e-19 |
| 11 | 3 | 0.047414634673160 → 0.047414634673160 | 1.73e-18 | 2.05e-17 | 2.60e-18 |
| 12 | 7 | 0.074743653480074 → 0.074747060668729 | 1.73e-18 | 3.64e-17 | 2.60e-18 |
| 13 | 13 | 0.088136717716977 → 0.088140124905633 | 1.73e-18 | 3.64e-17 | 2.60e-18 |
| 14 | 22 | 0.088304054018184 → 0.088308894054540 | 1.73e-18 | 3.64e-17 | 2.60e-18 |

The existing scalar coating-design test now runs at depth 14. Its comparison
tolerance is still `1e-12`. The unresolvable fixture emits two transmitted
branches of the same query with weights 0.25 and 0.75. Its
signature-preserving trace delivers both branches and the table refuses that
key.

## Detector Stokes

The eyebox uses the detector's right-handed local axes. It carries each
field by the shortest rotation from the incident direction to detector +z
and reads the resulting x and y components before summing Stokes vectors.
For incidence along -z it uses a half-turn about x. This power-preserving
wide-angle model leaves an incoherent orthogonal pair unpolarized. A
detector-plane projection would favor one transverse polarization at
oblique incidence and would require a model of detector response.

The audit probe gives `(1, 0, 0, 0) → (1, -1, 0, 0)` to round-off.
The Rust probe printed
`[1.0000000000000002, -1.0000000000000002, 0.0, 0.0]`, with the same S0
as the energy bin. The 0°, 15°, 70°, 125°, and 180° incidence sweep in
a tilted detector frame satisfies `S0 = cos²(θ)`, `S1 = S0 cos(2θ)`,
and `S2 = S0 sin(2θ)` for the polarizer angle θ. Orthogonal pairs give
`|S1|, |S2|, |S3| < 1e-14` at each incidence. The Python facet check
restores the stricter `S1 = -S0` assertion. Its maximum absolute S1 deficit
goes from `0.0002373698858990081` to `0.0` in the reference run.
The release wheels built separately from `d5b98f6` and this branch both
give total S0 `0.41199568374914625` and the same SHA-256 of the entire
S0 array, `7cb373b3b6b021870412a18bfcb9aca32f0003c083f4401cbe6b452cefba0cdd`.

The Rust `DetectorHit` struct now includes the incident world direction.
Its Stokes readout still uses the local incidence pair. The beam-versus-ray
regression compares both solvers' incidence readouts directly, with its
original numeric tolerances. The independent polygon beam and M1c
polarized Stokes readouts still use their documented beam bases.

Python's eyebox Stokes arrays keep their shape and channel order. The
binding and type stub document the detector x/y frame. Viewer code uses
intensity and color from the trace, with no consumer of the detector
Stokes components. The polarized control-variate consumers that use the
eyebox's S0 still receive the same summed hit powers.

The 40-facet weight-window regression measured S2 at 2.99 standard errors
in the original incidence readout and 3.04 with the detector-frame readout
over the same 256 seeds. It now uses a fixed 512-seed sample for S1–S3 and
keeps the existing 3.0-standard-error bound. The scalar and S0 checks still
use the original 256 seeds. The old S1, S2, and S3 statistics
`(0.60, 2.99, 0.59)` become `(1.04, 0.52, 0.49)` with the corrected frame
and larger sample. The scalar and S0 statistics are still 1.82 and 2.04.

```text
UNBIASED | 40-facet | scalar | 1.82 SE
UNBIASED | 40-facet | Stokes S0 | 2.04 SE
UNBIASED | 40-facet | Stokes S1 | 1.04 SE
UNBIASED | 40-facet | Stokes S2 | 0.52 SE
UNBIASED | 40-facet | Stokes S3 | 0.49 SE
test unbiased_scalar_and_stokes_on_40_facet_array ... ok

test result: ok. 1 passed; 0 failed; 0 ignored; 0 measured; 7 filtered out; finished in 3.04s
```

## Verification gate

`cargo fmt --all --check` exited 0 with no output.

`cargo clippy --workspace --all-targets -- -D warnings`

```text
    Checking taffeta-py v0.2.0 (C:\Users\Main\orca\workspaces\Taffeta\reweight-stokes\crates\taffeta-py)
    Finished `dev` profile [unoptimized + debuginfo] target(s) in 24.53s
```

`cargo test --workspace` finished with 1,231 passed, 0 failed, and
79 ignored across the workspace, including doctests.

```text
   Doc-tests taffeta_waveguide

running 1 test
test crates\taffeta-waveguide\src\coupler.rs - coupler (line 25) ... ok

test result: ok. 1 passed; 0 failed; 0 ignored; 0 measured; 0 filtered out; finished in 0.01s

all doctests ran in 1.16s; merged doctests compilation took 1.08s
```

`RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps`

```text
    Finished `dev` profile [unoptimized + debuginfo] target(s) in 4.64s
   Generated C:\Users\Main\orca\workspaces\Taffeta\reweight-stokes\target\doc\taffeta\index.html and 8 other files
```

`cargo check -p taffeta-py`

```text
    Checking taffeta-py v0.2.0 (C:\Users\Main\orca\workspaces\Taffeta\reweight-stokes\crates\taffeta-py)
    Finished `dev` profile [unoptimized + debuginfo] target(s) in 1.65s
```

`cargo check --workspace` from `viewer/`

```text
    Checking taffeta-viewer v0.1.0 (C:\Users\Main\orca\workspaces\Taffeta\reweight-stokes\viewer\taffeta-viewer)
    Finished `dev` profile [unoptimized + debuginfo] target(s) in 5.47s
warning: the following packages contain code that will be rejected by a future version of Rust: proc-macro-error2 v2.0.1
note: to see what the problems were, use the option `--future-incompat-report`, or run `cargo report future-incompatibilities --id 1`
```

The Python suite used the locally rebuilt release wheel in a separate
CPython 3.14.6 environment.

```text
    Finished `release` profile [optimized] target(s) in 1m 20s
📦 Built wheel for abi3 Python ≥ 3.10 to C:\Users\Main\AppData\Local\Temp\taffeta-rs-wheels\taffeta-0.2.0-cp310-abi3-win_amd64.whl
```

`python -m pytest crates/taffeta-py/tests`

```text
crates\taffeta-py\tests\test_studies.py .....                            [ 88%]
crates\taffeta-py\tests\test_waveguide.py ................               [100%]

======================= 137 passed in 63.26s (0:01:03) ========================
```
