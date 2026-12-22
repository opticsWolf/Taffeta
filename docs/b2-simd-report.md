# B2: Runtime AVX2 Dispatch for the Sequential Packet Kernel

- Date: 2026-12-22
- Base commit: `db09c64` with the B2 changes in the working tree
- Host: AMD Ryzen 9 5950X 16-Core Processor (AVX2 + FMA), Windows x86-64, `rustc 1.100.0`
- Kernel benchmark build: **baseline x86-64 release build** (`cargo test --release`, no `RUSTFLAGS`, no `-C target-cpu`, no PGO).

## 1. Acceptance Summary

| B2 criterion (`docs/implementation-plan-0.2.0.md` §B2) | Goal | Measured (median, 3 runs) | Status |
|---|---|---|---|
| Baseline x86-64 build (no `target-cpu` flags), safe Rust (`#![forbid(unsafe_code)]`) | Required | Baseline x86-64 build, safe application code | **Met** |
| Cross-dispatch & scalar agreement | ≤ 1e-12 per ray | All packet + cross-dispatch tests pass (≤ 1e-12; scalar mixed-wavelength test bit-exact) | **Met** |
| Cooke bundle `packet / scalar` on baseline x86-64 build (AVX2 host) | ≥ 4.5× | **4.80×** (4.79–4.85×), **5.931 M** vs 1.235 M rays/s | **Exceeded** |
| `packet polarized (field) / packet scalar` (explicit Fresnel & bare Cooke) | ≤ 1.35× | **0.98×** (0.97–0.98×) | **Exceeded** |
| `packet polarized (operator) / packet scalar` (explicit Fresnel & bare Cooke) | Report | **1.42×** (1.42–1.43×) | **Reported** |
| `packet polarized / scalar polarized` (explicit Fresnel & bare Cooke) | Report | **0.10×** field-only (9.6× faster), **0.15×** with operator (6.6× faster) | **Reported** |

## 2. Implementation

An earlier attempt using `#[multiversion(targets("x86_64+avx2+fma"))]` over a plain `[f64; 4]` wrapper relied on LLVM auto-vectorization and reached only ~3.39–3.48 M rays/s (~2.73–2.90×) on the Cooke bundle.

The delivered implementation replaces auto-vectorization with an explicit, 100% safe 4-lane SIMD backend while preserving `#![forbid(unsafe_code)]` in `taffeta-seq`:

1. **Zero-sized SIMD backend trait (`crates/taffeta-seq/src/packet/lanes.rs`)**:
   - `Simd4` and `Lanes` abstract 4-lane `f64` operations (`+`, `-`, `*`, `/`, bitwise masks, ordered comparisons, `blend`, `abs`, `sqrt`, `min`, `max`, `is_finite`, `flip_signs`, `move_mask`).
   - **`Avx2` (`#[cfg(target_arch = "x86_64")]`)**: backed by `pulp::x86::V3` with `Avx2F` storing `std::arch::x86_64::__m256d` directly (32-byte aligned, direct safe `_mm256_*_pd` intrinsics, no `unsafe`, no FMA contraction so IEEE 754 rounding stays consistent with scalar).
   - **`Fallback` (all targets & non-AVX2 x86-64)**: backed by `wide::f64x4` (SSE2 on baseline x86-64, NEON on aarch64).
   - `crates/taffeta-seq/Cargo.toml` uses `wide = "0.7"` and (on `x86_64` only) `pulp = { version = "0.22", default-features = false, features = ["std", "x86-v3"] }`, replacing `multiversion`.
2. **Bundle-level runtime dispatch (`crates/taffeta-seq/src/packet/kernel.rs`, `mod.rs`, `polarized.rs`)**:
   - Runtime feature detection (`pulp::x86::V3::try_new()`) and `v3.vectorize(...)` run **once per bundle** outside the `rays.chunks(4)` loop using explicit `pulp::NullaryFnOnce` structs with `#[inline(always)] fn call(self)`. This avoids per-4-ray dispatch overhead, avoids repeated `vzeroupper` transitions, and ensures the entire kernel inlines into the AVX2 target-feature region.
   - `trace_bundle_polarized` dispatches `Field` (`OPERATOR = false`) and `Operator` (`OPERATOR = true`) through separate `const OPERATOR: bool` monomorphizations, keeping debug stack frames small.
3. **Kernel hot-path cleanups**:
   - Vectorized Neumaier compensated summation (`SimdSum<F>`) keeps path and OPL accumulation in 4-lane SIMD registers instead of unpacking `[f64; 4]` and running 8 scalar loops per surface, while remaining bit-exact with `CompensatedSum`.
   - Combined single-check event guard (`if (retry | missed | absorbed | clipped | reflected).any()`) skips five per-lane event loops on clean surfaces.
   - Polarized path (`kernel.rs` `transmission`, `polarized.rs` `incident_s` & `p_leave`): replaced two `sqrt` + two `div` calls in Fresnel transmission amplitude scaling with a single `flux.max(0.0).sqrt()` multiply; added a fast non-degenerate path in `incident_s`; replaced 3-component vector divisions in `polarized.rs` with `scaled(1.0 / norm)`.

## 3. Accuracy and Cross-Dispatch Verification

- All 12 non-ignored integration tests in `crates/taffeta-seq/tests/packet.rs` pass (Cooke full bundle, tails, relative OPL, explicit Fresnel, Cooke wavefront/Zernike/spot/pupil analyses, mixed-wavelength bit-exact `assert_eq!(packet, scalar)`, aspheres, continuations, folds, cemented interfaces, aperture root ranking, TIR/misses/dummy/absorbing, coatings, fused-door call counting, unsupported prescription refusals).
- Three unit tests in `crates/taffeta-seq/src/packet/kernel.rs` run both the runtime-dispatched path (`Avx2` on CPUs meeting pulp's V3 feature check) and the `Fallback` (`wide::f64x4`) path on the same bundles. They verify ≤ 1e-12 agreement across scalar, relative OPL, polarized field-only, and polarized operator outputs. The mixed-TIR test additionally asserts that the input sends rays down both branches.
  - `packet::kernel::tests::dispatched_and_fallback_agree_on_cooke_scalar_and_polarized`
  - `packet::kernel::tests::dispatched_and_fallback_agree_on_asphere_and_fold`
  - `packet::kernel::tests::dispatched_and_fallback_agree_on_mixed_tir`

## 4. Benchmarks (Bench Protocol: 3 Complete Release Runs)

Commands (baseline x86-64 release build, no `RUSTFLAGS`, quiet machine; all runs within < 2% spread):

```powershell
cargo test --release -p taffeta-seq --test packet -- --ignored --nocapture --test-threads=1
cargo test --release -p taffeta-seq --lib -- dispatch_vs_fallback_ab_cost --ignored --nocapture --test-threads=1
```

### 4.1 Cooke Bundle and Analyses (`packet_release_cost`)

| Workload | Scalar (median, range) | Packet AVX2 (median, range) | Speed-up (median, range) |
|---|---|---|---|
| Cooke bundle (721 rays) | 1.235 M rays/s (1.226–1.235 M) | **5.931 M rays/s** (5.917–5.946 M) | **4.80×** (4.79–4.85×) |
| MTF pupil 64² (1 thread) | 3.617 ms (3.575–3.675 ms) | **1.091 ms** (1.089–1.112 ms, 3.756 M rays/s) | **3.32×** (3.21–3.38×) |
| MTF pupil 64² (8 threads) | 0.681 ms (0.679–0.689 ms) | **0.243 ms** (0.239–0.244 ms, 16.84 M rays/s) | **2.80×** (2.79–2.88×) |
| Seidel + OPD(721) + Zernike (1 thread) | 0.722 ms (0.703–0.725 ms) | **0.244 ms** (0.238–0.248 ms) | **2.95×** (2.92–2.97×) |
| Seidel + OPD(721) + Zernike (8 threads) | 0.172 ms (0.168–0.174 ms) | **0.076 ms** (0.076–0.076 ms) | **2.25×** (2.21–2.29×) |
| Forbes refusal (721 rays) | 2.971 M rays/s (2.942–2.983 M) | 2.985 M rays/s (2.954–2.990 M) | **1.00×** (1.00–1.01×) |

### 4.2 Interleaved A/B: Runtime AVX2 vs Portable SSE2 Fallback (`dispatch_vs_fallback_ab_cost`)

Run interleaved within each pass on the same 721-ray Cooke bundle (`avx2=true`):

| Path | Throughput (median, range) | Speed-up vs fallback |
|---|---|---|
| Portable `wide::f64x4` fallback (SSE2) | 4.084 M rays/s (4.072–4.089 M) | 1.00× |
| Runtime-dispatched `pulp::x86::V3` (AVX2) | **5.750 M rays/s** (5.741–5.755 M) | **1.41×** (1.41–1.41×) |

### 4.3 Polarized Packet Cost (`polarized_packet_release_cost`, 127 rays × 200 rounds)

| Scene | Packet scalar | Packet field only | Scalar polarized | Packet w/ operator | Packet + PRT | Field / pkt scalar | Op / pkt scalar | Field / scalar pol | Op / scalar pol |
|---|---|---|---|---|---|---|---|---|---|
| Explicit Fresnel Cooke | 4.774 ms (5.320 M/s) | 4.670 ms (5.439 M/s) | 44.911 ms (566 k/s) | 6.761 ms (3.757 M/s) | 7.382 ms (3.441 M/s) | **0.98×** (0.97–0.98×) | **1.42×** (1.42–1.43×) | **0.10×** (0.10–0.10×) | **0.15×** (0.15–0.15×) |
| Bare Cooke | 4.766 ms (5.329 M/s) | 4.672 ms (5.437 M/s) | 44.670 ms (569 k/s) | 6.751 ms (3.762 M/s) | 7.382 ms (3.441 M/s) | **0.98×** (0.98–0.98×) | **1.42×** (1.42–1.42×) | **0.10×** (0.10–0.10×) | **0.15×** (0.15–0.15×) |
| Cooke + navette entrance | 6.801 ms (3.734 M/s) | 8.053 ms (3.154 M/s) | 48.375 ms (525 k/s) | 10.275 ms (2.472 M/s) | 10.914 ms (2.327 M/s) | **1.18×** (1.17–1.19×) | **1.51×** (1.51–1.54×) | **0.17×** (0.16–0.17×) | **0.21×** (0.21–0.21×) |

Grep-able output lines added to `packet_release_cost` (`B2_COOKE`), `polarized_packet_release_cost` (`B2_POL`), and `dispatch_vs_fallback_ab_cost` (`B2_AB`).

### 4.4 Installed baseline Windows wheel

Built with `maturin build --release --locked --manifest-path crates/taffeta-py/Cargo.toml`
using baseline x86-64 settings and installed in an isolated CPython 3.13 environment.
The installed wheel passed all 137 Python tests.

The wheel comparison used the 50 mm Cooke preset with an image plane 43.5928 mm
behind the final surface, a 5 mm pupil radius, 587.5618 nm, an 8° Y field,
and `PupilPattern.hexapolar(15)`. `SpotDiagram.compute` exercises the packet
path. For the scalar run, `taffeta.trace` used the same 721 rays, generated
from the spot's pupil coordinates and the paraxial entrance-pupil position.
The number of image hits and every surviving image coordinate matched exactly
between the two calls.

The timing alternated the order of the two calls across five blocks of 500
calls per run and took each median. The ratio across three runs was **5.24×**
(5.21–6.03×), with median throughput of **4.084 M rays/s** through the packet
API and **0.781 M rays/s** through the scalar API. This is a Python API measurement.
`SpotDiagram.compute` includes the ray launch and spot reduction, while
`taffeta.trace` includes input conversion and returns full trace records.
The forced-scalar Rust benchmark in §4.1 compares the packet and scalar
kernels with the same output format.

## 5. Gate Checks

- `cargo fmt --all --check`: **pass** (exit 0)
- `cargo clippy -p taffeta-seq --all-targets -- -D warnings`: **pass** (0 warnings)
- `cargo test -p taffeta-seq`: **pass** (84 lib tests + all integration tests + doctest)
- `RUSTDOCFLAGS="-D warnings" cargo doc -p taffeta-seq --no-deps`: **pass** (0 warnings)
- Coordinator checks passed for workspace tests, strict workspace Clippy and
  rustdoc, Python and viewer compilation, and the sequential crate on Rust 1.88.
  The three cross-dispatch tests passed again after adding the mixed-TIR case.
