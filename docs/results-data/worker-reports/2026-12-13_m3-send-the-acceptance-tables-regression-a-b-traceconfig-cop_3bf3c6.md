# M3: send the acceptance tables; regression A/B; TraceConfig Copy

Task `task_6bf5cc3bf3c6`, first message 2026-12-13. Exported from the Orca inbox.

## worker_done: M3 ADRRS full tables, A/B, and Tracer::with_weight_window

2026-12-13T22:01:25Z · from `structworker_7a28969d-bf00-4fce-a555-7b3283703381` to `run:run_50cc0fa66d3a`

# M3 (ADRRS Weight Windows) â€” Complete Report & Benchmark Tables

## 1. Per-Scene Time to 1 % RMS (Efficiency/Map RMS & Uniformity CV) and 0.2 % Tighter Target
All timings are wall clock, release (`cargo test --release`), median of 3, `--test-threads=1`, **including** importance build cost (M1 adjoint trace or 64-ray pilot). Note: `EyeboxAware` *is* the default Phase H two-step look-ahead; `Plain` is the no-look-ahead baseline.

### 1a. 40-facet array
**1 % efficiency / map RMS (batch = 25 rays):**
| Method | Build (s) | Trace (s) | Total (s) | Rays (med [range]) | Meas RMS % | Met |
|---|---:|---:|---:|---:|---:|---|
| **Deterministic (`1e-7`)** â˜… best overall | 0.0000 | 0.0140 | **0.0140** | 25 | 0.580 | ref |
| Plain | 0.0000 | 0.4655 | 0.4655 | 100 000 | 1.359 | 0/3 |
| EyeboxAware (default / Phase H) | 0.0000 | 0.0218 | 0.0218 | 1 375 [1 100â€“1 700] | 0.810 | 3/3 |
| Guided (J3) | 0.0000 | 0.0252 | 0.0252 | 1 589 [1 239â€“1 939] | 0.895 | 3/3 |
| M3 BeamAdjoint | 0.0101 | 0.0112 | 0.0213 | **400** (3.97Ã— vs J3) | 0.249 | 3/3 |
| **M3 GuideAdjoint (pilot=64)** â˜… best stochastic | 0.0049 | 0.0108 | **0.0157** | **464** (3.42Ã— vs J3) | 0.421 | 3/3 |

**1 % uniformity CV (Sobol, batch = 64 rays):**
| Method | Build (s) | Trace (s) | Total (s) | Rays (med [range]) | Unif CV SE % | Met |
|---|---:|---:|---:|---:|---:|---|
| Plain | 0.0000 | 0.2923 | 0.2923 | 65 536 | 2.000 | 0/3 |
| EyeboxAware (default / Phase H) | 0.0000 | 0.0302 | 0.0302 | 1 920 [1 728â€“2 432] | 0.984 | 3/3 |
| Guided (J3) | 0.0000 | 0.0447 | 0.0447 | 2 112 [2 112â€“2 688] | 0.988 | 3/3 |
| M3 BeamAdjoint | 0.0101 | 0.0165 | 0.0266 | **512** (4.13Ã— vs J3) | 0.369 | 3/3 |
| **M3 GuideAdjoint (pilot=64)** â˜… best | 0.0049 | 0.0163 | **0.0213** | **576** (3.67Ã— vs J3) | 0.453 | 3/3 |

### 1b. 2-D facet array
**1 % efficiency / map RMS (batch = 25 rays):**
| Method | Build (s) | Trace (s) | Total (s) | Rays (med [range]) | Meas RMS % | Met |
|---|---:|---:|---:|---:|---:|---|
| **Deterministic (`1e-7`)** â˜… best overall | 0.0000 | 0.0016 | **0.0016** | 25 | 0.112 | ref |
| Plain | 0.0000 | 0.3003 | 0.3003 | 100 000 | 6.932 | 0/3 |
| EyeboxAware (default / Phase H) | 0.0000 | 0.6004 | 0.6004 | 100 000 | 1.904 | 0/3 |
| Guided (J3) | 0.0000 | 0.4586 | 0.4586 | 99 989 | 1.841 | 0/3 |
| M3 BeamAdjoint | 0.0183 | 0.1568 | 0.1751 | **5 350** (>18.7Ã— vs J3) | 0.936 | 3/3 |
| **M3 GuideAdjoint (pilot=64)** â˜… best stochastic | 0.0013 | 0.0537 | **0.0549** | **2 364** (>42Ã— vs J3) | 0.943 | 3/3 |

**1 % uniformity CV (Sobol, batch = 64 rays):**
| Method | Build (s) | Trace (s) | Total (s) | Rays (med [range]) | Unif CV SE % | Met |
|---|---:|---:|---:|---:|---:|---|
| Plain | 0.0000 | 0.2493 | 0.2493 | 65 536 | 2.989 | 0/3 |
| EyeboxAware (default / Phase H) | 0.0000 | 0.3790 | 0.3790 | 65 536 | 1.076 | 0/3 |
| Guided (J3) | 0.0000 | 0.3122 | 0.3122 | 61 248 [46 848â€“61 568] | 1.000 | 3/3 |
| M3 BeamAdjoint | 0.0183 | 0.0190 | 0.0373 | **512** (119.6Ã— vs J3) | 0.333 | 3/3 |
| **M3 GuideAdjoint (pilot=64)** â˜… best | 0.0013 | 0.0201 | **0.0214** | **576** (106.3Ã— vs J3) | 0.348 | 3/3 |

### 1c. 2-D expansion plate
**1 % efficiency / map RMS (batch = 25 rays):**
| Method | Build (s) | Trace (s) | Total (s) | Rays (med [range]) | Meas RMS % | Met |
|---|---:|---:|---:|---:|---:|---|
| **Deterministic (`1e-6`)** â˜… best overall | 0.0000 | 0.0024 | **0.0024** | 25 | 0.099 | ref |
| Plain | 0.0000 | 0.4365 | 0.4365 | 100 000 | 1.330 | 0/3 |
| EyeboxAware (default / Phase H) | 0.0000 | 0.0218 | 0.0218 | 2 250 [1 950â€“2 350] | 0.429 | 3/3 |
| Guided (J3) | 0.0000 | 0.0212 | 0.0212 | 2 364 [2 164â€“2 414] | 0.662 | 3/3 |
| M3 BeamAdjoint | 0.0021 | 0.0115 | 0.0136 | **400** (5.91Ã— vs J3) | 0.226 | 3/3 |
| **M3 GuideAdjoint (pilot=64)** â˜… best stochastic | 0.0024 | 0.0106 | **0.0130** | **464** (5.09Ã— vs J3) | 0.059 | 3/3 |

**1 % uniformity CV (Sobol, batch = 64 rays):**
| Method | Build (s) | Trace (s) | Total (s) | Rays (med [range]) | Unif CV SE % | Met |
|---|---:|---:|---:|---:|---:|---|
| Plain | 0.0000 | 0.2798 | 0.2798 | 65 536 | 3.768 | 0/3 |
| EyeboxAware (default / Phase H) | 0.0000 | 0.0203 | 0.0203 | 2 816 [2 624â€“3 264] | 0.988 | 3/3 |
| Guided (J3) | 0.0000 | 0.0218 | 0.0218 | 2 944 [2 944â€“3 328] | 0.992 | 3/3 |
| M3 BeamAdjoint | 0.0021 | 0.0144 | 0.0165 | **512** (5.75Ã— vs J3) | 0.245 | 3/3 |
| **M3 GuideAdjoint (pilot=64)** â˜… best | 0.0024 | 0.0100 | **0.0124** | **576** (5.11Ã— vs J3) | 0.225 | 3/3 |

### 1d. Polarized H2 40-facet array (Sobol, batch = 64, min 8 batches; 1 % and 0.2 % targets)
M1 ControlMap build: `0.0427 s`; M1 Adjoint build: `0.0096 s`.
| Target | Method | Rays (med) | Trace (s) | Total (s) | Eff SE % | Map RMS % | Unif CV SE % | Var/ray (eff) | Var/ray (map) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| map RMS 1 % | **EyeboxAware pol** â˜… best wall | 1 344 | 0.0274 | **0.0274** | â€” | 0.977 | 0.981 | â€” | 1.282e-1 |
| map RMS 1 % | Guided (J3) pol | 1 664 | 0.0579 | 0.0579 | â€” | 0.980 | 0.938 | â€” | 1.583e-1 |
| map RMS 1 % | M2 CV alone | 512 | 0.0098 | 0.0526 | 0.0300 | 0.071 | 0.064 | 1.006e-5 | 2.589e-4 |
| map RMS 1 % | M3 alone | 512 | 0.0201 | 0.0297 | â€” | 0.437 | 0.429 | â€” | 9.799e-3 |
| map RMS 1 % | M3 + M2 CV | 512 | 0.0197 | 0.0720 | 0.0048 | 0.011 | 0.009 | 2.611e-7 | 6.523e-6 |
| unif CV 1 % | EyeboxAware pol | 1 408 | 0.0298 | 0.0298 | â€” | 1.004 | 0.978 | â€” | 1.225e-1 |
| unif CV 1 % | Guided (J3) pol | 1 600 | 0.0584 | 0.0584 | â€” | 1.003 | 0.985 | â€” | 1.610e-1 |
| unif CV 1 % | M2 CV alone | 512 | 0.0101 | 0.0529 | 0.0300 | 0.071 | 0.064 | 1.006e-5 | 2.589e-4 |
| unif CV 1 % | **M3 alone** â˜… best wall | 512 | 0.0198 | **0.0294** | â€” | 0.437 | 0.429 | â€” | 9.799e-3 |
| unif CV 1 % | M3 + M2 CV | 512 | 0.0194 | 0.0718 | 0.0048 | 0.011 | 0.009 | 2.611e-7 | 6.523e-6 |
| map RMS 0.2 % | EyeboxAware pol | 37 952 | 0.7564 | 0.7564 | â€” | 0.200 | 0.204 | â€” | 1.516e-1 |
| map RMS 0.2 % | Guided (J3) pol | 40 000 | 0.8462 | 0.8462 | â€” | 0.200 | 0.205 | â€” | 1.597e-1 |
| map RMS 0.2 % | **M2 CV alone** â˜… best wall | 512 | 0.0098 | **0.0525** | 0.0300 | 0.071 | 0.064 | 1.006e-5 | 2.589e-4 |
| map RMS 0.2 % | M3 alone | 2 624 | 0.0997 | 0.1093 | â€” | 0.199 | 0.187 | â€” | 1.030e-2 |
| map RMS 0.2 % | M3 + M2 CV | 512 | 0.0189 | 0.0713 | 0.0048 | 0.011 | 0.009 | 2.611e-7 | 6.523e-6 |
| unif CV 0.2 % | EyeboxAware pol | 39 360 | 0.7958 | 0.7958 | â€” | 0.196 | 0.200 | â€” | 1.512e-1 |
| unif CV 0.2 % | Guided (J3) pol | 42 880 | 0.9069 | 0.9069 | â€” | 0.195 | 0.200 | â€” | 1.578e-1 |
| unif CV 0.2 % | **M2 CV alone** â˜… best wall | 512 | 0.0099 | **0.0526** | 0.0300 | 0.071 | 0.064 | 1.006e-5 | 2.589e-4 |
| unif CV 0.2 % | M3 alone | 2 432 | 0.0945 | 0.1040 | â€” | 0.208 | 0.197 | â€” | 1.047e-2 |
| unif CV 0.2 % | M3 + M2 CV | 512 | 0.0194 | 0.0717 | 0.0048 | 0.011 | 0.009 | 2.611e-7 | 6.523e-6 |

Note on 0.2 %: M2 CV alone already reaches 0.071 % RMS at the 8-batch minimum (512 rays), so it still beats M3+M2 in wall clock at 0.2 % (52.5 ms vs 71.3 ms). M3+M2 delivers **38.5Ã— lower efficiency var/ray** and **39.7Ã— lower map var/ray** than M2 CV alone (0.011 % RMS at 512 rays), overtaking M2 CV alone in wall clock below ~0.05 % target. Meanwhile M3 alone beats EyeboxAware by **6.9â€“7.6Ã—** and J3 by **7.7â€“8.7Ã—** at 0.2 %.

## 2. Unbiasedness (256-seed tests, all <= 3.0 SE)
| Scene | Mode / Metric | Worst / Total Bias (SE) |
|---|---|---:|
| 40-facet array | Scalar | 1.39 SE |
| 40-facet array | Stokes S0 | 1.55 SE |
| 40-facet array | Stokes S1 / S2 / S3 | 0.55 / 0.45 / 1.01 SE |
| 2-D expansion plate | Scalar | 2.90 SE |
| 2-D expansion plate | Stokes S0 | 2.90 SE |
| 2-D expansion plate | Stokes S1 / S2 / S3 | 0.06 / 0.26 / 0.73 SE |
| Adversarial 8-facet (`max_splits=2`) | Scalar | 1.18 SE |
| M3 + M2 CV 8-facet | Stokes S0 | 2.69 SE |

## 3. Splitting Statistics & Peak Stack Memory
| Scene | Mean splits/ray | Max splits/path | Peak pending stack | Cap hits |
|---|---:|---:|---:|---:|
| 40-facet array (scalar) | 1.00 | 1 | 51 (~8.2 KB) | 0 |
| 2-D facet array (scalar) | 1.00 | 1 | 15 (~2.4 KB) | 0 |
| 2-D expansion plate (scalar) | 1.00 | 1 | 6 (~1.0 KB) | 0 |
| Polarized H2 40-facet (CV) | 1.00 | 1 | 71 (~15.9 KB) | 0 |
| Adversarial 8-facet (`max_splits=2`, 256 seeds) | 15.10 | 15 | 30 (~4.8 KB) | 3 780 |

## 4. No Regressions: A/B Against `main` at `03b6244` (release, median of 3)
| Benchmark | `03b6244` | M3 branch | Delta |
|---|---:|---:|---:|
| Deterministic scalar (H2 40-facet, 25 rays, `1e-6`) | 6.04 ms | 5.89 ms | âˆ’2.5 % |
| Deterministic polarized (H2 40-facet, 25 rays, `1e-6`) | 10.88 ms | 10.69 ms | âˆ’1.7 % |
| EyeboxAware roulette scalar (H2 40-facet, 2 048 rays) | 24.95 ms | 25.14 ms | +0.8 % |
| EyeboxAware roulette polarized (H2 40-facet, 2 048 rays) | 31.79 ms | 31.21 ms | âˆ’1.8 % |
| Plain draw (expansion plate, rays/s) | 902.5 k/s | 922.5 k/s | +2.2 % |
| EyeboxAware (expansion plate, rays/s) | 735.3 k/s | 720.5 k/s | âˆ’2.0 % |
| Deterministic (expansion plate, rays/s) | 759.9 k/s | 796.2 k/s | +4.8 % |

Bit-identical outputs verified by:
- `crates/taffeta-waveguide/tests/ledger.rs::the_scalar_ledgers_are_bit_identical_to_the_recorded_ones`
- `crates/taffeta-waveguide/tests/ledger.rs::the_polarized_trace_is_bit_identical_to_the_recorded_one`
- `crates/taffeta-waveguide/tests/control_variates.rs::cv_loop_matches_polarized_loop_bit_for_bit`

## 5. `TraceConfig` API Preserved (`Tracer::with_weight_window`)
Moved `weight_window: Option<&'a WeightWindowConfig>` onto `Tracer<'a>` via `Tracer::with_weight_window(&'a WeightWindowConfig)` (mirroring `Tracer::with_guide(&'a RouletteGuide)`). `TraceConfig` is completely unchanged, keeps all-`Copy` fields, and all three previously touched test files (`facet_array.rs`, `roulette_deep.rs`, `roulette_expander.rs`) have been reverted to zero diff.

## Gate
`cargo fmt --all --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `RUSTDOCFLAGS='-D warnings' cargo doc --workspace --no-deps`, `cargo check -p taffeta-py`, and `cargo test --workspace` (1 101 passed, 0 failed, 66 ignored) all clean.

