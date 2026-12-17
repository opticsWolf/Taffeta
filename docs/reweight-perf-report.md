# Incidence-aware reweighting and detector Stokes performance

## Verdict

Incidence-aware scalar tables took 4–27% longer to build and retained an estimated 26–68% more bytes. Per-design evaluation rose by 31–78% on the facet fixtures, or about 0.37–1.14 µs, and stayed within 2% on the cascade. The three-wavelength scalar sweep followed the same pattern. Polarized and native M1c spectral table sizes matched, and their median build and evaluation times stayed within 9%. On the 40-facet fixture, detector-frame Stokes deposit added 5.18 µs for 366 hits (14.2 ns per hit) to a polarized point trace of about 2.33 ms. The polygon beam traces rose by 2.5–3.2%, and the point trace medians stayed within 1%.

## Method

A is `d5b98f6` and B is `acb5f6b`. Both ran on the same AMD Ryzen 9 5950X (16 cores, 32 logical processors), with 32 GiB RAM and Windows 11 Pro build 26300. Both used Rust 1.100.0, `x86_64-pc-windows-msvc`, Cargo's release profile, and `RAYON_NUM_THREADS=1`. A used a Git archive in a temporary directory with its own Cargo target. B used the benchmark branch checkout with its own target. The two builds used the same ignored test body, appended to A's existing fixture file. Timing used nine fresh processes per revision with pair order alternating AB and BA. Each process warmed each operation once, then timed a fixed batch and divided elapsed time by batch size. Build times include dropping the returned table, as do evaluation times for the returned map. Tables and input designs were prepared outside evaluation timing. Values are median [min, max] and B/A uses the unrounded medians.

The table benchmarks reused the existing 40-mirror cascade, the depth-sweep 8-facet fixture, and the 40-facet SiO₂ gradient fixture. All table and polygon beam traces used depth 14, zero cutoff, and a 40 × 4 table grid. The depth limit applies to the cascade as well, so only its initial mirrors can contribute. Scalar designs set traced fixture reflectance and transmittance events to 0.12 and 0.88 respectively. Jones evaluation used linear s, default coatings for the cascade and 8-facet fixtures, and a 0.12 ideal splitter replacement on the 40-facet fixture. The polarized table builder follows its own prefix-tree trace under both requested merge settings. M1c spectral uses a shared polarized table for these non-dispersive scenes, with 460, 532 and 625 nm weighted 0.3, 0.5 and 0.2. The scalar wavelength sweep builds a scalar table at each of those same wavelengths, evaluates the three designs and sums weighted delivered power.

The polygon solver supplies the beam trace measurements. The 40-facet point solver separately exercises the changed `Eyebox::accumulate` API. It traced a central ray with seed 23, depth 60 and cutoff 1e-6. Deposit timing reused the resulting hit batch and the preallocated grid. Both commits delivered the same hit counts for each point trace mode.

Cell entries are stored sparse overlap entries. Byte estimates came from a separate untimed inspection of each table's inline size plus owned vector capacities times element sizes, including nested region vectors. For the scalar event set, the estimate counts usable capacity times key size. It excludes hash control bytes, unused hash buckets, allocator overhead, scratch buffers and shared scene/coating allocations. All other owned table storage, including the M1c sample vector and boxed inner table, is included. The scalar sweep also counts its outer vector header. The benchmark's last size column reports inline bytes before this separate capacity accounting.

Build with `cargo test --release -p taffeta-waveguide --test beam_reweight --no-run` and run each printed executable with `reweight_incidence_perf --exact --ignored --nocapture`. The timing batches and fixture parameters are in `crates/taffeta-waveguide/tests/beam_reweight.rs`.

### Scalar

| Fixture | Policy | Build A → B, µs | B/A | Evaluate A → B, µs/design | B/A | Cell entries A → B (B/A) | Table bytes A → B (B/A) |
|---|---|---:|---:|---:|---:|---:|---:|
| 40 mirrors | None | 369.306 [361.941, 383.094] → 391.988 [376.819, 408.794] | 1.061× | 2.151 [2.111, 2.257] → 2.120 [2.066, 2.177] | 0.986× | 40 → 40 (1.000×) | 5,024 → 6,328 (1.260×) |
| 40 mirrors | Signature | 400.128 [395.244, 418.925] → 453.672 [439.522, 472.738] | 1.134× | 2.135 [2.099, 2.195] → 2.167 [2.145, 2.182] | 1.015× | 40 → 40 (1.000×) | 5,024 → 6,328 (1.260×) |
| 8 facets | None | 1182.319 [1173.906, 1185.956] → 1318.159 [1309.772, 1354.881] | 1.115× | 1.483 [1.463, 1.508] → 2.593 [2.563, 2.611] | 1.748× | 54 → 66 (1.222×) | 5,232 → 8,808 (1.683×) |
| 8 facets | Signature | 1765.581 [1723.975, 1782.438] → 2249.928 [2237.512, 2289.088] | 1.274× | 1.453 [1.409, 1.478] → 2.590 [2.542, 2.651] | 1.782× | 54 → 66 (1.222×) | 5,232 → 8,808 (1.683×) |
| 40 facets | None | 920.350 [903.703, 933.812] → 957.516 [953.862, 978.756] | 1.040× | 1.189 [1.153, 1.198] → 1.582 [1.560, 1.624] | 1.331× | 16 → 16 (1.000×) | 2,720 → 4,024 (1.479×) |
| 40 facets | Signature | 882.681 [866.612, 896.484] → 1030.831 [1017.850, 1044.037] | 1.168× | 1.179 [1.145, 1.353] → 1.545 [1.508, 1.557] | 1.311× | 16 → 16 (1.000×) | 2,720 → 4,024 (1.479×) |

### Scalar across three wavelengths

| Fixture | Policy | Build A → B, µs | B/A | Evaluate A → B, µs/design | B/A | Cell entries A → B (B/A) | Table bytes A → B (B/A) |
|---|---|---:|---:|---:|---:|---:|---:|
| 40 mirrors | None | 1094.106 [1075.206, 1182.891] → 1144.691 [1119.484, 1268.763] | 1.046× | 6.107 [6.018, 6.376] → 6.195 [6.103, 6.370] | 1.014× | 120 → 120 (1.000×) | 15,096 → 19,008 (1.259×) |
| 40 mirrors | Signature | 1189.534 [1180.681, 1224.312] → 1317.397 [1276.994, 1368.128] | 1.107× | 6.491 [6.442, 6.882] → 6.522 [6.488, 6.648] | 1.005× | 120 → 120 (1.000×) | 15,096 → 19,008 (1.259×) |
| 8 facets | None | 3581.253 [3535.528, 3622.488] → 3984.666 [3945.484, 4028.119] | 1.113× | 4.467 [4.349, 4.604] → 7.845 [7.721, 8.083] | 1.756× | 162 → 198 (1.222×) | 15,720 → 26,448 (1.682×) |
| 8 facets | Signature | 5155.688 [5095.734, 5353.456] → 6616.131 [6318.641, 6695.203] | 1.283× | 4.414 [4.287, 4.463] → 7.706 [7.633, 7.934] | 1.746× | 162 → 198 (1.222×) | 15,720 → 26,448 (1.682×) |
| 40 facets | None | 2754.016 [2722.213, 2779.378] → 2897.781 [2871.547, 2992.628] | 1.052× | 3.568 [3.487, 3.616] → 4.759 [4.590, 4.835] | 1.334× | 48 → 48 (1.000×) | 8,184 → 12,096 (1.478×) |
| 40 facets | Signature | 2672.944 [2631.162, 2686.406] → 3114.637 [3080.584, 3136.922] | 1.165× | 3.633 [3.474, 3.773] → 4.695 [4.587, 4.751] | 1.292× | 48 → 48 (1.000×) | 8,184 → 12,096 (1.478×) |

### Polarized

| Fixture | Policy | Build A → B, µs | B/A | Evaluate A → B, µs/design | B/A | Cell entries A → B (B/A) | Table bytes A → B (B/A) |
|---|---|---:|---:|---:|---:|---:|---:|
| 40 mirrors | None | 346.572 [343.659, 350.203] → 354.522 [346.828, 364.172] | 1.023× | 1.512 [1.495, 1.547] → 1.502 [1.491, 1.535] | 0.994× | 40 → 40 (1.000×) | 6,347 → 6,347 (1.000×) |
| 40 mirrors | Signature | 351.462 [345.203, 358.306] → 351.959 [349.728, 360.269] | 1.001× | 1.508 [1.408, 1.544] → 1.507 [1.470, 1.694] | 0.999× | 40 → 40 (1.000×) | 6,347 → 6,347 (1.000×) |
| 8 facets | None | 1343.859 [1328.197, 1355.819] → 1347.350 [1327.697, 1406.491] | 1.003× | 6.697 [6.604, 6.790] → 6.717 [6.662, 6.891] | 1.003× | 66 → 66 (1.000×) | 56,951 → 56,951 (1.000×) |
| 8 facets | Signature | 1337.328 [1320.844, 1356.956] → 1294.669 [1281.213, 1337.144] | 0.968× | 6.701 [6.623, 6.964] → 6.682 [6.632, 6.754] | 0.997× | 66 → 66 (1.000×) | 56,951 → 56,951 (1.000×) |
| 40 facets | None | 971.344 [965.212, 988.178] → 972.631 [958.984, 1172.044] | 1.001× | 4.100 [4.032, 4.293] → 4.089 [4.034, 4.188] | 0.997× | 16 → 16 (1.000×) | 21,839 → 21,839 (1.000×) |
| 40 facets | Signature | 975.072 [964.716, 987.878] → 973.600 [964.778, 1012.769] | 0.998× | 4.145 [4.056, 4.218] → 4.120 [4.030, 4.252] | 0.994× | 16 → 16 (1.000×) | 21,839 → 21,839 (1.000×) |

### M1c spectral polarized

| Fixture | Policy | Build A → B, µs | B/A | Evaluate A → B, µs/design | B/A | Cell entries A → B (B/A) | Table bytes A → B (B/A) |
|---|---|---:|---:|---:|---:|---:|---:|
| 40 mirrors | None | 348.288 [345.931, 370.431] → 354.556 [351.534, 359.791] | 1.018× | 25.518 [24.813, 26.902] → 25.474 [24.634, 26.813] | 0.998× | 40 → 40 (1.000×) | 6,443 → 6,443 (1.000×) |
| 40 mirrors | Signature | 352.691 [348.569, 365.347] → 353.941 [351.547, 361.650] | 1.004× | 25.203 [24.743, 26.061] → 25.551 [25.087, 28.586] | 1.014× | 40 → 40 (1.000×) | 6,443 → 6,443 (1.000×) |
| 8 facets | None | 1345.753 [1320.062, 1358.056] → 1337.722 [1333.694, 1363.916] | 0.994× | 42.923 [40.651, 44.062] → 41.887 [40.751, 45.619] | 0.976× | 66 → 66 (1.000×) | 57,047 → 57,047 (1.000×) |
| 8 facets | Signature | 1333.438 [1313.888, 1360.062] → 1301.197 [1264.944, 1318.866] | 0.976× | 42.098 [41.623, 43.658] → 41.802 [40.172, 43.225] | 0.993× | 66 → 66 (1.000×) | 57,047 → 57,047 (1.000×) |
| 40 facets | None | 971.278 [960.250, 986.394] → 973.178 [958.981, 986.775] | 1.002× | 27.221 [25.282, 30.379] → 26.466 [25.311, 30.452] | 0.972× | 16 → 16 (1.000×) | 21,935 → 21,935 (1.000×) |
| 40 facets | Signature | 981.522 [962.531, 996.628] → 976.981 [961.181, 998.831] | 0.995× | 26.086 [25.145, 29.308] → 28.398 [25.173, 29.897] | 1.089× | 16 → 16 (1.000×) | 21,935 → 21,935 (1.000×) |

## 40-facet trace and deposit

| Operation | A, µs | B, µs | B/A |
|---|---:|---:|---:|
| Polygon beam trace, scalar | 925.559 [918.966, 936.125] | 954.833 [951.333, 979.739] | 1.032× |
| Polygon beam trace, polarized | 944.870 [937.841, 953.444] | 968.380 [958.934, 985.666] | 1.025× |
| Point ray trace, scalar | 1408.420 [1399.397, 1433.309] | 1419.603 [1411.086, 1460.162] | 1.008× |
| Point ray trace, polarized | 2335.177 [2305.886, 2390.458] | 2327.738 [2321.442, 2349.334] | 0.997× |
| Eyebox deposit batch, scalar (321 hits) | 2.932 [2.878, 3.203] | 2.550 [2.510, 3.144] | 0.870× |
| Eyebox deposit batch, Stokes (366 hits) | 3.916 [3.838, 4.143] | 9.095 [8.979, 9.358] | 2.323× |

## Scalar build stages

| Fixture and policy | Operation | A, µs | B, µs | B/A |
|---|---|---:|---:|---:|
| 40 mirrors, None | Trace | 343.975 [336.488, 350.309] | 359.675 [346.919, 395.438] | 1.046× |
| 40 mirrors, None | Pack pretraced result | 21.648 [21.410, 23.489] | 24.673 [23.711, 26.200] | 1.140× |
| 40 mirrors, Signature | Trace | 377.403 [371.394, 381.331] | 405.856 [398.941, 430.472] | 1.075× |
| 40 mirrors, Signature | Pack pretraced result | 21.293 [20.813, 21.702] | 25.881 [25.468, 26.965] | 1.215× |
| 8 facets, None | Trace | 1147.909 [1138.206, 1161.769] | 1271.722 [1258.400, 1285.591] | 1.108× |
| 8 facets, None | Pack pretraced result | 32.382 [31.750, 34.295] | 44.989 [44.667, 46.614] | 1.389× |
| 8 facets, Signature | Trace | 1723.284 [1690.634, 1727.344] | 2159.109 [2118.494, 2188.209] | 1.253× |
| 8 facets, Signature | Pack pretraced result | 27.278 [26.376, 27.885] | 47.916 [44.993, 48.350] | 1.757× |
| 40 facets, None | Trace | 907.634 [895.316, 921.922] | 944.516 [937.972, 965.447] | 1.041× |
| 40 facets, None | Pack pretraced result | 9.828 [9.726, 10.058] | 14.028 [13.787, 14.627] | 1.427× |
| 40 facets, Signature | Trace | 871.494 [863.619, 889.056] | 1012.212 [1004.453, 1029.831] | 1.161× |
| 40 facets, Signature | Pack pretraced result | 9.832 [9.704, 9.898] | 13.734 [13.543, 13.869] | 1.397× |

## Attribution

The build-stage timings isolate the scalar trace from packing an already traced result. The eight-facet Signature trace accounts for roughly 436 µs of the 484 µs median build increase. The 40-facet Signature trace accounts for 141 µs of the 148 µs increase. The cascade Signature trace added 28 µs and packing added 4.6 µs in the isolated batches. Independent medians and the separate full build loop leave the remaining difference unassigned. The trace now maintains a second exponent vector containing incidence observations, and signature merging compares that history. Packing now hashes incidence queries and reconstructs and checks each detector beam's power. Those packing changes are visible even on the cascade, where the stored overlap count is constant.

In the prebuilt-table evaluation timing, the facet slowdown remains after removing both trace and packing from the measured operation. The evaluation loop expands overrides and defaults per incidence query instead of per public event, then accumulates the query-indexed monomials. The eight-facet table also visits 66 cell entries where it formerly visited 54. The 40-facet entry count stays at 16, which points to query/term processing for its extra evaluation time. The scalar wavelength sweep repeats the same evaluation for each wavelength.

The Stokes deposit measurement isolates the 5.18 µs increase to the accumulation path. That path converts the direction to detector coordinates, normalizes it, transports the transverse axes and reconstructs and rescales Stokes before deposition. The scalar deposit fell by 0.38 µs. Its loop now reuses a detector frame resolved before visiting the hits.
