# Incidence-aware reweighting and detector Stokes optimization

## Attribution

The original comparison against `d5b98f6` found that the trace accounts for
436 µs of the 484 µs median build increase on the eight-facet Signature
fixture and 141 µs of the 148 µs increase on 40 facets. The isolated pack
increase was 21 µs and 4 µs, respectively. These are medians from distinct
batches. [Previous timing report](reweight-perf-report.md)

- Scalar tracing records the observed weight summary and adds the exact
  cosine, side and weight to the sorted signature. `Context::cos_i` evaluates
  a dot product and clamp. Scalar incidence keys use the resulting bits
  directly, so cosine binning contributes no time here. The unmerged tracer
  clones and updates both the public and incidence exponent vectors.
  Signature merging instead clones, compares and hashes the incidence
  exponents as part of the arrangement key. Extra distinct histories can
  also require more geometry work. Sharing the vector across the worklist
  entries, index and pop path isolates the cost of those deep copies.
- Packing hashes each delivered query, checks conflicting defaults,
  reconstructs the traced power and groups query-indexed monomials before
  clipping polygons into cells. The pretraced batches isolate this work.
  Compact storage retains these checks and groupings while removing the
  duplicate event membership set and per-query `EventKey` copies.
- Scalar evaluation uses stored weights and makes zero coating calls. Its
  baseline validates the design, looks up the override for every incidence
  query and allocates a weight vector indexed by query. Compaction resolves
  each public override once through a public-event index, keeps incidence
  extras only where the default differs from the public representative, and
  preserves the number and order of products and cell updates. The Weights
  prototype isolates this weight-preparation and lookup cost from the sparse
  monomial loop.
- The polarized evaluator already interns coating queries by surface and
  region, quantized cosine, side and complex media indices. It solves the
  active coating once per query per wavelength and uses a prefix tree for
  repeated Jones products. No coating call was added by incidence-aware
  scalar reweighting. The polarized and native M1c evaluators were unchanged.
- Stokes deposit localizes each hit, computes detector-transverse axes,
  projects the complex field, forms Stokes and rescales to the traced S0.
  The closed-form prototype isolates the general 3-D axis construction from
  field projection, binning and deposition. The 366-hit fixture has 13 exact
  directions, with 262 hits repeating the preceding direction and 272 hitting
  the near-normal axis case. Direction reuse is promising on this fixture;
  continuously varying point clouds can have a lower cache hit rate.

Windows Performance Recorder denied CPU sampling (`0xc5585011`). The
attribution uses the existing stage timers, controlled code variants and
separate diagnostic counts. It cannot resolve separate times for a dot
product, a hash operation and an allocation in the production trace.

The eight-facet Signature trace had 438 interactions and 424 arrangement
pops. In an earlier untimed diagnostic build, medians of its existing
internal counters over nine processes were 1,114 µs for interaction and
dispatch, 918 µs for visibility and 75 µs for overlay. With history sharing
they were 1,034 µs, 896 µs and 76 µs, with the same interaction and
arrangement counts. These counters include their respective function work and
instrumentation. The controlled measurements below are the basis for the
speedup estimates. Code placement also shifts unrelated timings by roughly
5–6% between builds (for example, identical evaluation code differed by 6%
between the Weights and Share builds), so small single-stage deltas need the
paired interleaved measurements below.

## Candidates

| Candidate | Expected gain | Exactness risk | Effort |
|---|---|---|---|
| Store only extra defaults and resolve overrides at public event indices | Large evaluation and retained-byte savings on facet fixtures, little effect on trace | Low when conflicts are validated using the original query and packed multiplication order is preserved | Low |
| Delay trace-side incidence storage until a key has multiple angles | Could recover the unmerged vector allocation and much of the single-angle working set | High. Late promotion must preserve earlier observations, same-query conflicts and merges that already happened. A single observed angle can still have conflicting weights | High |
| Intern exact cosine or full observations in trace-scoped IDs | Potentially less merge hashing and signature copy traffic, with a new hash lookup per observed branch | Low for exact bits and unchanged ordering. Coarser cosine bins could conflate valid defaults or cause false conflict refusals | Medium |
| Split observation fields into arrays, reuse monomial scratch, or inline short vectors | Some pack and allocation savings. Pack accounts for a small fraction of total build time. Inline capacity would increase live beam size, and typical delivered histories have 8–11 distinct terms | Low if key order and reduction order stay fixed | Low to medium |
| Precompute dense scalar weights, optimize sparse loop or add SIMD | Dense weights remove lookup work now. Additional SIMD gain is likely small on short products and indirect cell scatters | Low for lookup changes. SIMD reassociation or fused multiply-add can change results | Low for dense weights, high for SIMD |
| Deduplicate coating responses | No scalar gain. Polarized already shares each interned query across branches, so further savings need repeated physical material and coating inputs across region keys | Medium. A valid cache key needs wavelength, active coating and media as well as angle and side. Cross-design response caching also needs a stable coating identity and semantics | Medium to high |
| Use the closed-form detector-axis rotation and exact direction reuse | Saves general 3-D axis arithmetic. Caching can skip frame transforms and normalization on repeated directions | Low with the existing antipodal convention, full direction bits and the original S0 assignment | Low |
| Skip transport at exact detector normal | Small incremental saving when using the near-normal branch or a cache. Stokes still needs detector-axis projection | Low for an exact match. A broad near-normal threshold changes S1–S3 | Low |
| Share Signature history across worklist bookkeeping | Saves full-vector copies on insertion and pop, especially on the eight-facet Signature fixture | Low. Content-based hashing and equality and overlay order stay the same | Low |
| Memoize extending a Signature at an optical hit | Can reuse identical sorted history and hash work across arrangement pieces | Medium. Reuse must key the entire observation including side and weight, since interaction results can depend on position | Medium |
| Transform Stokes through a cached 4×4 Mueller/2×2 basis rotation instead of reprojecting the field | Could remove most of the remaining Stokes deposit overhead after axis reuse | Medium. The hit basis and detector basis must agree to round-off; basis reconstruction or cached rotation coefficients need an exactness proof | Medium |
| Replace the public-event hash map with sorted events or a short linear table | Could cut retained scalar-table bytes further on small event sets | Low. Lookup order is unchanged; linear search could cost evaluation time when the design has many events | Low |

## Prototypes

Three prototypes were built from `891c48a` with no feature or runtime flags.
The branch tip contains all three:

- **Axes**: closed-form detector-axis rotation in `eyebox.rs` plus a
  16-entry direct-mapped cache keyed by all three exact direction bit patterns.
- **Weights**: compact scalar table in `beam/reweight.rs`: public events map
  to default-weight indices, only non-default incidence defaults are stored
  as extras, and term indices are remapped to the compact weight slots.
- **Share**: `MergeKey.signature_exponents` becomes
  `Rc<Vec<(SignatureEvent, u32)>>`, sharing immutable history across
  worklist clones while keeping content-based `Hash` and `PartialEq`.

### Method

The baseline is `891c48a`. Both revisions used release mode on the same AMD
Ryzen 9 5950X, Windows 11 build 26300.10251, Rust 1.100.0 on MSVC, and
`RAYON_NUM_THREADS=1`. Each block ran nine fresh processes per revision with
pair order alternating AB and BA. On the shared host each process was pinned
to logical CPU 31 with high priority immediately after launch so unrelated
workloads did not contaminate individual batches; both revisions received the
same treatment. Values are medians over the nine processes, and ratios use
unrounded medians. The harness warms each operation once and times a fixed
batch per sample, as before.

### Scalar evaluation

Microseconds per design. The × column is variant/baseline median in that
variant's paired block. Share also shows `[min, max]` across its samples.

| Fixture | Policy | Baseline | Axes (×) | Weights (×) | Share [min, max] (×) |
|---|---|---:|---:|---:|---:|
| 40 mirrors | None | 2.198 | 2.282 (1.041) | 1.664 (0.759) | 1.669 [1.646, 1.777] (0.759) |
| 40 mirrors | Signature | 2.287 | 2.268 (0.984) | 1.533 (0.669) | 1.542 [1.513, 1.596] (0.674) |
| 8 facets | None | 2.764 | 2.714 (0.980) | 1.296 (0.467) | 1.373 [1.361, 1.399] (0.497) |
| 8 facets | Signature | 2.723 | 2.687 (0.977) | 1.289 (0.470) | 1.408 [1.373, 1.425] (0.517) |
| 40 facets | None | 1.687 | 1.667 (0.992) | 1.188 (0.711) | 1.189 [1.162, 1.217] (0.705) |
| 40 facets | Signature | 1.636 | 1.635 (0.996) | 1.166 (0.706) | 1.195 [1.184, 1.259] (0.731) |

The Axes-only blocks moved scalar evaluation rule-out noise only (0.98–1.04).
Weights reduces evaluation by 47–53% on the facet fixtures, 70–73% on 40
facets and 24–33% on the cascade. Share has identical evaluation code to
Weights; its 5–9% shift on eight facets is the build-to-build code-placement
effect noted above. The three-wavelength scalar sweep follows the same
pattern: Share evaluation on the None fixtures moved from 8.252 to 4.210 µs
(0.510×) on 40 mirrors, 8.305 to 4.229 µs (0.509×) on eight facets and 5.045
to 3.588 µs (0.711×) on 40 facets; the Signature rows moved by 0.684×,
0.509× and 0.725× respectively.

### Scalar construction and retained storage

Final Share build, trace and pack are medians in µs (ratio to `891c48a`).
Queries, public events and extra defaults describe the compact table shape.

| Fixture | Policy | Build baseline → Share, µs (B/A) | Trace baseline → Share, µs (B/A) | Pack baseline → Share, µs (B/A) | Queries / events / extras | Table bytes baseline → Share |
|---|---|---:|---:|---:|---:|---:|
| 40 mirrors | None | 407.36 → 405.03 (0.994) | 374.94 → 373.03 (0.995) | 25.74 → 25.41 (0.987) | 26 / 26 / 0 | 6,328 → 5,272 |
| 40 mirrors | Signature | 478.95 → 464.78 (0.970) | 444.03 → 432.38 (0.974) | 27.57 → 26.81 (0.972) | 26 / 26 / 0 | 6,328 → 5,272 |
| 8 facets | None | 1,440.23 → 1,401.41 (0.973) | 1,383.72 → 1,353.09 (0.978) | 48.25 → 47.02 (0.974) | 54 / 15 / 2 | 8,808 → 6,536 |
| 8 facets | Signature | 2,418.74 → 2,287.70 (0.946) | 2,343.19 → 2,217.31 (0.946) | 51.25 → 50.14 (0.978) | 54 / 15 / 2 | 8,808 → 6,536 |
| 40 facets | None | 1,030.31 → 1,019.46 (0.990) | 1,011.99 → 1,003.68 (0.992) | 15.26 → 14.52 (0.951) | 25 / 12 / 9 | 4,024 → 3,112 |
| 40 facets | Signature | 1,107.03 → 1,085.14 (0.980) | 1,089.69 → 1,067.74 (0.980) | 14.93 → 14.26 (0.955) | 25 / 12 / 8 | 4,024 → 2,984 |

Weights reduced the packed stage by roughly 1–5% on the facets, but trace is
unchanged by construction and its small movements (up to ~4%) are code
placement. Share adds the real trace/build saving on Signature fixtures:
eight-facet Signature trace falls 5.4%, 40-facet Signature 2.0% and cascade
Signature 2.6%, while the unmerged None path stays within noise. The compact
table retains every conflict check, reconstruction check, cell entry and
multiplication order: 40, 66 and 16 cell entries are unchanged (the
eight-facet table grew from 54 to 66 cells when incidence queries were
introduced, not by this prototype). Equal defaults share a slot even when
their incidence cosines differ. Byte estimates use inline size, vector
capacities and usable hash capacity times entry size, excluding hash control
bytes, unused buckets, allocator overhead and scratch storage, so the same
accounting as the previous report. The Weights/Share layout removes 17–26% of
the baseline bytes; it still retains the exact multi-angle history that
`d5b98f6` did not have.

### Detector Stokes deposit

The 40-facet point fixture uses 321 scalar hits and 366 polarized hits.

| Operation | Baseline | Axes | Weights | Share | Share/Baseline |
|---|---:|---:|---:|---:|---:|
| Point trace, scalar, 321 hits (µs) | 1,510.5 | 1,498.6 | 1,512.6 | 1,521.1 | 1.007 (noise) |
| Point trace, polarized, 366 hits (µs) | 2,485.6 | 2,484.4 | 2,492.4 | 2,482.9 | 0.999 |
| Deposit scalar, 321 hits (µs) | 2.712 | 2.695 | 2.685 | 2.699 | 0.995 |
| Deposit Stokes, 366 hits (µs) | 9.709 | 8.137 | 8.065 | 8.133 | 0.838 |

Axes alone accounts for the 16% Stokes deposit reduction
(0.84×): the closed-form 3-D-to-2-D rotation removes the general Rodrigues
axis construction and the direction cache removes repeated frame transforms
and normalization on the 13 directions. Weights and Share do not touch this
path; their 8.07–8.13 µs values show the cache is stable. Against `d5b98f6`'s
3.9 µs deposit in the original report, the optimized path is still about
2.1×: the detector-frame model necessarily projects the complex field onto
two new transverse axes, forms Stokes and rescales it per hit, and then
deposits it. The old path did not do that reconstruction. The scalar S0 map
is unchanged: the Stokes path still assigns `stokes.s0 = hit.stokes.s0` with
the original bits and deposits it with the same binning weights. The Rust
probe stays `[1.0000000000000002, -1.0000000000000002, 0.0, 0.0]`, and the
Malus and orthogonal-pair tests pass unchanged.

### Net effect against `d5b98f6`

Combining the paired ratios above with the original report's `891c48a/d5b98f6`
ratios puts scalar build at roughly 1.03–1.21× `d5b98f6` (down from
1.04–1.27×), scalar evaluation at roughly 0.68–0.96× (down from 1.31–1.78×),
and retained table bytes at roughly 1.05–1.25× (down from 1.26–1.68×).
The remaining build and byte overhead is the price of exact per-incidence
history; the evaluation regression is fully recovered and inverted.

## Recommendation

Land all three prototypes as currently present on the branch:

1. **Weights** is the highest-value change. It cuts scalar evaluation by
   30–53% with zero coating calls and 17–26% of retained table bytes, while
   preserving the exact validation checks, product order, depth-sweep errors
   and S0 results. Its risk is low and the format change is internal to
   `ScalarReweightTable`.
2. **Share** is a small, low-risk exactness-neutral win on the Signature
   fixtures (3–5% trace/build) with no behavior change: `Rc` hashes and
   compares by content, and overlay order is unchanged. It is worth keeping
   because Signature traces dominate the remaining build gap.
3. **Axes** removes 16% of the Stokes deposit overhead with a deterministic
   exact-direction cache and closed-form rotation. The absolute saving is
   modest (about 1.6 µs per 366-hit batch, well under 1% of the point trace),
   but the risk is low and the existing probe, Malus, orthogonal-pair and S0
   checks all pass. The cache only affects performance; axis results are
   keyed by the exact direction bits and the frame is fixed per accumulate call.

Do not add quantized cosine keys, delayed multi-angle promotion or SIMD
reassociation without a stronger requirement: the measurements attribute the
remaining trace cost to exact history bookkeeping and geometry, and the
remaining Stokes cost to detector-frame field projection rather than axis
construction. If further work is wanted after this, the cheapest candidates
are replacing the small public-event hash map with sorted/linear events for
bytes, and a cached Mueller or 2×2 basis rotation for the residual Stokes
deposit; both need an explicit exactness check before landing.

## Verification gate

- Exactness (release `beam_reweight`): depth sweep 10..14 matches full retrace
  for both merge policies: maximum cell errors `1.73e-18` (None),
  `3.64e-17` (Signature), spectral XYZ `2.60e-18`; conflict refusal test
  passes; polarized reweight matches all six states to `1e-12`.
- Stokes (release `polarized`): probe
  `[1.0000000000000002, -1.0000000000000002, 0.0, 0.0]`; alignment and
  Malus/orthogonal-pair tests pass.
- `cargo fmt --all --check`: passed with no output.
- `cargo clippy --workspace --all-targets -- -D warnings`: finished clean.
- `cargo test --workspace`: 1,231 passed, 0 failed, 80 ignored (including the
  ignored `reweight_incidence_perf` harness).
- `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps`: generated all
  docs with no warnings.
- `cargo check -p taffeta-py`: finished clean.
