# L2: tube uncertainty estimate, accuracy targets, Sobol tubes, parallel cost

Task `task_2e4f66152cc3`, first message 2026-12-13. Exported from the Orca inbox.

## worker_done: L2 light-level maps complete

2026-12-13T18:18:10Z · from `structworker_80e49f09-799d-4126-9f0a-479fcfd464e6` to `run:run_50cc0fa66d3a`

Implemented L2 light-level maps (curvature uncertainty estimate, synthetic accuracy targets, Sobol Delaunay tubes via spade, and parallel bit-identical rasterization meeting the 10% cost target).

git diff --stat:
 Cargo.lock                                    |   39 +-
 Cargo.toml                                    |    1 +
 NOTICE.md                                     |    1 +
 crates/taffeta-core/Cargo.toml                |    2 +
 crates/taffeta-core/src/irradiance/binning.rs |    2 +
 crates/taffeta-core/src/irradiance/mesh.rs    |  407 ++++++-
 crates/taffeta-core/src/irradiance/mod.rs     |   38 +
 crates/taffeta-core/src/irradiance/tubes.rs   | 1593 ++++++++++++++++++++++---
 crates/taffeta-core/tests/irradiance.rs       |  404 +++++++
 crates/taffeta-py/NOTICE.md                   |    1 +
 crates/taffeta-seq/src/analysis/irradiance.rs |   35 +-
 crates/taffeta-seq/tests/irradiance.rs        |  247 +++-
 12 files changed, 2454 insertions(+), 316 deletions(-)

API changes:
- IrradianceMap: added pub uncertainty: Option<Vec<f64>>, pub peak_uncertainty: Option<f64>, and pub fn corrected_values(&self) -> Option<Vec<f64>> (documented as a second-order estimate, not a bound; margins and fold tubes receive 0.0).
- RayTubes: added pub compute_uncertainty: bool (default false) and pub const fn with_uncertainty(mut self, enabled: bool) -> Self.
- TubeMesh: added pub fn delaunay(points: &[Vec2]) -> Result<Self> and pub fn delaunay_in_disc(points: &[Vec2], center: Vec2, radius: f64) -> Result<Self> using spade 2.15 (placed in taffeta-core so all TubeMesh constructors live together and future L3 waveguide Sobol tubes can reuse it).
- taffeta-seq: PupilPattern::Sobol now builds a Delaunay TubeMesh clipped to the pupil disc and works with RayTubes. Added spade rows to NOTICE.md and crates/taffeta-py/NOTICE.md.

Fit rule:
- Per-sheet CSR adjacency built from non-fold live tubes only. For each vertex, take its 1-ring distinct neighbours; widen to 2-ring when 1-ring has < 6 distinct neighbours; require >= 5 distinct neighbours (>= 6 points including self).
- Weighted least squares centred on vertex p0 in dimensionless scaled coordinates (u, v) = (p_k - p0) / s (s = RMS neighbour distance) with weights w(r) = 1 / (1 + r^2) (w = 1 at p0).
- Solved via complete diagonal-pivoted 6x6 LDL^T factorization; if any pivot <= 1e-10 * first_pivot (or non-finite / scale <= 1e-15), vertex is marked unfit (None) without guessing. Fold tubes, boundary margins, and tubes with any unfit corner get 0.0 uncertainty.

Sign check:
- Verified analytically and in exact_quadratic_sign_convention_and_zero_residual against f(x,y) = 20 + 0.5x - 0.3y - 1.2x^2 + 0.4xy - 0.8y^2: L(x) - f(x) = +1/2 sum_{i<j} lambda_i lambda_j e_ij^T H e_ij (negative at concave-down peaks where linear interpolation underestimates). Storing signed e = L - f in uncertainty makes corrected_values() = values - uncertainty reproduce exact quadratics to < 1e-11 (max_raw_err > 0.1, max_corr_err < 1e-11) and peak_uncertainty <= 0 at peaks.

Gaussian convergence (sigma=2 mm, peak 1 mm off-axis, hexapolar R=9 mm, rings 12/24/48/96):
- h=0.75000: bound=2.34e-2, peak_err=1.03e-2, corr_peak_err=1.37e-3 (86.7% closed), raw_rms=9.27e-3, corr_rms=1.07e-3
- h=0.37500: bound=5.86e-3, peak_err=2.71e-3, corr_peak_err=1.08e-4 (96.0% closed), raw_rms=2.32e-3, corr_rms=1.08e-4
- h=0.18750: bound=1.46e-3, peak_err=1.35e-3, corr_peak_err=6.06e-6 (99.6% closed), raw_rms=5.82e-4, corr_rms=1.20e-5
- h=0.09375: bound=3.66e-4, peak_err=3.48e-4, corr_peak_err=3.94e-7 (99.9% closed), raw_rms=1.50e-4, corr_rms=1.43e-6
- Log-log slopes: raw=1.983 (>= 1.8), corrected=3.181 (>= 2.6).

Flat-top with bore (h=0.5 mm, bore_r=3.70 mm, I=2.0):
- Edge placement: edge_x=3.7250 mm, edge_y=3.7750 mm, max edge_err=0.0750 mm (limit h/2=0.2500 mm).
- Bore interior (r < bore_r - h): RayTubes max=0.000000 (uncertainty 0.0); CloudInCell binning smears to 0.049591 (2.5% of I) at ~10 rays/cell.

Cubic fold (x -> x - x^3/48, fold at 2.6667 mm):
- folds.warn=true; two-branch analytic relative error grows monotonically toward fold: x=1.745: 0.045%, x=2.045: 0.054%, x=2.345: 0.116%, x=2.545: 0.518%, x=2.625: 0.527%.

Sobol comparison (512 Sobol vs 11-ring hexapolar on defocused singlet):
- hex_mean=4.672056, sobol_mean=4.672138, mean_diff=0.0018%, rms_diff=0.0209% (< 1%), energy_err=0.0023%.

Cost table (10,267 rays, 64x64 grid, 3 quiet release runs, 32 logical CPUs; trace_ms median 8.388, range 8.211..8.530):
- plain, 1 thread:       median 1.331 ms (1.216..1.334), 15.6% of trace
- plain, 32 threads:     median 0.852 ms (0.826..0.857), 10.0% of trace (9.8%, 10.0%, 10.4%; down from L1 27.1%)
- uncertainty, 1 thread: median 3.964 ms (3.942..3.990), 47.0% of trace
- uncertainty, 32 threads: median 2.130 ms (1.951..2.215), 25.4% of trace
Bit-identical across 1, 4, and 8 threads verified on both chunk-buffer and large-grid row-band paths.

Verification:
- cargo fmt --all -- --check: clean
- cargo test --workspace: 1059 passed, 0 failed, 56 ignored (+7 new tests)
- cargo clippy --workspace --all-targets -- -D warnings: 0 warnings
- RUSTDOCFLAGS=-D warnings cargo doc --workspace --no-deps: clean
- cargo check -p taffeta-py: clean

Notes/interpretations:
- Uncertainty stores signed L(x) - f(x) = +1/2 sum_{i<j} lambda_i lambda_j e_ij^T H e_ij so corrected_values() = values - uncertainty is exact for quadratic profiles (note the sign relative to the plan's -1/2 formula for f - L).
- Left untracked okfgraph.toml untouched; did not commit.
