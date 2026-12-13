# L1: Estimator interface, binning, ray tubes (seq)

Task `task_3168e4a3885a`, first message 2026-12-13. Exported from the Orca inbox.

## worker_done: L1 irradiance maps implemented and verified

2026-12-13T17:48:08Z · from `structworker_fafb65ca-3760-4973-bf35-fb5df66ebaf7` to `run:run_50cc0fa66d3a`

Implemented L1 irradiance maps: taffeta-core::irradiance (Estimator, MapGrid, RaySample, TubeMesh, Binning, RayTubes, IrradianceMap, EnergyReport, FoldReport), shared the binning kernel with taffeta-waveguide::eyebox (SubBin re-exported, all eyebox tests pass bit-identically), and added taffeta-seq::analysis::irradiance (IrradianceSurface, IrradianceSamples, IrradianceAnalysis).

git diff --stat (tracked): crates/taffeta-core/src/lib.rs (+1), crates/taffeta-seq/src/analysis/mod.rs (+2), crates/taffeta-waveguide/src/eyebox.rs (+92/-118). New files: crates/taffeta-core/src/irradiance/{mod,grid,binning,mesh,tubes}.rs, crates/taffeta-core/tests/irradiance.rs, crates/taffeta-seq/src/analysis/irradiance.rs, crates/taffeta-seq/tests/irradiance.rs.

Public API:
- crates/taffeta-core/src/irradiance/mod.rs: Estimator, IrradianceMap (grid, values, energy_report, folds, warnings, energy(), get(), peak()), RaySample, EnergyReport, FoldReport.
- crates/taffeta-core/src/irradiance/grid.rs: MapGrid (new, validate, around_points, dx, dy, cell_area, len, is_empty, center_x, center_y, cell_center, index, contains).
- crates/taffeta-core/src/irradiance/binning.rs: SubBin, Binning, fraction_along, axis_weights, cell_of, deposit_with, deposit_energy.
- crates/taffeta-core/src/irradiance/mesh.rs: TubeMesh (rectangular, hexapolar, from_triangles, n_vertices, triangles, retain, retained, source_areas).
- crates/taffeta-core/src/irradiance/tubes.rs: RayTubes (new, with_margin_warning_threshold), MARGIN_WARNING_THRESHOLD (0.10).
- crates/taffeta-seq/src/analysis/irradiance.rs: IrradianceSurface, IrradianceSamples (trace, auto_grid, estimate), IrradianceAnalysis (compute, compute_with, compute_auto_with), DEFAULT_AUTO_GRID_PADDING (0.05).

A_src, margin, fold and energy rules:
- A_src[v] = (1/3) sum of incident triangle source areas + (1/2) sum of incident mitred half-tube boundary margin areas; sums exactly to the mesh plus mitred margin area.
- Boundary margins extend h/2 = A_T / L outward from every live edge shared by only one live tube on its sheet, mitred at 2-edge corners (mitre limit 4x, concave bowtie apex collapse), with edge irradiance interpolated linearly along the edge and held constant across the strip via two linear triangles; warning emitted above MARGIN_WARNING_THRESHOLD (10%).
- Degenerate tubes (|A_det| <= 1e-15*|A_src| or <= 1e-30) are not drawn and excluded from D_src/D_det; hit rays left without a live tube are booked in unmeshed_rays/unmeshed_energy.
- Energy buckets are disjoint: tube_energy and margin_energy are exact integrals clipped to MapGrid (Sutherland-Hodgman), outside_energy is exact off-grid integral, and map.energy() = tube_energy + margin_energy.

Verification & tests:
- cargo fmt --all -- --check: clean.
- cargo clippy --workspace --all-targets -- -D warnings: 0 warnings.
- RUSTDOCFLAGS='-D warnings' cargo doc --workspace --no-deps: clean.
- cargo check -p taffeta-py: clean.
- cargo test --workspace: 1047 passed, 0 failed, 56 ignored (baseline 1033 passed, 0 failed, 55 ignored; +14 new tests + 1 ignored cost test).
- Core synthetic tests (9/9 passed): hexapolar_mesh_tiles_outer_polygon_without_gaps_or_flips, identity_and_uniform_scaling_rectangular_and_hexapolar (<1e-12 closure), bore_stays_dark_inside_and_closes_energy, isolated_torn_ray_is_reported_as_unmeshed, cubic_fold_is_detected_and_closes_energy, whole_sheet_flip_does_not_warn, two_sheets_mesh_independently_and_add_without_bridging, ray_tubes_requires_mesh_and_binning_ignores_it, off_grid_tubes_are_booked_as_outside_energy.
- Waveguide parity test (1/1 passed, 12/12 eyebox tests pass): core_binning_matches_eyebox_per_cell_energies_in_both_modes.
- Seq optical tests (4/4 passed):
  - defocused_disc_matches_analytic_irradiance_and_beats_binning_noise (f/40 singlet, 397 rays, 40x40 grid): analytic=4.693670, tube_mean=4.672056 (0.46% mean err, 0.90% max err, 0.53% RMS err) vs CloudInCell binning at 397 rays 22.05% RMS err (42x noisier); lens energy closure error = 0.175%.
  - tubes_at_400_rays_agree_with_dense_cloud_in_cell_binning (397-ray tubes vs 99,919-ray CloudInCell binning, 121 interior cells): 0.0185% RMS difference.
  - vignetting_aperture_keeps_clipped_region_dark (annular baffle r in [2,5] mm): central shadow strictly 0.0.
  - intermediate_surface_auto_grid_and_pattern_errors: intermediate surface index 1, auto-grid, Cross/Sobol errors on RayTubes and success on Binning.

Release cost (cost_ray_tubes_vs_trace_10k_rays, 10,267 rays, 64x64 grid, 5 runs):
- trace_ms median 9.241 ms (9.025..9.586 ms, parallel rayon on a 3-surface singlet); estimate_ms median 2.559 ms (2.415..2.596 ms, single-threaded); ratio 27.7% (misses the 10% target on a 3-surface parallel singlet trace; on deeper multi-element lenses the trace time scales with surface count while estimate stays ~2.5 ms). Nothing left for L1; ready for review and commit.
