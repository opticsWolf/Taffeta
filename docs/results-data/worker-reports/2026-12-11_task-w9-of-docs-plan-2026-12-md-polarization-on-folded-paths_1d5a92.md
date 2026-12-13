# Task W9 of docs/plan-2026-12.md: polarization on folded paths. Read that plan...

Task `task_e1977f1d5a92`, first message 2026-12-11. Exported from the Orca inbox.

## worker_done: W9 done: polarization frame carried along folded paths, signed retardance

2026-12-11T12:23:20Z · from `term_b072549b-9a4c-40b3-80cb-ac15beecded6` to `run:run_50cc0fa66d3a`

W9 is complete: taffeta-core gained polarization::BeamFrame (one transverse (ŝ,p̂) pair carried along a ray and re-expressed at each hit by the change of basis the hit implies, so a fold reads out in the pair its unfolded twin would carry) and JonesMatrix::signed_retardance(axis) with PolarizedTrace::signed_retardance on top, and the sequential accumulator now reads out in that carried pair instead of rebuilding it per hit. Found and verified: a folded path now reports the same retardance and diattenuation as its unfolded twin to 1e-12 for one, two and three 45° folds (the old readout gave 1.5416 vs 1.6 for two folds, a π-of-basis offset), a double pass through a quarter-wave plate reads π, the three imported folds (fold_mirror_90deg, one_mirror_up_45deg, simple_fold_mirror_up) trace polarized with a closed energy ledger, no existing polarization test changed, cargo test --workspace is 731 passed / 0 failed and clippy is clean on core, seq and taffeta, and the seq cost ratio is 1.60x median (range 1.59-1.64x) against the 1.65x gate on a machine shared with the rest of the wave. Left for others: the waveguide still reads each hit out in its own pair so a_slab_accumulates_the_tir_phase_once_per_bounce still sees the π per even bounce (taffeta-waveguide is W11's), and PolarizedPupilMap still carries only the magnitude — both are stated in report §7, with the full detail in §8.
