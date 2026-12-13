# Task I-geo of docs/plan-2026-12.md (Phase I): items I2 (Horner for sag polyno...

Task `task_aed0d9e19612`, first message 2026-12-11. Exported from the Orca inbox.

## worker_done: I-geo done: Horner + conservative miss cull, no digest moved

2026-12-11T21:45:47Z · from `term_5ae4b62d-cca8-455f-9135-3c0cc8faf789` to `run:run_50cc0fa66d3a`

Made every sag polynomial in taffeta-core/src/geometry/** a Horner recurrence (asphere even and odd sag and gradient, the XY polynomial's powers, the Zernike radial in rho^2, and the Forbes Q_m recurrence walked once instead of restarted per term) and added a rigorous per-shape sag slab with a ray-versus-slab-and-cylinder test that skips the Newton solver when a ray provably misses, with mul_add gated behind target_feature=fma because it measured 1.5-2.2x the plain form on the default target. Accuracy is identical for every conic, biconic, toroid, XY polynomial and Forbes shape and within 4.5e-16 (2 ULP) for aspheres and 1.7e-16 for Zernike across a 3146-value probe, no hit or miss status changed anywhere and no digest was re-pinned; Horner saves 5-6% of a Newton step's sag+gradient pair and 5.0x (138 ns) on a Forbes departure, while the cull costs +8.5 ns on a hit, saves 6.5 ns on a miss and saves 7-51% of Newton calls on freeform/stray sets and 0% on a lens fan. One decision is yours: the plan's aperture clipping and forward-hit clipping are implemented but switched off, because clipping turns sequential BlockReason::Aperture records into Miss (it would save 72-99% of Newton calls instead of 7-51%) and each is a one-const flip once you rule; everything else is finished, with 893 workspace tests passing and clippy and doc clean (the full tables are in the new MILESTONE.md section 15).
