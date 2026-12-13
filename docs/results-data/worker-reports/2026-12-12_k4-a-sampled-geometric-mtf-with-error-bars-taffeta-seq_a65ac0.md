# K4: a sampled geometric MTF with error bars (taffeta-seq)

Task `task_f0ebc7a65ac0`, first message 2026-12-12. Exported from the Orca inbox.

## worker_done: K4 implemented, packet timing gate open

2026-12-12T19:13:43Z · from `structworker_e802bdc7-2a15-43b0-8ac0-903fc1174af6` to `run:run_50cc0fa66d3a`

I implemented sampled geometric MTF with wavelength and field sampling, error targets, and Sobol spots, added statistical and trace-agreement tests, and documented the results in MILESTONE section 19. At 1% relative RMS the Pseudo/Sobol ray counts were 131072/1024 for on-axis mono, 32768/1024 for off-axis mono, 131072/1024 for on-axis band, and 65536/1024 for off-axis band, with measured/estimated calibration of 0.946, 0.963, 0.931, and 0.941 across the four cases. Workspace tests, zero-warning Clippy, and warning-denied docs passed, while the packet timing gate needs a quiet-machine rerun after eight interleaved pairs against e525c41 ranged from -21.6% to +144.9% across modes and six elevated-priority pairs ranged from -13.7% to +29.3% during the K3 sweep.
