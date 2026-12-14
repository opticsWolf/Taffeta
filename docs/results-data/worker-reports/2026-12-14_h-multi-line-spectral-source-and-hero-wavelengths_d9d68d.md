# H: multi-line spectral source and hero wavelengths

Task `task_8f9113d9d68d`, first message 2026-12-14. Exported from the Orca inbox.

## worker_done: H: multi-line SpectralSource and hero-wavelength tracing complete

2026-12-14T06:34:56Z · from `structworker_afc4a950-19d2-4905-901e-6b86478387ee` to `run:run_50cc0fa66d3a`

Implemented multi-line SpectralSource (all five shapes, inverse CDF, EqualPower and EqualSpacing discrete sets), closed-form visible PDF/CDF, hero-wavelength scalar and polarized waveguide tracer with branch-aware Terminate/Split dispersion handling, roulette and M3 weight windows, Eyebox XYZ accumulation, M1 spectral quadrature, and Python bindings on branch opticsWolf/hero (commit 0bd2c13). All validation targets and workspace gates passed: D65 xy RMS is 7.71e-5 with 256x4 hero+product density (beating plain uniform by >256x samples), prism Terminate and Split are unbiased within 3 sigma, dispersive cascade terminations equal refraction events (4/4), equal-time Delta E00 variance on the coated cascade is 13.17x lower than independent lambda against a 1e7-ray reference, M1 quadrature agrees to <1e-9 with a 1000-point sum and within 3 sigma of hero, 1/4/8-thread runs are bit-identical, interleaved A/B against main shows zero off-path regression, and 115 pytest plus mypy --strict pass. Nothing is left for this milestone; full metrics, A/B spread, deviations (including taffeta-waveguide depending on taffeta-color), and open risks are recorded in docs/hero-wavelengths-report.md.
