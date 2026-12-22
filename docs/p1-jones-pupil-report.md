# P1 Jones pupil diffraction adapter

`taffeta-seq` can now accept a grid of complex Jones vectors in a common
transverse basis, calibrated by wavelength, image-space index and
direction-cosine bandwidth. Each vector represents one launch polarization.
Its amplitude and phase come from the pupil producer, and a zero vector marks
an obscuration.

The existing FFT transforms the two field components and adds their
intensities with a shared unit-amplitude reference mask. The MTF uses the
existing autocorrelation and takes the modulus after summing the two complex
correlations. The orthogonal components can produce opposite optical transfer
phases even when their individual MTF magnitudes are equal.

The synthetic two-half pupil validates a flat sagittal PSF cut, zero sagittal
MTF at the first positive lag, and a tangential MTF of 0.5 at the same lag.
The PSF/MTF suite passed all 11 active tests. Workspace Clippy and
`taffeta-seq` rustdoc with warnings denied also passed.

## Prism bridge and ridge

`taffeta::prism_pupil::trace_prism_pupil` traces both basis inputs through a
non-sequential scene. The caller supplies the primary route or routes and a
planar exit detector. Each sample records its complex interface Jones matrix
and compensated OPD from the recorded ray segments, including the last
segment to the detector. The selected launch state and propagation phase feed
directly into `JonesPupil`.

The bridge indexes samples on the collimated launch grid and uses a common
output basis. This applies to primary paths that map the grid without spatially
varying magnification. The ridge width is specified in the projected pupil
plane. The mask computes each cell's unobscured area exactly, including for a
diagonal strip. It uses that fraction as the cell-averaged amplitude.

## Amici fixture

The uncoated 30 mm × 20 mm Amici at 532 nm was sampled on a 64 × 64 square
pupil spanning 8 mm. Both primary roof orders reached the exit detector. For
the oracle's +45° input, each half gives `S₃/S₀ = 0.352472110744` to
`1e-12` in the common output basis. A horizontal input shows the reversal
between halves. Its complex s–p cross terms have opposite signs. The OPD
across the pupil is flat to `1e-12 mm`.

The tangential PSF cut and both MTF cuts match the discrete two-half-pupil
closed forms to `1e-10`. The masked strip's perpendicular diffraction cut
matches the discrete slit transform to `1e-12` and the continuous sinc²
pattern to the same tolerance after including the rectangular cell response.
Zero width gives exactly the bare prism result.

The ideal reference is a uniform, flat-phase field on the same square grid.

| Roof or ridge width | Tangential MTF near one-quarter cutoff (lag 16 of 63) |
|---|---:|
| Ideal roof | 0.750000 |
| Uncoated roof, zero-width ridge | 0.601083 |
| Uncoated roof, 20 µm | 0.600454 |
| Uncoated roof, 254 µm | 0.575018 |
| Uncoated roof, 1,016 µm | 0.485824 |

The bare roof loses 0.148917 MTF at that lag, about 19.9% of the ideal
value. The wider strips illustrate the trend. Runtime was not benchmarked.
