# P2 frustrated TIR gate

The coatings test compares direct Navette and the LUT with an independent
one-film Airy sum. It uses tangential admittances `n cos θ` for s and
`n / cos θ` for p. The square root for a negative normal-wavevector square
has a positive imaginary part, giving decay through the film.

- A 120 nm air gap between index-1.5168 half-spaces transmits nonzero power
  into the far glass even when the air-gap field is evanescent. Both
  polarizations conserve power.
- An 85 nm index-2.35 film between index-1.5168 glass and air has an
  evanescent exit. Direct Navette matches the complex reflection and
  transmission coefficients, and the LUT gives zero transmitted ray power.

At three off-grid angle and wavelength pairs per stack, the largest direct
complex-amplitude error was `1.79e-15`. The largest LUT reflection-modulus
error was `2.59e-5` and the largest reflection-phase error was
`4.34e-5 rad`. The tolerances are `2e-3` for amplitude and
`5e-3 rad` for reflection phase. The gate passed before the roof coating
integration. It required a regression test and no solver changes.
