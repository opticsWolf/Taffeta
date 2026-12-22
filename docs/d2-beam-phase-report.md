# D2 beam phase tracking

The polarized M1 tracer can now retain one compensated optical path per
detector footprint through `BeamTracer::trace_field_with_phase`. Each path
defines an affine optical path over its detector polygon. The trace retains
the vacuum wavelength and the world-frame complex field from the existing
polarized propagation. Each call represents one independently phased source
point, wavelength and polarization state.

The phase reference is the wavefront through the first launch vertex. For
each interaction, M1 advances the reference to the surface origin using the
incident optical wavevector. For a diffraction order, the surface origin
also defines the origin of its phase ramp. The footprint's tangential
optical wavevector then determines the phase at any detector-local point.
The optical-path difference API subtracts the compensated lengths before
rounding and accounts for the difference between the two slopes.

The oblique glass-slab test compares the direct and reflected optical paths
with their plane-wave closed forms to an absolute tolerance of
`1e-12 mm`. It also compares the entire ordinary power result against a
phase-enabled trace of the same launch. The beam integration suite passed
all 10 active tests.

The remaining D2 work is detector-cell overlap integration, common-frame
Jones and Stokes readout, spectral coherence weighting, and the laser and
LED pupil-expander comparison. No performance measurements were taken for
this step.
