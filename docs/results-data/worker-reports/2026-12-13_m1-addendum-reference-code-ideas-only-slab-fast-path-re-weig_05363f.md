# M1 addendum: reference code (ideas only), slab fast path, re-weightable signature

Task `msg_3cfe6805363f`, first message 2026-12-13. Exported from the Orca inbox.

## status: M1 addendum: reference code (ideas only), slab fast path, re-weightable signature

2026-12-13T17:42:45Z · from `orca_session_id:b94bf335-bb98-4085-bd38-565a81e192b7` to `dispatch:ctx_12022ee399a8`

Addendum to the M1 spec, from the coordinator.

**Reference code.** The code of the paper M1 follows (Opt. Express 2025, doi 10.1364/OE.570463) is now at `D:\User\Documents\Rust\Taffeta\.references\beam_tracing_method` (Python with shapely). **It has no licence, so it is ideas only: read it, never copy or translate it.** `.references/README.md` lists every reference and what may be done with it.

Two points worth taking from it, re-derived in your own code:

1. **Fast path for a slab with face gratings.**
   - Between two events on the same pair of parallel faces, a beam's footprint only translates. The hop vector in plate (x, y) is 2·t·tan θ along the in-plane direction, or t·tan θ face to face.
   - So for `Plate` (gratings on the faces, no internal facets), propagation can be a 2-D translate-and-clip in the plate plane. The general 3-D visibility of spec section 1.1 is not needed there.
   - Keep the general path as the reference. If you add the fast path, add a test that the two agree to 1e-12 on a plate, and report the speed difference.
   - Facet arrays and cascades, with internal tilted mirrors, need the general path.

2. **Make the signature re-weightable (design only, do not build the optimizer).**
   - The paper traces once and records per beam how many times it took each branch at each coupler region. It merges beams with identical records, so new efficiencies are re-evaluated without retracing.
   - Make the `signature` of `DetectorBeam` able to carry this: a sparse exponent vector over (surface id, region index, branch kind), alongside the realized power, in scalar mode.
   - Add one test: rebuilding the power from the exponents and the per-(surface, region, branch) weights seen during the trace reproduces the traced power to 1e-12.
   - This is the hook for a later step (M1c, re-weighting without retracing). Do not implement M1c.

Neither point changes the verification list or the rules of the spec.

