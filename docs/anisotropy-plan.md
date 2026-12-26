# Waveplates, anisotropic coatings and crystals: plan

Status: draft, revised 2026-12-25 with the owner's decisions. Written against:

- Taffeta `dev_catalogue` at `44832375`
- navette 0.13.0
- `navette_berreman` at `99b9fa0`, including its own `CODE_REVIEW.md`

Nothing here is implemented. The companion plan is
[optimizer-plan.md](optimizer-plan.md).

Sizes: **S** is a change in one place, **M** one module with its tests, **L**
several modules.

## Decisions by the owner (2026-12-25)

1. `navette_berreman` changes to MPL-2.0. Licensing does not hold up any step.
2. Order: **waveplates, then films on waveguides, then polarizing prisms.**
3. The 4×4 solver will be available in navette shortly, so Taffeta builds on it from
   the start.

## What this order means

A ray that enters a crystal splits in two. Tracing both is the largest part of the
work, and **only the prisms need it**:

| Stage | What happens to the light | Ray splitting |
|---|---|---|
| 1. Waveplates | A flat plate changes the polarization. Both rays leave parallel to the incoming one | Not needed |
| 2. Films on waveguides | The surface mixes s and p; ray directions do not change | Not needed |
| 3. Polarizing prisms | The two rays leave in different directions, or one is reflected | Needed |

For a plane wave, the 2×2 matrix of a flat crystal plate is exact, also at an angle.
What it leaves out is that the two rays leave slightly apart sideways. That matters
only when the shift is not small against the beam.

## What each project brings

### navette 0.13.0

| Has | Does not have |
|---|---|
| Isotropic stacks, coherent and incoherent films | Any anisotropic medium |
| Complex `r_s, r_p, t_s, t_p`; Stokes and ellipsometry output | Coupling between s and p |
| Materials, dispersion models, fitting, film synthesis | A tensor material or a crystal axis |
| Graded films, roughness with a cap | An azimuth in any request |

### navette_berreman

- Dielectric tensors at any orientation; absorbing, magnetic and chiral media.
- Full 2×2 complex reflection and transmission, by three methods that agree.
- **An anisotropic exit medium**, with transmitted power from the energy flux.
- Rotations, periodic stacks, graded and rough interfaces, internal fields.

Measured for this plan with a scratch program against the Rust API:

| Check | Result |
|---|---|
| Bare 1.0/1.5 interface at 0° and 40° | Same `r_s, r_p, t_s, t_p` as `taffeta_core::fresnel`, signs included |
| Meaning of `t_p` | Ratio of full fields, as Taffeta uses. navette's own is the tangential ratio |
| Bare interface into a tilted calcite-like crystal | `R + T = 1` to 1e-15 for both inputs |
| Stack with no films, scattering method | **Panics** (`transfer.rs:335`). The transfer method works |
| Cost, scattering method, one thread | 3.1 µs for 1 film, 26 µs for 10 films, per angle and wavelength |

The sign conventions already agree. Matrices are ordered (p, s) with the output in the
row; Taffeta uses (s, p).

## What the solver has to add

The stage is the first one that needs the item.

| # | Addition | Stage | Size |
|---|---|---|---|
| N1 | **Accept a stack with no films** in the scattering method | 1 | S |
| N2 | **Tangential wave vector as input**, in place of the angle and a real entry index. Inside a crystal no single index turns an angle into it | 1 | S |
| N3 | **Anisotropic entry medium.** Today only the exit can be | 1 | M |
| N4 | **All four blocks of the scattering matrix.** It computes them and returns only light from the front | 1 | S |
| N5 | **Thick plate without interference:** entry surface, phase of the two modes, exit surface, once through. Built from N1 to N4 | 1 | M |
| N6 | **Errors with a reason** instead of `None` | 1 | S |
| N7 | **Incoherent films.** There are none, while Taffeta's `LayerSpec` has the flag. Refuse it clearly first | 2 | S, later L |
| N8 | Mode solutions kept between calls, for tables over many azimuths | 2 | M, if measured useful |
| N9 | **Mode data in the result:** `k_z`, `E`, `H` and time-averaged energy flux, normalized to unit flux. The present `Wave` flux has no complex conjugate, so it is not the energy direction | 3 | M |
| N10 | **Stable mode names.** The order within a pair follows field ratios and can swap as the angle changes. Uniaxial modes need fixed `o` and `e` labels | 3 | M |

Open points from its code review that matter here:

- **H4:** p-polarized `T` is wrong for absorbing exits at an angle. Fix before use, or
  let Taffeta compute power from the fields.
- **H3:** `M_trans` with an anisotropic exit is not meaningful. Taffeta must not read it.
- **Type-5 roughness** can give `R + T` above 1 outside its range. navette limits sigma,
  this solver does not; the limit has to match.

## What navette has to add with the merge

| # | Addition | Stage | Size |
|---|---|---|---|
| V1 | A module for the 4×4 solver beside `smatrix`, pure Rust and without Python. Its own materials layer goes: it is pinned to navette 0.7.7 and does not compile against 0.13.0 | 1 | L |
| V2 | **A tensor material:** two or three principal indices from existing dispersion models, and an orientation | 1 | M |
| V3 | A request with azimuth, returning 2×2 matrices for both sides | 1 | M |
| V4 | One documented convention: phase sign, `t_p`, matrix order, mode phase | 1 | S |
| V5 | MPL-2.0 in the manifests, file headers and licence files, which still say LGPL | 1 | S |
| V6 | Orientation per film in the structure model, and in the saved form | 2 | M |
| V7 | Route stacks without anisotropic films to the present engine, unchanged | 2 | S |
| V8 | Refusals in synthesis, fitting and incoherent paths until they support tensors | 2 | S |

Suggested solver call, which serves all three stages:

```rust
/// A medium on either side, or a film.
enum Medium { Isotropic(Complex64), Tensor(Tensor3) }

/// `kx`: tangential wave vector over k0. x is the plane of incidence.
fn solve(front: &Medium, films: &[Film], back: &Medium, kx: f64, k0: f64)
    -> Result<Scattering, SolveError>;

struct Scattering {
    r_front: Mat2, t_front: Mat2,  // light arriving from the front
    r_back: Mat2,  t_back: Mat2,   // light arriving from the back
    front: HalfSpaceModes, back: HalfSpaceModes, // k_z, E, H, flux, label
}
```

**Fix this shape before the merge.** Tensor entry media and mode data are awkward to
add later without breaking callers, even if N9 and N10 are filled in only for stage 3.

## Stage 1: waveplates

### W1. Full 2×2 amplitudes in the core (L)

Each of these holds one s and one p number today:

- `fresnel::Amplitudes` and `fresnel::Power`;
- `InterfaceAnswer` and `BranchAmplitudes`;
- the per-channel rescaling in `polarization/transfer.rs`;
- the accumulation in `taffeta-seq/src/polarized.rs`, which multiplies by a diagonal.

Add a coupled form beside the diagonal one, so isotropic surfaces keep their fast path.
A coupled answer brings its power with it; the per-channel rescaling has no meaning
there and is skipped. The unpolarized branch weight is half the sum over both inputs
and both outputs.

**Gate:** all isotropic results and digests stay bit for bit; no measurable slowdown in
the polarized benches.

### W2. Azimuth (M)

- `Coating` gets a method that also receives the azimuth of the plane of incidence. The
  default ignores it and calls the present one.
- The reference direction is the surface's local x axis projected on the tangent plane,
  or local y where x is along the normal. This is a stated rule, not physics: how a film
  is oriented on a strongly curved surface depends on how it was made.
- `Reversed` must mirror the azimuth and swap the two sides of the scattering matrix.

**Gate:** turning the part and the light together changes nothing; reciprocity holds
between the two sides.

### W3. Ideal retarder and polarizer surface (S)

`JonesMatrix::waveplate` and `polarizer` exist, but no surface uses them. Add an
element with an axis and a retardance, constant or as a function of wavelength. It
needs only W1 and W2, not the solver, so it comes first.

At an angle the axis is projected on the plane across the ray. State this rule: an
ideal plate has no thickness and therefore no true angle dependence.

**Gate:** Malus's law; a quarter-wave plate at 45° gives circular light; two of them
make a half-wave plate.

### W4. Crystal material (M)

- `Material` gets an optional crystal description, `None` by default, like the present
  `gradient()`. It holds the principal indices.
- The axis belongs to the placed part, not to the material record.
- Data already present as separate `-o` and `-e` records: calcite, quartz, sapphire,
  MgF2, BBO. A crystal record joins two of them.
- Quartz also rotates polarization for light along its axis. Waveplates have the axis
  in the plate, where this is small. Leave it out and say so in the documentation.

### W5. Real waveplates (L)

A flat plate with thickness, crystal, axis and optional films on both faces.

- The matrix comes from navette, **once through** by default (N5). Full interference
  between the faces is an option: it is real for a laser on a thin plate, but gives fast
  ripples with angle and wavelength that a beam or a lamp averages out.
- The ray leaves shifted as the ordinary ray would be. The phase refers to that point,
  so the optical path stays correct.
- Report the sideways separation of the two rays, and warn above a limit the caller
  sets as a fraction of the beam.
- Several plates in one mount: multi-order, zero-order pairs and achromatic pairs.
- Absorbing plates, so sheet polarizers, come with the same solver through complex
  indices.
- Refuse curved faces and wedges until stage 3.

**Gate:**
- Retardance at normal incidence equals `2π·Δn·d/λ`.
- Change of retardance with tilt, along and across the axis, against the general
  solver and against published formulas.
- `R + T = 1` for lossless plates, with and without interference.
- A crossed zero-order pair cancels its common phase.
- The ideal and the real plate agree at normal incidence apart from face reflections.

### W6. Both engines, Python, file format, report (M)

Sequential and waveguide tracer; plate records in the document format; bindings; an
example with an isolator of polarizer and quarter-wave plate. Paths without support
(SIMD packets, hero wavelengths, beam re-weighting) fall back to the full path or
return an error. None may drop the coupling silently.

## Stage 2: films on waveguides

### C1. Berreman coating and its table (L)

- `LayerSpec` gets an optional tensor material and orientation. `BerremanCoating`
  solves directly; `BerremanLut` tabulates (cos θ, azimuth, λ).
- Store the matrices in the surface's x/y basis, not s/p. At normal incidence s and p
  have no direction, and an s/p table would jump there.
- Keep the critical-angle nodes of the present table. In a waveguide most hits are near
  or beyond the critical angle, so the phases there matter most. Azimuth is periodic.
- Estimated size for 65 angles × 36 azimuths × 31 wavelengths, both sides: 19 MB. For
  10 films at the measured speed, about 4 s on one thread before refinement, and half
  that when one solve gives both sides (N4).

**Gate:**
- Isotropic films give the present `CoatingLut` within its stated error.
- A film rotated by 90° swaps its two axes.
- `R + T = 1` for lossless stacks over a random set, and `R = 1` beyond the critical
  angle.
- Table against direct solve at points between nodes, below the target error.

### C2. Waveguide speed (M)

- Coupled matrices in the exact beam tracer and its merging of equal beams. A merge key
  needs the azimuth as well as the angle.
- Coupled re-weighting, so a film can be changed without a new trace.
- SIMD and hero wavelengths where a measurement shows it is worth it.

**Gate:** beam tracer against ray tracer, and re-weighting against a new trace, both
with polarized input.

## Stage 3: polarizing prisms

### P1. The crystal interface (L)

For every hit: keep the tangential wave vector, find the modes on both sides, keep those
that carry energy away, and solve the boundary conditions. There are up to two reflected
and two transmitted rays. Crystals can touch each other, as in a Wollaston prism.

**Proposal: a small solver for transparent uniaxial crystals in `taffeta-core`.** The
ordinary mode has a closed form and the extraordinary one is a quadratic, so no
eigenvalue solver is needed.

- The core stays free of navette, as today.
- It should be faster per hit than a general solve. Measure this first; if navette's
  bare interface is fast enough, use that and drop this item.
- navette's solver then checks it independently.

Coated, biaxial and absorbing crystals go through navette (N9, N10).

**Gate:** agreement with navette to 1e-10 over random axes and angles, both directions,
including total reflection of one mode only; energy conserved.

### P2. Ray state (L)

A ray in a crystal needs its wave vector, its mode and its field, besides its energy
direction.

- Keep this beside `Ray`, not inside it. `Ray` is small, copied everywhere and packed
  for SIMD.
- Intersections use the energy direction. Phase uses the wave vector: the optical path
  is `(k/k0)·Δr`, not `n` times length.
- The field in a crystal is not at right angles to the ray, so `BeamFrame`, the 3×3
  matrices and the check in `polarization/invariants.rs` need a crystal form that uses
  the mode's fields and energy flux.

### P3. Waveguide engine (L)

It already follows several branches and books their energy. Add the crystal hit, the ray
state and the split. The exact beam tracer refuses crystals at first.

**Gate:** the energy ledger closes. Calcite at 589.3 nm with its axis at 45° to a
normally incident ray turns the extraordinary ray by 6.22°
(`tan ψ = (n_o²/n_e²)·tan θ`, 1.6584 and 1.4864).

### P4. Sequential engine (M)

It follows one ray. The caller chooses `o` or `e` for each crystal segment, and a helper
traces all combinations: 2 for one crystal, 4 for two.

**Gate:** Wollaston, Rochon and Glan prisms against published angles; both engines agree
ray by ray.

### P5. Adding overlapping rays (M)

Where both rays overlap again they must be added as fields, with their phases. Start
from the coherent detector and show that it handles rays that leave slightly apart.

**Gate:** a plate traced as two rays agrees with W5 when the separation is small.

### P6. Everything that assumes one index (M)

Ray differentials, paraxial data, aiming, wavefront, tolerances, export, file format and
Python. Each gets support or a clear refusal. The paraxial layer can use `n_o` for the
ordinary ray and refuses the extraordinary one.

### Later

Biaxial crystals, optical activity, stress birefringence (ISO 10110 code `0/`, already
in the file format) and position-dependent axes as in liquid crystals.

## Order

| Step | Items | Waits for |
|---|---|---|
| 1 | Agree the solver call; W1, W2, W3 | Nothing |
| 2 | W4 | Nothing |
| 3 | W5, W6 | N1 to N6 and V1 to V5 released in navette |
| 4 | C1, C2 | N7, V6 to V8 |
| 5 | P1 to P6 | N9, N10; C1 only for coated crystals |

Steps 1 and 2 can run while the navette merge is finished.

## Risks

| Risk | Answer |
|---|---|
| The coupled form slows ordinary polarized tracing | Separate path; benches are part of the W1 gate |
| Sign errors between three conventions | One convention test per boundary, checked against Maxwell's equations and not only a second program |
| A plate is used where the two rays separate too far | The separation is always reported, with a warning limit |
| Interference in thick plates looks like noise | Off by default |
| Modes swap near the optic axis, where they become equal | Labels from the axis, and a test that sweeps across it |

The method for tracing rays in crystals is published by
[McClain, Hillman and Chipman (1993)](https://www.osti.gov/biblio/283125) for uniaxial
and optically active media, and in
[Lam's dissertation](https://wp.optics.arizona.edu/alumni/wp-content/uploads/sites/113/2023/06/Wai-Sze-T-Lam-Dissertation.pdf)
for biaxial ones. Only their abstracts were read for this plan; read both before P1.
