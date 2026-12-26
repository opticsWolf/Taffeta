# Local optimizer and design derivatives: plan

Status: draft, revised 2026-12-25 with the owner's decisions and a review.
Written against `dev_catalogue` at `44832375` and
navette 0.13.0. Nothing here is implemented.

The goal is a damped least-squares (DLS) optimizer for sequential systems, first
with finite differences, then with exact derivatives. By the owner's decision it
covers **freeform, tilted and decentred systems from the start**, not only lenses with
one axis. The companion plan for
crystals and anisotropic films is [anisotropy-plan.md](anisotropy-plan.md).

Sizes: **S** is a change in one place, **M** one module with its tests, **L**
several modules.

## What exists

| Part | Where | Use here |
|---|---|---|
| Ray derivatives with respect to two launch parameters | `taffeta-core/src/differential.rs` | The transport rules are reused in O5 |
| Curvature of every surface shape | `Geometry::shape_operator` | Gives the change of the normal |
| Copy of a system with changed surfaces | `taffeta-seq/src/perturbation.rs` | Applies a set of variables |
| Spot, wavefront, MTF, focal length, back focus | `taffeta/src/tolerance/metric.rs` | Reporting, and the source of the residuals |
| Damped Newton and Nelder-Mead | `taffeta/src/generators/solve.rs` | Private; stay as they are |
| OpticsLab `optics-optimize` (2,010 lines) | `collect/`, not adapted | Operand list and progress callback; not its solver |

Missing: variables, operands, a merit function, a general solver, and any
derivative with respect to a design parameter.

### What freeform and tilted systems change

| Usual assumption | Why it fails | Answer |
|---|---|---|
| Fields on one line, half the pupil | No symmetry | Fields in x and y, full pupil. Half of it only where the caller states a symmetry plane |
| Paraxial aiming (the default) | The paraxial pupil belongs to an unfolded, centred model | Real aiming is the default here |
| Focal length from the paraxial trace | Same | First-order data along the real chief ray, from the existing `RayDifferential` |
| Tilts through `local_break` | It moves one surface and leaves the rest. A design tilt often has to carry what follows | `SurfacePerturbation` also gets `break_before`, which `SeqSurface` already has |
| Every variable does something different | Freeform terms overlap with curvature, tilt and decentre | Checks in O1 |

### Measured on the present code

Cooke triplet, 128 pupil points, one field and wavelength, one thread, release build:

| Step | Time |
|---|---|
| Build an XY surface with 30 / 60 terms | 0.08 / 0.10 µs |
| Copy the system with one surface changed | 0.2 µs |
| Resolve it / set up the launcher | 0.9 / 0.3 µs |
| Aim and trace the bundle, paraxial aiming | about 150 µs |
| The same with one 30 / 60-term surface | 180 / 210 µs |
| Aim and trace the bundle, real aiming | about 1,650 µs |

- **Rebuilding a surface costs nothing that matters**: about 1.5 µs in all, 1 % of the
  cheapest bundle. The variables rebuild the surface on every trial, and no code is
  written to avoid the allocation.
- **Real aiming is the cost**, about 11 times the paraxial bundle. It takes four
  iterations of three traces per ray. O3 and O5 reduce it.

## What navette brings

Taffeta already depends on navette 0.13.0 (MPL-2.0). `navette::lsq` knows nothing
about films, so it can be used as it is.

| navette 0.13.0 | Value for Taffeta |
|---|---|
| `lm::levenberg_marquardt_with` | Bounded LM, QR step, gain-ratio damping |
| `lm::JacobianSource` | Our own Jacobian, or `Ok(None)` to fall back to differences |
| `LmTermination` | Separates converged, out of budget and stalled |
| `trf`, `backends::solve_least_squares` | A second solver behind the same call |
| `de::minimize` | Differential evolution in a box, for a later global stage |

It beats the OpticsLab solver, which forms the normal equations, replaces a failed
derivative by zero and gives a failed ray a fixed value of 100,000.

### Behaviour to design around

Read from the 0.13.0 source:

1. **A failed trial point is safe, a failed Jacobian is not.** If the residuals
   return an error at a trial point, LM raises the damping and goes on. An error
   while building the Jacobian ends the run and drops the best point.
2. **Finite-difference steps ignore the bounds** and the unit of the variable. The
   step is `cbrt(eps)·max(|x|, 1)`, so a curvature of 0.01 /mm gets the step of a
   variable of size 1.
3. **The number of residuals is fixed for a run.** A vignetted ray cannot drop out.
4. **There is no progress or stop callback.** A run can still be cancelled: if the
   residuals return an error from some call on, LM rejects every trial and ends as
   `Stalled` with the best point kept. In a test it did so after 26 further calls, which
   cost nothing because they return at once. A cancel during a Jacobian ends in an
   error, and there our own record of the best point is returned.
5. A NaN cost is rejected, but a NaN in the Jacobian is not checked.

Taffeta can handle all five by always supplying a `JacobianSource` (with its own
steps, inside the bounds) and by recording the best point itself.

### What navette would need to add

**Nothing is required.** These would remove workarounds, in order of value. The first
two are small and should go into the next navette release, together with the 4×4 solver;
the optimizer does not wait for them.

| Addition | Why | Size |
|---|---|---|
| Observer called once per iteration, able to stop the run and keep the best point | Progress and cancel in the viewer and Python | S |
| Return the best point when a later Jacobian fails | A long run is not lost | S |
| Optional step per variable, kept inside the bounds | Correct built-in differences for mixed units | S |
| Final Jacobian in `LmResult` | Sensitivities and correlation of variables without a new pass | S |
| A typed error instead of `String` | Callers can tell bad input from a failed model | M |

`navette_berreman` has **nothing to add for this plan**. It has no parameter
derivatives; they would matter only for optimizing anisotropic films, which is not
planned here.

## Decisions proposed

1. **It lives in `crates/taffeta/src/optimize/`**, next to `tolerance/`. The metrics
   are there, and a separate crate would need them moved first. The facade gets a
   direct navette dependency, which it already has indirectly. `taffeta-core` and
   `taffeta-seq` stay free of navette.
2. **Residuals are per ray, not per metric.** `Metric::RmsSpot` is one number. DLS
   needs the signed `x` and `y` error of each ray, or its wavefront error, to have
   curvature information. The metrics remain for reporting.
3. **Derivatives are propagated by hand-written rules, not dual numbers.** Dual
   numbers need every `f64` in the core to become generic. The existing transport
   rules already cover most of the work.
4. **Finite differences stay** as the reference for the exact derivatives and as the
   fallback for shapes and interactions without them.
5. **Apertures do not cut rays during a run**, neither in the trace nor in the aiming.
   The pupil points are fixed, and vignetting enters as fixed weights. This needs O0.
6. **An unconverged aim is an error**, never a ray that is quietly used.

## Work items

### O0. Aiming must not replace vignetted rays (S–M, first)

**State:** [issue #1](https://github.com/opticsWolf/Taffeta/issues/1), and
[PR #2](https://github.com/opticsWolf/Taffeta/pull/2) for the first point below. The second
and third points are open: a pupil point that no ray can reach still gets a substitute
ray, and the full trace has no switch for the optimizer yet.

A defect in the present code, found while checking this plan. With real aiming, a pupil
point whose ray is cut *before* the stop has no solution, because the aimer traces with
the apertures on. The multi-start fallback then returns the closest ray it found, which
goes through another stop point and often reaches the image. `AimOutcome::converged` is
false, but the spot and wavefront code do not look at it.

Measured on the Cooke triplet preset, whose front is smaller than the full beam:

| Field | Rays counted | Rays that really pass | RMS spot reported | True |
|---|---|---|---|---|
| 0° | 128 | 91 | 0.1464 mm | 0.1367 mm |
| 10° | 107 | 68 | 0.1361 mm | 0.1249 mm |
| 20° | 87 | 40 | 0.0871 mm | 0.0801 mm |

It is also slow: the fallback makes these bundles 4 to 10 times more expensive.

- The aiming search traces without clear apertures. The final trace applies them, so a
  vignetted point gets its own ray, and that ray is blocked where it should be.
- A point that still does not converge is reported as not aimed, and the spot, wavefront
  and MTF code count it as such.
- The optimizer uses the same switch to trace without apertures.

**Gate:** the table's two ray counts and spots agree. A wide-field system that needs the
fallback today gives the same rays as before.

### O1. Variables (L)

- Kinds:
  - curvature, conic, aspheric coefficients; both curvatures and conics of a biconic;
  - coefficients of XY polynomials, Zernikes and Forbes surfaces;
  - tilt and decentre, either of one surface or carrying everything after it;
  - thickness, and `nd`/`Vd` of a model glass.
- Tilting a whole element or mirror group about a chosen point is one variable.
- Each has bounds and a scale, so the solver sees values of order one. A freeform
  coefficient is scaled by the sag it causes at the edge; raw XY coefficients differ by
  many powers of ten.
- Curvature, never radius: it passes through zero without a jump.
- Pickups: one variable may drive several surfaces with a factor, for cemented faces,
  symmetric halves, equal glasses and a mirror used twice.
- **Overlapping variables are reported before the run**, from the singular values of the
  first Jacobian. Typical cases are Zernike defocus with curvature, Zernike tilt with
  surface tilt, and decentre with linear terms. The damping keeps the solver stable, but
  the coefficients would drift without meaning.
- A small apply step turns a vector into `SurfacePerturbation`s. A `dyn Geometry` cannot
  be edited in place, so the variable set keeps the full shape definition and rebuilds
  the surface on every trial. The table above shows that this is cheap enough.

**Gate:** applying the start values gives the nominal system bit for bit, for every
variable kind. Each listed overlap is found.

### O2. Residuals (M)

- Ray operands: transverse error about the centroid or chief ray, and wavefront error,
  per field and wavelength.
- **The wavefront reference** is the one of the existing metric: the sphere about the
  chief ray's image point, with the mean removed. Removing tilt and focus as well (the
  best sphere) is an option with its own definition, never mixed with the first.
- Means are **weighted**, with the quadrature, vignetting and wavelength weights. The
  spot centroid is common to all wavelengths of a field, as in the metric.
- **Mapping operand:** the chief ray of each field against its target image point. It
  sets focal length, distortion and image rotation together and needs no axis, so it is
  the normal choice for freeform systems.
- Scalar operands: focal length in x and y along the chief ray, chief-ray angle and
  position at any surface, total length. For systems with one axis also back focus,
  magnification and Seidel sums.
- One-sided limits: centre and edge thickness, air gaps, surface slope, and departure
  from the best sphere for manufacture. They are zero inside the limit, so the residual
  count stays fixed. A limit on something that *is* a variable, such as centre
  thickness, is a hard bound instead.
- **Smooth start of a limit, optional.** The gradient of a squared one-sided residual is
  continuous, but `JᵀJ` jumps when the limit switches on, and LM can then reject steps
  back and forth. If tests show this, the violation `g` is rounded over a width `ε` of
  about 1e-3 of the limit: `r = g²/(2ε)` for `0 < g < ε`, and `r = g − ε/2` beyond.
- A one-sided residual is a soft limit: the result may exceed it slightly. The report
  shows by how much.
- **Clearance:** the distance between a beam's edge rays and the edge of another mirror
  or lens. Without it, folded systems run into designs that block their own light. Each
  pair of edge ray and edge is its own residual; the smallest distance alone would jump
  from one pair to the next.
- A new Gaussian-quadrature pupil pattern (rings and arms, full disc). It integrates a
  smooth spot with far fewer rays than the present 128 Sobol points. Strong freeforms
  need more arms; the run checks its result on a denser pattern at the end.
- A ray that misses or is totally reflected returns an error, not a large number.

**Gate:** the sum of squares of the ray residuals equals the RMS metric squared, to
1e-12 relative, on the same pupil points and with equal weights, for the spot and for the
wavefront with the mean removed.

### O3. The solver (M)

- `Optimizer::run(system, variables, merit, settings)` over navette's LM.
- Our own central differences through `JacobianSource`, in parallel over columns.
  Where one side fails or leaves the bounds, use a one-sided difference; where both
  fail, stop with the best point and name the variable.
- Looser stopping defaults than navette's `ftol = 1e-12`, set from measurements.
- Progress callback and stop, with the best point kept, as measured above. The best
  point is recorded in the residual call, since LM asks for a Jacobian only at the next
  iteration and the last accepted point may never get one.
- **Aiming tolerance 1e-11 mm** during a run instead of 1e-9 mm. For the triplet's
  spot the default already gives differences good to 5e-10 or better; the tighter value
  costs about 1 % and is a margin for wavefront operands and folded systems, which were
  not measured. What counts is the tolerance against the shift at the stop that a
  difference step causes, not against the step itself.
- **Each ray's aiming starts from its last accepted launch**, not from the paraxial guess.
  This saves iterations and keeps a folded system on the same solution.
- The result reports start and end value of every operand, the variables at a bound,
  and navette's termination reason.

**Gate:**
- A singlet bent for minimum spherical aberration matches the closed-form shape.
- An achromat started from thin-lens powers reaches the spot of the present doublet
  generator or better.
- A Cooke triplet, perturbed and re-optimized, returns to its design merit; compare
  with Optiland on the same operands.
- An off-axis paraboloid is found again from a tilted sphere with freeform terms, on its
  one perfect field.
- A three-mirror off-axis telescope with XY or Zernike surfaces, perturbed in shape,
  tilt and decentre, returns to its design merit, with clearance kept.
- A centred system written as freeform and with zero tilts gives the same design as the
  axial version.
- The same input gives the same result on 1 and 32 threads.
- A run that ends on an active limit converges in a similar number of steps to one that
  ends free of it. If not, the smooth start from O2 is switched on.
- A cancel, both during the residuals and during a Jacobian, returns the best point.

### O4. Paraxial solves (S)

Hold the focal length with the last curvature, and the image at the paraxial focus,
exactly at every step. This is better than a large weight, which makes the problem
badly scaled. For systems without an axis, the same is done along the chief ray: the
image plane is moved to the best focus of rays close to it, and its tilt may be solved
as well.

**A solve changes every derivative.** The solved value `p` follows from a condition
`g(θ, p) = 0`, so it moves with every other variable:

```text
∂p/∂θ = −g_p⁻¹·g_θ             dr/dθ = ∂r/∂θ + ∂r/∂p · ∂p/∂θ
```

- `p` is one value for a curvature or a focus, and three for a focus with two tilts.
  Several solves are worked through in surface order.
- `∂r/∂p` is one more transported column per solved value. It includes every surface that
  a pickup drives from `p`.
- When `g_p` is close to singular, as for a curvature where the marginal ray height is
  zero, the solve is refused with a clear message.
- With finite differences the solve runs inside each trial system, so the term is
  included without extra work.

**Gate:** the focal length holds to 1e-10 relative through a run. On a centred system
the chief-ray version gives the paraxial values.

### O5. Exact derivatives (L)

Carry `∂P/∂θ` and `∂D/∂θ` along each ray for all variables at once. For a surface
with the geometric normal `n` (towards −z) and `L = |(z_x, z_y, −1)|`, with `sag_θ`
the change of sag at fixed `(x, y)`, the hit moves by

```text
dt = −(n·dP + sag_θ/L) / (n·D)
dP_hit = dP + D·dt
dn = S·(dP_hit − ẑ·sag_θ) + ∂n/∂θ at fixed (x, y)
```

For a conic, with `q = 2(1 − (1+k)·c·z)`:

```text
∂z/∂c = (r² + (1+k)·z²) / q        ∂z/∂k = c·z² / q
```

- `Geometry` gets an optional method for `sag_θ` and `∂n/∂θ`: conics, aspheres, XY
  polynomials, Zernikes, then biconics and Forbes surfaces. The default says "not
  available" and that column uses differences.
- **Freeform coefficients are the easy case.** The sag is linear in them, so `sag_θ` is
  the term itself and `∂n/∂θ` follows from its gradient. They are also the many-variable
  case, where exact derivatives save the most.
- Thickness, tilt and decentre move the surface frame, and for a carried break all later
  frames. An index acts through the derivative of Snell's law with respect to `n1/n2`.
- The transport is a new list-of-columns type beside `RayDifferential`, which is
  fixed at two parameters. The two share the refraction and reflection rules.
- **Aiming.** With rays aimed at the real stop, the launch also depends on the
  design. The launch and design derivatives at the stop give that correction by a
  2×2 solve. No ray is re-aimed for a derivative, which removes most of the cost.
- **Solves.** The columns get the implicit term from O4. For a centred system `g_θ` comes
  from differentiating the paraxial trace. Along a real chief ray, focal length and
  focus are already first derivatives, so `g_θ` would need second derivatives of the
  ray. There, `g_θ` and the focal-length operands use differences on that one chief ray.
- **Wavefront.** By Fermat's principle, a small move of the hit points along the surfaces
  does not change the path between fixed ends. What remains is explicit:

  ```text
  ∂OPL/∂θ = Σ_surfaces (n₁·D_in − n₂·D_out)·ẑ·sag_θ + Σ_segments (∂n/∂θ)·length + end terms
  ```

  For a moved or tilted surface, `ẑ·sag_θ` becomes the displacement of the surface at
  the hit point; a diffractive surface adds its phase. The end terms are the launch
  (re-aiming moves the start on the plane wave) and the reference sphere, whose centre
  moves with the chief ray's image point and whose radius may change. They need `∂P` and
  `∂D` at the last surface, so the transport stays; the sum replaces the summing of
  path changes and is an independent check of it.
- **References.** A subtracted mean, centroid or best sphere also depends on the design.
  The derivative of a residual about a mean is `∂r_i − Σ w_j·∂r_j / Σ w_j`, with the same
  weights as in O2. For removed tilt and focus, the same fit is taken out of the column.
- Gradient media, diffractive surfaces and thin lenses use differences at first.

**Gate:** every column agrees with central differences to 1e-6 relative on a random
set of systems, for all aiming modes, **with O4 off and on**, for spot and wavefront
operands. The path sum agrees with the transported path. Runs end at the same design as
with differences. Report the measured speed-up; expected to grow with the number of
variables, since one pass replaces two traces per variable.

### O6. Python, documentation, report (M)

Bindings for variables, operands, run, progress and result; a guide with the singlet,
doublet and triplet; an `o-optimizer-report.md` and an amendment to `results.md`.

### Later, each with its own decision

- Global search: `de::minimize` for up to about ten variables, then random restarts.
- Replacing model glasses by catalogue glasses, Schott and Hoya first.
- Moving the generators from Nelder-Mead to this solver.
- Optimizing for the expected as-built result, using the tolerance model.
- **Gradients for machine learning.** For a scalar loss `L` on the ray results, the
  gradient over the design is `g = Jᵀ·∇L`. It can be summed ray by ray without storing
  `J`, so O5 is enough for a PyTorch function through the Python bindings. This suits
  tens of variables. With hundreds, and only a scalar loss, reverse mode would be
  cheaper; LM needs the full `J` in either case.
- Coatings and waveguides. The beam tracer's re-weighting already evaluates coating
  changes fast and is the better base for them.

## Order

O0 → O1 → O2 → O3 is the first usable version, and already covers freeform and tilted
systems. O4 comes next, because its implicit term is part of the O5 derivatives. Then O5:
a freeform design can have dozens of variables, and differences cost two evaluations for
each. O6 can run beside both.

## Risks

| Risk | Answer |
|---|---|
| The solver stops in a poor local minimum | Expected of DLS. Report the reason and the active bounds; global search comes later |
| A design runs to impossible edges | One-sided limits from O2 are on by default |
| Re-aimed rays make the merit noisy | Tolerance 1e-11 mm during a run; an unconverged aim is an error; check with a step-size sweep on a folded system |
| A limit switching on and off slows LM down | Hard bounds where possible; smooth start of the limit if tests show it |
| A solve is left out of the exact derivatives | The O5 gate runs with O4 off and on |
| Real aiming fails on a strongly folded start, since it begins from the paraxial guess | Start each ray from the previous step's launch; the multi-start fallback stays |
| Overlapping freeform terms drift | Reported by O1; the caller fixes one of them |
| Freeform wiggles between the traced rays | Final check on a denser pupil and more fields |
| Exact derivatives drift from the tracer | Differences remain as a permanent test |

## Open questions

None. The navette observer goes into the same navette release as the 4×4 solver, if that
suits its schedule; the plan works without it.
