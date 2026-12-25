//! Polarization ray tracing for the sequential engine: the field a ray carries
//! and the operator that accumulated it.
//!
//! [`trace`](crate::trace::trace) follows the primary branch of every surface
//! and multiplies the ray's energy by that branch's weight. That is all a scalar
//! trace needs and it is exactly right for an unpolarized beam. A polarization
//! trace has to know more: which way the field points, and how its phase moved,
//! because two paths that carry the same power can interfere or not depending on
//! it, and because a coating's `r_s` and `r_p` are two different operators, not
//! one weight.
//!
//! # What a polarized trace carries
//!
//! [`trace_polarized`] runs the same loop as the scalar trace — the same
//! intersections, the same aperture checks, the same branch, the same optical
//! path and the same throughput — and carries three more things:
//!
//! - a complex 3-vector field `E` in world coordinates, `|E|²` being the power
//!   on the ray in the sense [`taffeta_core::polarization`] documents;
//! - the accumulated 3×3 polarization ray-tracing matrix
//!   `P = P_n···P_1`, from which the pupil map's diattenuation and retardance
//!   come;
//! - one [`PolarizedStep`] per surface, with the two amplitudes that hit applied
//!   and the power before and after it.
//!
//! The scalar [`TraceResult`] is inside [`PolarizedTrace::trace`], unchanged, so
//! a caller gets the geometry, the optical path, the block reason and the scalar
//! throughput without a second trace — and the two modes can be compared ray by
//! ray.
//!
//! # How the operator is accumulated
//!
//! A 3×3 product per surface is the obvious way to accumulate `P_n···P_1` and it
//! is twice the arithmetic of the alternative, which is what the loop does: an
//! operator between two *transverse pairs* is a 2×2, and the readout pair
//! this module already carries along the beam ([`BeamFrame`]) is exactly such a
//! pair. Each hit contributes `R·diag(s, p)·Rᵀ` there — `R` being the change of
//! basis the hit applies to the carried pair, which the transport computes anyway
//! — and the accumulated 2×2 is expanded to the 3×3 once, at the end, where
//! [`PolarizedTrace::prt`] wants one. The field is applied the same way: from
//! `P = a·ŝ⊗ŝ + d·p̂_out⊗p̂_in` it is `ŝ·(a(ŝ·E)) + p̂_out·(d(p̂_in·E))`, with no matrix
//! built at all. Both give the 3×3 route's numbers to a few ulps rather than bit
//! for bit; where, and how far, is `MILESTONE.md` §12.4.
//!
//! # The input state and its basis
//!
//! A Jones vector only means something in a transverse basis, and at the launch
//! point a ray has no surface to define one. The state is therefore written in
//! the `(ŝ, p̂_in)` basis of the **first surface the ray meets**, which is the
//! first place a plane of incidence exists; [`PolarizedTrace::input_basis`]
//! reports it in world coordinates. [`trace_polarized_field`] skips that step
//! for a caller that has a world-frame field already.
//!
//! # The readout pair is carried along the beam
//!
//! Reading an accumulated matrix back as a 2×2 needs a pair at each end, and
//! taking each end's own surface pair is wrong across a fold: the convention
//! carries `p̂` unflipped through a reflection while the next hit *names* it as
//! `ŝ × k̂`, so an even number of reflections reverses the name and the readout
//! picks that up as a π of basis — not of light — in the retardance
//! (`step-4b-part2-report.md` §4/§7). The trace therefore carries one pair
//! along the beam, [`BeamFrame`], starting as the first hit's own basis and
//! transported through every hit by the change of basis the hit implies. A
//! folded path then reads out in the pair its unfolded twin would have carried:
//! the same retardance and the same diattenuation.
//!
//! Coordinate breaks need nothing of their own — a break moves the surfaces,
//! not the field, and the frame lives in world coordinates; a break the ray
//! runs past is skipped exactly as the scalar trace skips it, and a reversing
//! row is a hit like any other.
//!
//! # Which power is which
//!
//! The field's power and the scalar branch weight are the same number for a
//! coated surface, in the unpolarized sense: [`taffeta_core::polarization::branch_amplitudes`]
//! renormalizes each channel to the modulus its reflectance or transmittance
//! asks for, so the incoherent average of two orthogonal states is the branch
//! weight the scalar trace multiplied by. An *uncoated* refracting surface is
//! the bare Fresnel interface in both modes (the core's
//! [`Context::interface_split`](taffeta_core::interaction::Context::interface_split)),
//! so the two agree there as well.
//!
//! [`PolarizedTrace::power`] is `|E|²`; [`PolarizedTrace::scalar_power`] is the
//! scalar trace's throughput, so a test can compare them directly.

use core::cell::RefCell;

use taffeta_core::nalgebra::Matrix3;

use taffeta_core::coating::Coating;
use taffeta_core::fresnel::Index;
use taffeta_core::interaction::{Branch, BranchKind, Context, InteractionKind};
use taffeta_core::polarization::{
    AmplitudeSource, BeamFrame, BranchAmplitudes, ComplexField, JonesMatrix, JonesVector, branch_amplitudes,
    p_out_of_unit, sp_basis_of_unit, turning_pair,
};
use taffeta_core::types::{Ray, Vec3};

use crate::approach::approach;
use crate::error::{Result, SeqError};
use crate::system::{ResolvedSystem, SurfaceRole};
use crate::trace::{AbsorbingMedia, BlockReason, Bulk, Indices, SurfaceRecord, TraceResult, TraceSummary, t_min};

/// One surface of a polarized trace.
#[derive(Debug, Clone, PartialEq)]
pub struct PolarizedStep {
    /// Index of the surface in the stack.
    pub surface: usize,
    /// How the primary branch was produced; `None` when there was none.
    pub kind: Option<BranchKind>,
    /// Where the two amplitudes came from: a coating, the bare interface, or the
    /// non-polarizing `√weight` fallback.
    pub source: AmplitudeSource,
    /// The two complex amplitudes the hit applied, `(s, p)`: the diagonal of the
    /// hit's Jones matrix in its own `(ŝ, p̂)` basis, which is the whole of the
    /// operator — `P = s·ŝ⊗ŝ + p·p̂_out⊗p̂_in`. `None` where no branch left the
    /// surface.
    ///
    /// This is what the operator is built *from*: the 3×3 in world coordinates is
    /// [`BranchAmplitudes::prt_diagonal_with`](taffeta_core::polarization::BranchAmplitudes::prt_diagonal_with)
    /// of the amplitudes and the pair the surface's `(ŝ, p̂_in)` and `p̂_out`
    /// name, which a [`SurfaceRecord`] carries as
    /// its `incoming`, `normal` and `direction`.
    pub amplitudes: Option<(Index, Index)>,
    /// Power on the ray before the hit, `|E|²`, less what the medium in front of
    /// it absorbed if the system has
    /// [bulk absorption](crate::SequentialSystem::with_bulk_absorption).
    pub power_before: f64,
    /// Power on the ray after it, `|E|²`.
    pub power_after: f64,
}

impl PolarizedStep {
    /// The power the step added or removed, `after − before`.
    #[must_use]
    pub fn gain(&self) -> f64 {
        self.power_after - self.power_before
    }
}

/// The outcome of a polarized sequential trace.
#[derive(Debug, Clone)]
pub struct PolarizedTrace {
    /// The scalar trace of the same ray: geometry, optical path, weights.
    pub trace: TraceResult,
    /// The field leaving the last reached surface, world coordinates.
    pub field: ComplexField,
    /// The accumulated 3×3 polarization ray-tracing matrix, `P_n···P_1`.
    pub prt: Matrix3<Index>,
    /// `(ŝ, p̂_in)` of the first hit, the basis the input state was written in.
    pub input_basis: Option<(Vec3, Vec3)>,
    /// The readout pair at the last surface reached: the first hit's basis
    /// transported along the beam through every hit since ([`BeamFrame`]).
    /// [`Self::field`] and [`Self::jones`] are written in it.
    pub output_basis: Option<(Vec3, Vec3)>,
    /// One step per surface reached.
    pub steps: Vec<PolarizedStep>,
    /// The field after every surface, in world coordinates, when the trace was
    /// asked to [record](trace_polarized_recording) them; empty otherwise.
    ///
    /// One entry per step of [`Self::steps`], in the same order: the field the
    /// primary branch carried out of the surface, or the incident field where no
    /// branch left it. Recording is off unless a caller asks for it, because the
    /// trace's whole cost model is "no per-surface field to copy" — a polarized
    /// trace of a six-surface system is 76 ns a surface, and a 48-byte field
    /// written per surface is a visible part of that.
    ///
    /// This is what [`taffeta_core::polarization::invariants`] checks a
    /// sequential trace against: the field after every branch, against the
    /// direction [`crate::trace::SurfaceRecord`] recorded for the same step.
    pub fields: Vec<ComplexField>,
    /// `|E|²` at the launch.
    launched: f64,
}

impl PolarizedTrace {
    /// Power in the exit field, `|E|²`, for the input state of the trace.
    #[must_use]
    pub fn power(&self) -> f64 {
        self.field.iter().map(|z| z.norm_sqr()).sum()
    }

    /// Power the trace started with, `|E_in|²` (1 for a unit Jones state).
    #[must_use]
    pub fn power_in(&self) -> f64 {
        self.launched
    }

    /// The scalar trace's throughput, the product of the primary branch weights.
    #[must_use]
    pub fn scalar_power(&self) -> f64 {
        self.trace.throughput * self.power_in()
    }

    /// The ratio `power()/power_in()`, the power this state got through.
    #[must_use]
    pub fn transmission(&self) -> f64 {
        let input = self.power_in();
        if input <= f64::MIN_POSITIVE {
            0.0
        } else {
            self.power() / input
        }
    }

    /// The accumulated matrix read back as a 2×2 in the bases it started and
    /// ended in, or `None` when the ray never met a surface.
    ///
    /// This is the operator [`Self::diattenuation`] and [`Self::retardance`]
    /// describe: the 3×3 knows about world coordinates, and a Jones matrix only
    /// makes sense in the transverse pair it is written in.
    #[must_use]
    pub fn jones(&self) -> Option<JonesMatrix> {
        Some(JonesMatrix::from_prt(&self.prt, self.input_basis?, self.output_basis?))
    }

    /// Chipman's diattenuation of the accumulated matrix, in `[0, 1]`.
    #[must_use]
    pub fn diattenuation(&self) -> Option<f64> {
        self.jones().map(|j| j.diattenuation())
    }

    /// Chipman's retardance of the accumulated matrix in radians, in `[0, π]`;
    /// `None` where it is not defined (see [`JonesMatrix::retardance`]).
    #[must_use]
    pub fn retardance(&self) -> Option<f64> {
        self.jones().and_then(|j| j.retardance())
    }

    /// The **signed** retardance about the readout pair's `ŝ` axis, in
    /// `(−π, π]`.
    ///
    /// The axis is the `ŝ` axis the pair started in: the trace reports the sign
    /// in the frame the light carried, so a fold cannot flip it. The convention
    /// is [`JonesMatrix::signed_retardance`]'s at `axis = 0`, which for a
    /// diagonal readout is `arg(J_pp) − arg(J_ss)` — the same `arg(r_p/r_s)`
    /// the [core amplitude convention](taffeta_core::polarization) writes a
    /// hit's phases in. Positive means the `p̂` channel carries the larger
    /// phase, i.e. `ŝ` is the fast axis; negative means `p̂` is.
    /// [`Self::retardance`] is its magnitude.
    #[must_use]
    pub fn signed_retardance(&self) -> Option<f64> {
        self.jones().and_then(|j| j.signed_retardance(0.0))
    }

    /// Whether the trace reached the image surface, as the scalar trace means
    /// it (no block reason and every surface reached).
    #[must_use]
    pub fn is_complete(&self, system: &ResolvedSystem) -> bool {
        self.trace.is_complete(system)
    }

    /// The steps at a surface whose kind is one the field went through with real
    /// amplitudes, i.e. everything that is not a `√weight` fallback.
    #[must_use]
    pub fn polarizing_steps(&self) -> usize {
        self.steps
            .iter()
            .filter(|s| s.source != AmplitudeSource::Scalar)
            .count()
    }
}

thread_local! {
    /// The branch buffer of the polarized loop, one per thread.
    ///
    /// `interact` fills it once per surface and the loop reads the primary branch
    /// out of it, so a fresh `Vec` per ray would be a heap allocation per ray for
    /// a buffer that is empty again by the end of it. A batch trace, an analysis
    /// and a benchmark all call `trace_polarized` in a loop, and every one of them
    /// would pay that allocation; taking the thread's buffer instead costs a
    /// thread-local lookup and gives it back when the trace returns. The
    /// waveguide's tracer keeps its per-thread scratch the same way.
    ///
    /// A trace that returns an error leaves the buffer where it is: the next call
    /// starts from an empty one, which is what the buffer is before every call.
    static BRANCHES: RefCell<Vec<Branch>> = const { RefCell::new(Vec::new()) };
}

/// The thread's branch buffer, empty.
#[inline]
pub(crate) fn take_branches() -> Vec<Branch> {
    BRANCHES.with(|cell| core::mem::take(&mut *cell.borrow_mut()))
}

/// Gives the thread's branch buffer back.
#[inline]
pub(crate) fn return_branches(mut branches: Vec<Branch>) {
    branches.clear();
    BRANCHES.with(|cell| *cell.borrow_mut() = branches);
}

/// `acc ← (R·diag(s, p)·Rᵀ)·acc`: one hit's operator, read in the carried pair,
/// multiplied into the accumulated one.
///
/// `R` is the change of basis the hit applies ([`BeamFrame::carry_with_basis`]),
/// so `R·J·Rᵀ` is the operator of the hit in the pair the light carries. It is
/// formed first — two real products and two real-by-complex ones per entry — and
/// multiplied into the accumulator second, because the hit's own operator does
/// not depend on the accumulator: the one step that does is a single 2×2 product,
/// where the three-stage form chained three of them per surface.
#[inline(always)]
fn accumulate(accumulated: &[[Index; 2]; 2], change: &[[f64; 2]; 2], s: Index, p: Index) -> [[Index; 2]; 2] {
    // `R·J·Rᵀ = s·(R·[:,0]⊗R·[:,0]) + p·(R·[:,1]⊗R·[:,1])`.
    let mut hit = [[Index::new(0.0, 0.0); 2]; 2];
    for i in 0..2 {
        for j in 0..2 {
            hit[i][j] = s * (change[i][0] * change[j][0]) + p * (change[i][1] * change[j][1]);
        }
    }
    // `hit·acc`.
    [
        [
            hit[0][0] * accumulated[0][0] + hit[0][1] * accumulated[1][0],
            hit[0][0] * accumulated[0][1] + hit[0][1] * accumulated[1][1],
        ],
        [
            hit[1][0] * accumulated[0][0] + hit[1][1] * accumulated[1][0],
            hit[1][0] * accumulated[0][1] + hit[1][1] * accumulated[1][1],
        ],
    ]
}

/// A real interface followed by a real accumulator needs one real 2×2 product.
#[inline]
fn accumulate_real(previous: &[[Index; 2]; 2], [[a, b], [c, d]]: [[f64; 2]; 2], s: f64, p: f64) -> [[Index; 2]; 2] {
    let h00 = s * (a * a) + p * (b * b);
    let h01 = s * (a * c) + p * (b * d);
    let h11 = s * (c * c) + p * (d * d);
    let entry = |u: f64, v: f64, j: usize| Index::new(u * previous[0][j].re + v * previous[1][j].re, 0.0);
    [
        [entry(h00, h01, 0), entry(h00, h01, 1)],
        [entry(h01, h11, 0), entry(h01, h11, 1)],
    ]
}

/// The 3×3 operator of an accumulated 2×2, in the pair it started and ended in.
///
/// `P = ŝ_n⊗r₀ + p̂_n⊗r₁` with `r_j` the `j`-th row of the 2×2 read in
/// `(ŝ₁, p̂₁)`, which is what makes `P·E` the field the trace carried for any
/// input state.
#[inline]
pub(crate) fn expand_readout(readout: &[[Index; 2]; 2], first: &(Vec3, Vec3), last: &(Vec3, Vec3)) -> Matrix3<Index> {
    let along_s = taffeta_core::polarization::as_complex(&first.0);
    let along_p = taffeta_core::polarization::as_complex(&first.1);
    let row0 = along_s * readout[0][0] + along_p * readout[0][1];
    let row1 = along_s * readout[1][0] + along_p * readout[1][1];
    let mut prt = Matrix3::zeros();
    for i in 0..3 {
        for j in 0..3 {
            prt[(i, j)] = row0[j] * last.0[i] + row1[j] * last.1[i];
        }
    }
    prt
}

#[inline]
fn expand_real_readout(readout: &[[Index; 2]; 2], first: (Vec3, Vec3), last: (Vec3, Vec3)) -> Matrix3<Index> {
    let row0 = first.0 * readout[0][0].re + first.1 * readout[0][1].re;
    let row1 = first.0 * readout[1][0].re + first.1 * readout[1][1].re;
    Matrix3::from_fn(|i, j| Index::new(row0[j] * last.0[i] + row1[j] * last.1[i], 0.0))
}

/// The field and its operator in the basis transported along the ray.
pub(crate) struct Polarization {
    pub(crate) field: ComplexField,
    pub(crate) launch: Option<JonesVector>,
    pub(crate) input_basis: Option<(Vec3, Vec3)>,
    pub(crate) carried: Option<BeamFrame>,
    pub(crate) first_pair: Option<(Vec3, Vec3)>,
    pub(crate) readout: [[Index; 2]; 2],
    pub(crate) input_power: f64,
    pub(crate) carried_power: Option<f64>,
}

impl Polarization {
    pub(crate) fn new(field: Option<ComplexField>, launch: Option<JonesVector>) -> Self {
        Self {
            field: field.unwrap_or_else(ComplexField::zeros),
            launch,
            input_basis: None,
            carried: None,
            first_pair: None,
            readout: [
                [Index::new(1.0, 0.0), Index::new(0.0, 0.0)],
                [Index::new(0.0, 0.0), Index::new(1.0, 0.0)],
            ],
            input_power: 0.0,
            carried_power: None,
        }
    }

    /// Carries the field along a bent path between two surfaces.
    pub(crate) fn turn(&mut self, turn: &Matrix3<f64>) {
        self.field = turn.map(|v| Index::new(v, 0.0)) * self.field;
        self.carried = self.carried.take().map(|frame| turned(&frame, turn));
    }

    /// Scales the power of the light, and the operator behind it.
    pub(crate) fn scale(&mut self, factor: f64) {
        let scale = Index::new(factor.sqrt(), 0.0);
        self.field *= scale;
        self.carried_power = self.carried_power.map(|power| power * factor);
        for value in self.readout.iter_mut().flatten() {
            *value *= scale;
        }
    }

    #[inline]
    pub(crate) fn apply<const OPERATOR: bool>(
        &mut self,
        incoming: &Vec3,
        normal: &Vec3,
        outgoing: &Vec3,
        amplitudes: Option<BranchAmplitudes>,
    ) -> (f64, f64) {
        let basis = sp_basis_of_unit(incoming, normal);
        if let Some(state) = self.launch.take() {
            self.input_basis = Some(basis);
            self.field = state.to_field(&basis.0, &basis.1);
        }
        let before = self.carried_power.unwrap_or_else(|| {
            let power = self.field.iter().map(|z| z.norm_sqr()).sum();
            self.input_power = power;
            power
        });
        let after = if let Some(amplitudes) = amplitudes {
            let basis = turning_pair(&basis, outgoing);
            let p_out = p_out_of_unit(&basis.0, outgoing, amplitudes.side);
            self.field = amplitudes.apply_with(&basis, &p_out, &self.field);
            if OPERATOR {
                let frame = self.carried.get_or_insert_with(|| {
                    let frame = BeamFrame::new(basis.0, basis.1);
                    self.first_pair = Some(frame.pair());
                    frame
                });
                let change = frame.carry_with_basis(&basis, &p_out);
                self.readout = accumulate(&self.readout, &change, amplitudes.s, amplitudes.p);
            }
            self.field.iter().map(|z| z.norm_sqr()).sum()
        } else {
            0.0
        };
        self.carried_power = Some(after);
        (before, after)
    }
}

/// A transported pair carried along a bent path by the rotation `turn`.
fn turned(frame: &BeamFrame, turn: &Matrix3<f64>) -> BeamFrame {
    let (s, p) = frame.pair();
    BeamFrame::from_transported_pair(turn * s, turn * p)
}

/// The index at its own vertex of the gradient medium in front of surface
/// `index`, or `None` when that medium is homogeneous.
fn vertex_index(system: &ResolvedSystem, index: usize, wavelength_nm: f64) -> Option<Index> {
    let medium = &system.surfaces()[index.checked_sub(1)?].medium_after;
    medium.gradient().map(|_| medium.nk(wavelength_nm))
}

/// Geometric and optical state at the entrance to a scalar continuation.
pub(crate) struct PolarizedState {
    pub(crate) summary: TraceSummary,
    pub(crate) medium: Index,
    /// What that medium absorbs per mm.
    pub(crate) absorbed_per_mm: f64,
    pub(crate) light: Polarization,
}

impl PolarizedState {
    /// A ray in front of the first surface.
    pub(crate) fn new(system: &ResolvedSystem, ray: Ray, input: Option<JonesVector>) -> Self {
        Self {
            summary: TraceSummary {
                blocked: None,
                total_internal_reflections: 0,
                exit: ray,
                opl_mm: 0.0,
                path_mm: 0.0,
                throughput: 1.0,
                reached: 0,
            },
            medium: system.object().nk(ray.wavelength_nm),
            absorbed_per_mm: system.absorbed_per_mm(system.object(), ray.wavelength_nm),
            light: Polarization::new(None, input),
        }
    }
}

/// Checks the two indices the way [`taffeta_core::Surface`] does before it
/// intersects anything, so a material with no value at this wavelength is an
/// error here too.
pub(crate) fn check_indices(n1: Index, n2: Index) -> Result<()> {
    for (name, index) in [("n1", n1), ("n2", n2)] {
        if !(index.re.is_finite() && index.im.is_finite()) {
            return Err(SeqError::Core(taffeta_core::Error::InvalidParameter(format!(
                "{name} is not a finite index: {index}; the material has no value here"
            ))));
        }
    }
    Ok(())
}

/// Traces one ray through a resolved system, carrying `input` as its field.
///
/// The state is written in the `(ŝ, p̂_in)` basis of the first surface the ray
/// meets; see the [module docs](self).
///
/// # Errors
/// As [`trace`](crate::trace::trace): [`SeqError::Core`] only when a core call
/// rejects its input. Vignetting, total internal reflection, absorption and
/// evanescent orders are recorded, not returned.
pub fn trace_polarized(system: &ResolvedSystem, ray: &Ray, input: &JonesVector) -> Result<PolarizedTrace> {
    trace_polarized_state::<false>(system, ray, None, Some(*input))
}

/// [`trace_polarized`], keeping the field after every surface in
/// [`PolarizedTrace::fields`].
///
/// The trace is the same one, bit for bit, with one 48-byte field copied out of
/// each surface it reaches. Nothing in the crate needs it, so the plain door does
/// not pay for it; a test that checks the field is transverse to the ray it
/// rides — [`taffeta_core::polarization::invariants`] — is what it is for.
///
/// # Errors
/// As [`trace_polarized`].
pub fn trace_polarized_recording(system: &ResolvedSystem, ray: &Ray, input: &JonesVector) -> Result<PolarizedTrace> {
    trace_polarized_state::<true>(system, ray, None, Some(*input))
}

/// Traces one ray with a field given in **world** coordinates.
///
/// The caller is responsible for the field being transverse to the launch
/// direction; a component along it is simply not carried by the surfaces, which
/// project onto their own transverse pair.
///
/// # Errors
/// As [`trace_polarized`].
pub fn trace_polarized_field(system: &ResolvedSystem, ray: &Ray, field: &ComplexField) -> Result<PolarizedTrace> {
    trace_polarized_state::<false>(system, ray, Some(*field), None)
}

/// [`trace_polarized_recording`] with `bulk` acting between the hits, in place of
/// what the media absorb.
pub(crate) fn trace_polarized_with<B: Bulk>(
    system: &ResolvedSystem,
    ray: &Ray,
    input: &JonesVector,
    bulk: &mut B,
) -> Result<PolarizedTrace> {
    let mut trace = trace_polarized_loop::<true>(system, ray, None, Some(*input))?;
    trace.apply_bulk(bulk)?;
    Ok(trace)
}

impl PolarizedTrace {
    /// Scales the light with what `bulk` does between the hits.
    ///
    /// Neither gain nor absorption depends on the polarization, so every field
    /// scales with the square root of the factor and the state is the passive one.
    fn apply_bulk<B: Bulk>(&mut self, bulk: &mut B) -> Result<()> {
        let scale = |factor: f64| Index::new(factor.sqrt(), 0.0);
        let mut factor = 1.0;
        let mut fields = self.fields.iter_mut();
        for (record, step) in self.trace.records.iter().zip(&mut self.steps) {
            let energy = step.power_before * factor;
            factor *= bulk.cross(record.index, &record.point, record.segment_mm, record.kind, energy)?;
            step.power_before *= factor;
            step.power_after *= factor;
            if let Some(field) = fields.next() {
                *field *= scale(factor);
            }
        }
        self.field *= scale(factor);
        self.prt *= scale(factor);
        self.trace.throughput *= factor;
        self.trace.exit.energy *= factor;
        Ok(())
    }
}

/// [`trace_polarized_loop`] with what the media absorb.
#[inline(always)]
fn trace_polarized_state<const RECORD: bool>(
    system: &ResolvedSystem,
    ray: &Ray,
    field: Option<ComplexField>,
    state: Option<JonesVector>,
) -> Result<PolarizedTrace> {
    let mut trace = trace_polarized_loop::<RECORD>(system, ray, field, state)?;
    if system.bulk_absorption() {
        let indices = Indices::new(system, ray.wavelength_nm);
        if indices.absorbs() {
            trace.apply_bulk(&mut AbsorbingMedia::new(&indices))?;
        }
    }
    Ok(trace)
}

/// The shared loop: `field` wins when two inputs are given, `state` is written in
/// the first hit's basis, and `RECORD` keeps every step's field.
#[inline(always)]
fn trace_polarized_loop<const RECORD: bool>(
    system: &ResolvedSystem,
    ray: &Ray,
    field: Option<ComplexField>,
    state: Option<JonesVector>,
) -> Result<PolarizedTrace> {
    let wavelength_nm = ray.wavelength_nm;
    let mut current = *ray;
    let mut n_current: Index = system.object().nk(wavelength_nm);
    let mut records: Vec<SurfaceRecord> = Vec::with_capacity(system.len());
    let mut steps: Vec<PolarizedStep> = Vec::with_capacity(system.len());
    // Empty unless the caller asked to record: see `PolarizedTrace::fields`.
    let mut fields: Vec<ComplexField> = Vec::new();
    let mut opl_mm = 0.0;
    let mut path_mm = 0.0;
    let mut throughput = 1.0;
    let mut tir = 0usize;
    let mut blocked: Option<BlockReason> = None;
    // The field as it stands, moved from surface to surface in place: an
    // `Option` around it would copy 48 bytes twice per surface for nothing.
    let mut e: ComplexField = field.unwrap_or_else(ComplexField::zeros);
    // Whether the launched Jones state still has to be written in a basis: yes
    // for the state door, no for the world-field one, which arrives written.
    let mut launch = state;
    let mut real_field = match field {
        Some(field) => field.iter().all(|z| z.im == 0.0 && z.re.is_finite()),
        None => state.is_none_or(|j| j.ex.im == 0.0 && j.ey.im == 0.0 && j.ex.re.is_finite() && j.ey.re.is_finite()),
    };
    let mut e_real = e.map(|z| z.re);
    let mut input_basis: Option<(Vec3, Vec3)> = None;
    // The pair the readout is written in: the first hit's basis, carried along
    // the beam by every hit since (see the module documentation).
    let mut carried: Option<BeamFrame> = None;
    // The pair the accumulated operator is written in, at its two ends: the
    // carried frame at the first hit and at the last one. The operator itself is
    // a 2×2 in that pair, `readout`, which is a fifth of the arithmetic of the
    // 3×3 it stands for — and is turned into the 3×3 once, below.
    let mut first_pair: Option<(Vec3, Vec3)> = None;
    let mut readout = [
        [Index::new(1.0, 0.0), Index::new(0.0, 0.0)],
        [Index::new(0.0, 0.0), Index::new(1.0, 0.0)],
    ];
    let mut real_readout = true;
    // The power the field carries into the next surface, `|E|²` after the last
    // step: the same number that step recorded, so it is summed once.
    let mut carried_power: Option<f64> = None;
    // The branch buffer of this thread, taken rather than allocated: see
    // [`BRANCHES`]. It goes back at the end of the trace.
    let mut branches: Vec<Branch> = take_branches();

    for (index, s) in system.surfaces().iter().enumerate() {
        let mut n_next: Index = s.medium_after.nk(wavelength_nm);
        check_indices(n_current, n_next)?;
        let lead = if s.detour {
            let n_before = vertex_index(system, index, wavelength_nm).unwrap_or(n_current);
            let Some(lead) = approach(system, index, &current, n_before, n_next)? else {
                if s.role == SurfaceRole::Dummy {
                    continue;
                }
                blocked = Some(BlockReason::Miss { surface: s.index });
                break;
            };
            current = lead.ray;
            n_current = lead.n_before;
            n_next = lead.n_after;
            if let Some(turn) = lead.transport {
                e = turn.map(|v| Index::new(v, 0.0)) * e;
                e_real = turn * e_real;
                carried = carried.map(|frame| turned(&frame, &turn));
            }
            Some(lead)
        } else {
            None
        };
        // A reference plane does nothing to the ray, so one the ray runs past
        // leaves no step and does not block it — the same rule the scalar trace
        // applies.
        let Some(hit) = s.surface.intersect(&current, t_min())? else {
            if s.role == SurfaceRole::Dummy {
                continue;
            }
            blocked = Some(BlockReason::Miss { surface: s.index });
            break;
        };
        let segment_mm = lead.map_or(0.0, |lead| lead.path_mm) + hit.global.t;
        if segment_mm < 0.0 && lead.is_none() {
            if s.role == SurfaceRole::Dummy {
                continue;
            }
            blocked = Some(BlockReason::Miss { surface: s.index });
            break;
        }
        let segment_opl = match lead {
            Some(lead) => lead.opl_mm + n_current.re * hit.global.t,
            None => n_current.re * segment_mm,
        };
        opl_mm += segment_opl;
        path_mm += segment_mm;

        // The interaction, with the coating resolved exactly as
        // `Surface::interact` resolves it: the interaction's own wins over the
        // surface's.
        let coating: Option<&dyn Coating> = s.surface.interaction.coating().or(s.surface.coating.as_deref());
        // One coating answer per hit: this trace reads the amplitudes, so the
        // interaction asks the coating for them in the same evaluation that
        // gives the branch weights.
        let ctx = Context::new(
            hit.local_ray.direction,
            &hit.local,
            n_current,
            n_next,
            wavelength_nm,
            coating,
        )
        .with_amplitudes();
        branches.clear();
        s.surface.interaction.interact(&ctx, &mut branches);
        // Held by reference: a `Branch` carries its interface answer inline, so
        // a copy of it is a hundred-odd bytes the loop would move twice per
        // surface for nothing.
        let primary = branches.first();

        let crossing = primary.is_some_and(|o| o.kind.crosses());
        let n_after_record = if crossing { n_next } else { n_current };
        // The primary branch's direction in world coordinates, converted once:
        // the record, the hit's own `p̂_out` and the next ray all want it.
        let exit_direction = primary.map(|o| s.frame().to_global_direction(o.direction));
        let direction = exit_direction.unwrap_or(current.direction);
        let cos_i = (-current.direction.dot(&hit.global.normal)).clamp(-1.0, 1.0);
        records.push(SurfaceRecord {
            index: s.index,
            point: hit.global.point,
            local: hit.local.point,
            normal: hit.global.normal,
            incoming: current.direction,
            direction,
            kind: primary.map(|o| o.kind),
            segment_mm,
            opl_mm: segment_opl,
            cumulative_opl_mm: opl_mm,
            n_before: n_current.re,
            n_after: n_after_record.re,
            vignetted: hit.vignetted,
            incident_angle_deg: cos_i.acos().to_degrees(),
        });

        // The field: the launch basis first, then one operator per surface. The
        // ray's direction and the normal are both unit by the time they are
        // here — `Ray::new` normalized the one and a `Hit`'s normal is unit — so
        // the basis is built without normalizing either of them again.
        let basis_in = sp_basis_of_unit(&current.direction, &hit.global.normal);
        if let Some(started) = launch.take() {
            input_basis = Some(basis_in);
            e = started.to_field(&basis_in.0, &basis_in.1);
            e_real = e.map(|z| z.re);
        }
        // The power the last step left is the power this one starts with; only
        // the first hit has to sum the field.
        let power_before: f64 = carried_power.unwrap_or_else(|| {
            if real_field {
                e_real.norm_squared()
            } else {
                e.iter().map(|z| z.norm_sqr()).sum()
            }
        });
        let (source, applied, power_after) = match primary {
            None => {
                // Nothing leaves the surface: the field ends here.
                (AmplitudeSource::Scalar, None, 0.0)
            }
            Some(branch) => {
                let amplitudes = branch_amplitudes(&ctx, branch, s.kind());
                let k_out = exit_direction.unwrap_or(current.direction);
                // The readout pair follows the light through this hit instead
                // of being rebuilt from the surface's own names: the pair the
                // hit names on the way in, the p̂ it leaves by, and one change
                // of basis — all of which are already computed here, and the
                // pair the operator is built from is the same one.
                // A grating order that leaves the plane of incidence (a skew
                // ray on a `DGRATING`) is written in the plane it turns in, or
                // its field would not be transverse; the hit's own pair otherwise.
                let basis_in = turning_pair(&basis_in, &k_out);
                let pair_out = p_out_of_unit(&basis_in.0, &k_out, amplitudes.side);
                // The field, one operator per surface, applied without ever
                // forming the operator: two projections and four scalings.
                let real_branch = amplitudes.s.im == 0.0
                    && amplitudes.p.im == 0.0
                    && amplitudes.s.re.is_finite()
                    && amplitudes.p.re.is_finite();
                let power = if real_field && real_branch {
                    let x = amplitudes.s.re * basis_in.0.dot(&e_real);
                    let y = amplitudes.p.re * basis_in.1.dot(&e_real);
                    e_real = basis_in.0 * x + pair_out * y;
                    e_real.norm_squared()
                } else {
                    if real_field {
                        e = e_real.map(|value| Index::new(value, 0.0));
                        real_field = false;
                    }
                    e = amplitudes.apply_with(&basis_in, &pair_out, &e);
                    e.iter().map(|z| z.norm_sqr()).sum()
                };
                // The readout pair, and the change of basis this hit applies to
                // it: the accumulated operator is carried in that pair, which is
                // one 2×2 product per surface instead of a 3×3 one.
                let frame = carried.get_or_insert_with(|| {
                    let started = BeamFrame::new(basis_in.0, basis_in.1);
                    first_pair = Some(started.pair());
                    started
                });
                let change = frame.carry_with_basis(&basis_in, &pair_out);
                real_readout &= amplitudes.s.im == 0.0
                    && amplitudes.p.im == 0.0
                    && amplitudes.s.re.is_finite()
                    && amplitudes.p.re.is_finite();
                readout = if real_readout {
                    accumulate_real(&readout, change, amplitudes.s.re, amplitudes.p.re)
                } else {
                    accumulate(&readout, &change, amplitudes.s, amplitudes.p)
                };
                (amplitudes.source, Some((amplitudes.s, amplitudes.p)), power)
            }
        };
        steps.push(PolarizedStep {
            surface: s.index,
            kind: primary.map(|o| o.kind),
            source,
            amplitudes: applied,
            power_before,
            power_after,
        });
        if RECORD {
            fields.push(if real_field {
                e_real.map(|value| Index::new(value, 0.0))
            } else {
                e
            });
        }
        carried_power = Some(power_after);

        match primary {
            None => {
                blocked = Some(match s.kind() {
                    InteractionKind::Diffract => BlockReason::Evanescent { surface: s.index },
                    _ => BlockReason::Absorbed { surface: s.index },
                });
                break;
            }
            Some(branch) => {
                let incoming_energy = current.energy;
                if incoming_energy > 0.0 {
                    throughput *= current.energy * branch.weight / incoming_energy;
                }
                if branch.kind == BranchKind::TotalInternalReflection {
                    tir += 1;
                }
                if crossing {
                    n_current = n_next;
                }
                current = Ray::new(
                    hit.global.point,
                    exit_direction.unwrap_or(current.direction),
                    wavelength_nm,
                    current.energy * branch.weight,
                )?;
            }
        }

        if hit.vignetted {
            blocked = Some(BlockReason::Aperture { surface: s.index });
            break;
        }
    }

    // `P_n···P_1`, in the pair the readout was carried in and expanded to the
    // 3×3 only here: `P = p̂_n ⊗ (k₀₀ŵ₁ + k₀₁p̂₁) + p̂_n ⊗ (k₁₀ŵ₁ + k₁₁p̂₁)`,
    // which is nine complex products instead of one 3×3 product per surface.
    // The pair the operator ends in is the one the carried frame ended in, read
    // once here instead of copied out of every surface.
    let output_basis = carried.as_ref().map(BeamFrame::pair);
    let prt = match (first_pair, output_basis, steps.is_empty()) {
        (Some(first), Some(last), false) if real_readout => expand_real_readout(&readout, first, last),
        (Some(first), Some(last), false) => expand_readout(&readout, &first, &last),
        _ => Matrix3::<Index>::identity(),
    };

    return_branches(branches);

    Ok(PolarizedTrace {
        trace: TraceResult {
            start: *ray,
            records,
            blocked,
            total_internal_reflections: tir,
            exit: current,
            opl_mm,
            path_mm,
            throughput,
        },
        field: if real_field {
            e_real.map(|value| Index::new(value, 0.0))
        } else {
            e
        },
        prt,
        input_basis,
        output_basis,
        launched: steps.first().map_or(0.0, |step| step.power_before),
        steps,
        fields,
    })
}

/// Finishes a packet lane using the ordinary polarized interaction loop.
#[cold]
pub(crate) fn resume_polarized<const OPERATOR: bool>(
    system: &ResolvedSystem,
    start: usize,
    trace: &mut PolarizedState,
) -> Result<()> {
    let summary = &mut trace.summary;
    let wavelength = summary.exit.wavelength_nm;
    let mut branches = take_branches();
    let indices = system.bulk_absorption().then(|| Indices::new(system, wavelength));
    let mut media = indices
        .as_ref()
        .filter(|i| i.absorbs())
        .map(|i| AbsorbingMedia::within(i, trace.absorbed_per_mm));
    let mut kept = 1.0;
    for (index, row) in system.surfaces().iter().enumerate().skip(start) {
        let mut n_next = row.medium_after.nk(wavelength);
        check_indices(trace.medium, n_next)?;
        let lead = if row.detour {
            let n_before = vertex_index(system, index, wavelength).unwrap_or(trace.medium);
            let Some(lead) = approach(system, index, &summary.exit, n_before, n_next)? else {
                if row.role == SurfaceRole::Dummy {
                    continue;
                }
                summary.blocked = Some(BlockReason::Miss { surface: row.index });
                break;
            };
            summary.exit = lead.ray;
            trace.medium = lead.n_before;
            n_next = lead.n_after;
            if let Some(turn) = lead.transport {
                trace.light.turn(&turn);
            }
            Some(lead)
        } else {
            None
        };
        let hit = row
            .surface
            .intersect(&summary.exit, t_min())?
            .filter(|hit| lead.is_some() || !matches!(hit.global.t.partial_cmp(&0.0), Some(core::cmp::Ordering::Less)));
        let Some(hit) = hit else {
            if row.role == SurfaceRole::Dummy {
                continue;
            }
            summary.blocked = Some(BlockReason::Miss { surface: row.index });
            break;
        };
        let segment = lead.map_or(0.0, |lead| lead.path_mm) + hit.global.t;
        let segment_opl = match lead {
            Some(lead) => lead.opl_mm + trace.medium.re * hit.global.t,
            None => trace.medium.re * segment,
        };
        summary.opl_mm += segment_opl;
        summary.path_mm += segment;
        summary.reached += 1;

        let coating: Option<&dyn Coating> = row.surface.interaction.coating().or(row.surface.coating.as_deref());
        let ctx = Context::new(
            hit.local_ray.direction,
            &hit.local,
            trace.medium,
            n_next,
            wavelength,
            coating,
        )
        .with_amplitudes();
        branches.clear();
        row.surface.interaction.interact(&ctx, &mut branches);
        let primary = branches.first();
        let kind = primary.map(|branch| branch.kind);
        let crossing = kind.is_some_and(|kind| kind.crosses());
        if let Some(media) = &mut media {
            kept *= media.run(index, segment, kind);
        }
        let direction = primary.map_or(summary.exit.direction, |branch| {
            row.frame().to_global_direction(branch.direction)
        });
        let amplitudes = primary.map(|branch| branch_amplitudes(&ctx, branch, row.kind()));
        trace
            .light
            .apply::<OPERATOR>(&summary.exit.direction, &hit.global.normal, &direction, amplitudes);

        let Some(branch) = primary else {
            summary.blocked = Some(match row.kind() {
                InteractionKind::Diffract => BlockReason::Evanescent { surface: row.index },
                _ => BlockReason::Absorbed { surface: row.index },
            });
            break;
        };
        let outgoing_energy = summary.exit.energy * branch.weight;
        if summary.exit.energy > 0.0 {
            summary.throughput *= outgoing_energy / summary.exit.energy;
        }
        if branch.kind == BranchKind::TotalInternalReflection {
            summary.total_internal_reflections += 1;
        }
        if crossing {
            trace.medium = n_next;
        }
        summary.exit = Ray::new(hit.global.point, direction, wavelength, outgoing_energy)?;
        if hit.vignetted {
            summary.blocked = Some(BlockReason::Aperture { surface: row.index });
            break;
        }
    }
    return_branches(branches);
    if media.is_some() {
        summary.throughput *= kept;
        summary.exit.energy *= kept;
        trace.light.scale(kept);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    use taffeta_core::coating::FresnelCoating;
    use taffeta_core::geometry::Conic;
    use taffeta_core::interaction::{Interaction, Refractive};
    use taffeta_core::material::{Constant, Material, Vacuum};
    use taffeta_core::{Frame, Surface};

    use crate::system::{Conjugate, SeqSurface, SequentialSystem};

    fn air() -> Arc<dyn Material> {
        Arc::new(Vacuum)
    }

    fn glass(n: f64) -> Arc<dyn Material> {
        Arc::new(Constant::real("glass", n))
    }

    /// A plane face at `z` with an optional coating.
    fn face(z: f64, reflective: bool, coating: Option<Arc<FresnelCoating>>) -> Result<Surface> {
        let interaction: Arc<dyn Interaction> = if reflective {
            Arc::new(taffeta_core::interaction::Reflective::default())
        } else {
            Arc::new(Refractive::default())
        };
        let mut surface =
            Surface::new(Arc::new(Conic::plane()), interaction).with_frame(Frame::translation(Vec3::new(0.0, 0.0, z))?);
        if let Some(coating) = coating {
            surface = surface.with_coating(coating);
        }
        Ok(surface)
    }

    /// One plane face of glass: air in, glass after, a Fresnel coating on it.
    fn one_face() -> Result<ResolvedSystem> {
        let mut system = SequentialSystem::new(air(), Conjugate::Infinite);
        system.push(SeqSurface::new(
            face(0.0, false, Some(Arc::new(FresnelCoating)))?,
            glass(1.5),
            10.0,
        ));
        system.resolve()
    }

    #[test]
    fn a_polarized_trace_reproduces_the_scalar_one_surface_for_surface() -> Result<()> {
        // The geometry, the optical path, the block reason and the weights are
        // the scalar trace's: the polarization is additional, not instead.
        let resolved = one_face()?;
        let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), 550.0, 1.0)?;
        let scalar = crate::trace::trace(&resolved, &ray)?;
        let polarized = trace_polarized(&resolved, &ray, &JonesVector::linear_45())?;
        assert_eq!(polarized.trace.records.len(), scalar.records.len());
        assert_eq!(polarized.trace.blocked, scalar.blocked);
        for (a, b) in polarized.trace.records.iter().zip(&scalar.records) {
            assert_eq!(a.index, b.index);
            assert!((a.point - b.point).norm() < 1e-15);
            assert!((a.direction - b.direction).norm() < 1e-15);
            assert!((a.cumulative_opl_mm - b.cumulative_opl_mm).abs() < 1e-15);
            assert_eq!(a.kind, b.kind);
        }
        assert!((polarized.trace.throughput - scalar.throughput).abs() < 1e-15);
        assert!((polarized.trace.opl_mm - scalar.opl_mm).abs() < 1e-15);
        // And the field carried the s/p average of the interface's response.
        let power = taffeta_core::fresnel::power(1.0, Index::new(1.5, 0.0), 1.0);
        assert!((polarized.power() - power.t()).abs() < 1e-12, "{}", polarized.power());
        assert!((polarized.scalar_power() - power.t()).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn a_normal_incidence_trace_stays_finite_and_the_basis_is_the_fallback() -> Result<()> {
        // Normal incidence on a plane face: the plane of incidence is degenerate,
        // and the documented fallback axis is what the input state is written in.
        let resolved = one_face()?;
        let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), 550.0, 1.0)?;
        let s = trace_polarized(
            &resolved,
            &ray,
            &JonesVector::from_sp(Index::new(1.0, 0.0), Index::new(0.0, 0.0)),
        )?;
        assert!(s.field.iter().all(|z| z.re.is_finite() && z.im.is_finite()));
        let (s_hat, p_hat) = s.input_basis.unwrap_or_else(|| panic!("a basis"));
        // The documented fallback for a ray along +z is the projection of +x.
        assert!((s_hat - Vec3::x()).norm() < 1e-12, "s = {s_hat:?}");
        let _ = p_hat;
        // s and p are equal at normal incidence in this convention.
        let p = trace_polarized(
            &resolved,
            &ray,
            &JonesVector::from_sp(Index::new(0.0, 0.0), Index::new(1.0, 0.0)),
        )?;
        assert!((s.power() - p.power()).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn a_circular_state_keeps_its_power_through_a_lossless_mirror() -> Result<()> {
        // A metal-free ideal mirror between equal media is the √weight fallback:
        // the field keeps its modulus and the state, and the accumulated matrix
        // is still a valid operator.
        let mut system = SequentialSystem::new(air(), Conjugate::Infinite);
        system.push(SeqSurface::new(face(0.0, true, None)?, air(), 10.0));
        let resolved = system.resolve()?;
        let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), 550.0, 1.0)?;
        let traced = trace_polarized(&resolved, &ray, &JonesVector::circular_right())?;
        assert!((traced.power() - 1.0).abs() < 1e-12);
        assert_eq!(traced.polarizing_steps(), 0);
        let j = traced.jones().unwrap_or_else(|| panic!("a matrix"));
        // Both channels carry the same modulus, so there is no diattenuation to
        // report: an ideal mirror is a scalar operator here.
        assert!(j.diattenuation().abs() < 1e-12, "D = {}", j.diattenuation());
        assert!(traced.retardance().unwrap_or_default().abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn a_launched_field_needs_no_jones_state() -> Result<()> {
        // The world-frame door: a field along +x on a face normal to z keeps its
        // own power and gives the same answer as the s/p state that describes it.
        let resolved = one_face()?;
        let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), 550.0, 1.0)?;
        let field = taffeta_core::polarization::as_complex(&Vec3::x());
        let traced = trace_polarized_field(&resolved, &ray, &field)?;
        assert!(traced.input_basis.is_none(), "the caller brought its own basis");
        let state = trace_polarized(&resolved, &ray, &JonesVector::linear_horizontal())?;
        assert!((traced.power() - state.power()).abs() < 1e-12);
        Ok(())
    }
}
