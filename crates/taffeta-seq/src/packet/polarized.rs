use taffeta_core::fresnel::Index;
use taffeta_core::nalgebra::Matrix3;
use taffeta_core::polarization::{BeamFrame, ComplexField, JonesMatrix, JonesVector};
use taffeta_core::{Ray, Vec3};

use super::PacketProgram;
use super::lanes::{Lanes, Simd4, V};
use crate::polarized::{Polarization, PolarizedState, expand_readout, resume_polarized};
use crate::trace::TraceSummary;
use crate::{ResolvedSystem, Result};

/// One ray's exit field and accumulated polarization operator.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PolarizedBundleRay {
    /// Geometric path and scalar throughput of the polarized trace.
    pub summary: TraceSummary,
    /// Field in world coordinates at the last surface reached.
    pub field: ComplexField,
    /// Basis in which the launched Jones state was expressed.
    pub input_basis: Option<(Vec3, Vec3)>,
    /// Basis carried to the last outgoing branch.
    pub output_basis: Option<(Vec3, Vec3)>,
    first_pair: (Vec3, Vec3),
    readout: [[Index; 2]; 2],
    input_power: f64,
}

impl PolarizedBundleRay {
    /// Scales the power of the light, and the operator behind it.
    pub(super) fn scale(&mut self, factor: f64) {
        let scale = Index::new(factor.sqrt(), 0.0);
        self.field *= scale;
        for value in self.readout.iter_mut().flatten() {
            *value *= scale;
        }
    }

    /// Power of the exit field.
    #[must_use]
    pub fn power(&self) -> f64 {
        self.field.iter().map(|z| z.norm_sqr()).sum()
    }

    /// Power at launch, in the first surface's basis.
    #[must_use]
    pub fn power_in(&self) -> f64 {
        self.input_power
    }

    /// Scalar throughput times the launched power.
    #[must_use]
    pub fn scalar_power(&self) -> f64 {
        self.summary.throughput * self.input_power
    }

    /// Expands the carried operator into world coordinates.
    #[must_use]
    pub fn prt(&self) -> Matrix3<Index> {
        match self.output_basis {
            Some(last) => expand_readout(&self.readout, &self.first_pair, &last),
            None => Matrix3::identity(),
        }
    }

    /// The Jones matrix in the launch and exit bases.
    #[must_use]
    pub fn jones(&self) -> Option<JonesMatrix> {
        Some(JonesMatrix::from_prt(
            &self.prt(),
            self.input_basis?,
            self.output_basis?,
        ))
    }
}

impl From<PolarizedState> for PolarizedBundleRay {
    fn from(state: PolarizedState) -> Self {
        let light = state.light;
        Self {
            summary: state.summary,
            field: light.field,
            input_basis: light.input_basis,
            output_basis: light.carried.map(|frame| frame.pair()),
            first_pair: light.first_pair.unwrap_or_default(),
            readout: light.readout,
            input_power: light.input_power,
        }
    }
}

/// One polarized ray for callers that need its field and intensity.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PolarizedFieldRay {
    /// Geometric path and scalar throughput.
    pub summary: TraceSummary,
    /// Field in world coordinates at the last surface reached.
    pub field: ComplexField,
    input_power: f64,
}

impl PolarizedFieldRay {
    /// Scales the power of the light.
    pub(super) fn scale(&mut self, factor: f64) {
        self.field *= Index::new(factor.sqrt(), 0.0);
    }

    /// Power of the exit field.
    #[must_use]
    pub fn power(&self) -> f64 {
        self.field.iter().map(|z| z.norm_sqr()).sum()
    }

    /// Power at launch, in the first surface's basis.
    #[must_use]
    pub fn power_in(&self) -> f64 {
        self.input_power
    }

    /// Scalar throughput times the launched power.
    #[must_use]
    pub fn scalar_power(&self) -> f64 {
        self.summary.throughput * self.input_power
    }
}

pub(super) enum PolarizedOutput<'a> {
    Field(&'a mut Vec<PolarizedFieldRay>),
    Operator(&'a mut Vec<PolarizedBundleRay>),
}

/// Replaces the output with polarized traces in input order. Each wavelength
/// uses its own indices. The scalar override uses the polarized reference loop.
/// Use [`trace_polarized_field_bundle`] when only the exit field is needed.
///
/// # Errors
/// As the single-ray polarized tracer.
pub fn trace_polarized_bundle(
    system: &ResolvedSystem,
    rays: &[Ray],
    input: &JonesVector,
    force_scalar: bool,
    out: &mut Vec<PolarizedBundleRay>,
) -> Result<()> {
    trace_bundle(system, rays, input, force_scalar, PolarizedOutput::Operator(out))
}

/// Replaces the output with polarized exit fields and geometric summaries.
///
/// The tracer carries the Jones field and skips the carried PRT operator.
/// Use [`trace_polarized_bundle`] to also request the operator.
///
/// # Errors
/// As the single-ray polarized tracer.
pub fn trace_polarized_field_bundle(
    system: &ResolvedSystem,
    rays: &[Ray],
    input: &JonesVector,
    force_scalar: bool,
    out: &mut Vec<PolarizedFieldRay>,
) -> Result<()> {
    trace_bundle(system, rays, input, force_scalar, PolarizedOutput::Field(out))
}

fn trace_bundle(
    system: &ResolvedSystem,
    mut rays: &[Ray],
    input: &JonesVector,
    force_scalar: bool,
    mut out: PolarizedOutput<'_>,
) -> Result<()> {
    match &mut out {
        PolarizedOutput::Field(out) => {
            out.clear();
            out.reserve(rays.len());
        }
        PolarizedOutput::Operator(out) => {
            out.clear();
            out.reserve(rays.len());
        }
    }
    while let Some(first) = rays.first() {
        let wavelength = first.wavelength_nm;
        let len = 1 + rays[1..].iter().take_while(|r| r.wavelength_nm == wavelength).count();
        let (group, rest) = rays.split_at(len);
        if !force_scalar
            && len > 1
            && let Some(program) = PacketProgram::compile(system, wavelength)
        {
            match &mut out {
                PolarizedOutput::Field(out) => {
                    program.trace_bundle_polarized(group, *input, PolarizedOutput::Field(out))?;
                }
                PolarizedOutput::Operator(out) => {
                    program.trace_bundle_polarized(group, *input, PolarizedOutput::Operator(out))?;
                }
            }
        } else {
            for &ray in group {
                let state = PolarizedState::new(system, ray, Some(*input));
                out.finish_scalar(system, 0, state)?;
            }
        }
        rays = rest;
    }
    Ok(())
}

impl PolarizedOutput<'_> {
    pub fn finish_scalar(&mut self, system: &ResolvedSystem, start: usize, mut state: PolarizedState) -> Result<()> {
        match self {
            Self::Field(out) => {
                resume_polarized::<false>(system, start, &mut state)?;
                out.push(PolarizedFieldRay {
                    summary: state.summary,
                    field: state.light.field,
                    input_power: state.light.input_power,
                });
            }
            Self::Operator(out) => {
                resume_polarized::<true>(system, start, &mut state)?;
                out.push(state.into());
            }
        }
        Ok(())
    }
}

impl PacketProgram<'_> {
    /// Traces a bundle with a Jones input in each ray's first-hit basis,
    /// reusing the compiled program for rays at its wavelength.
    ///
    /// # Errors
    /// As the single-ray polarized tracer.
    pub fn trace_polarized(&self, rays: &[Ray], input: &JonesVector, out: &mut Vec<PolarizedBundleRay>) -> Result<()> {
        if rays.iter().any(|ray| ray.wavelength_nm != self.wavelength_nm) {
            return trace_polarized_bundle(self.system, rays, input, false, out);
        }
        out.clear();
        out.reserve(rays.len());
        self.trace_bundle_polarized(rays, *input, PolarizedOutput::Operator(out))
    }
}

#[derive(Clone, Copy)]
pub(super) struct C<F: Lanes> {
    pub re: F,
    pub im: F,
}

impl<F: Lanes> C<F> {
    #[inline(always)]
    fn zero(simd: F::Simd) -> Self {
        Self::real(simd, simd.zero())
    }

    #[inline(always)]
    fn one(simd: F::Simd) -> Self {
        Self::real(simd, simd.one())
    }

    #[inline(always)]
    pub fn real(simd: F::Simd, re: F) -> Self {
        Self { re, im: simd.zero() }
    }

    #[inline(always)]
    fn broadcast(simd: F::Simd, z: Index) -> Self {
        Self {
            re: simd.splat(z.re),
            im: simd.splat(z.im),
        }
    }

    #[inline(always)]
    pub fn lanes(simd: F::Simd, z: [Index; 4]) -> Self {
        Self {
            re: simd.load(z.map(|z| z.re)),
            im: simd.load(z.map(|z| z.im)),
        }
    }

    #[inline(always)]
    fn add(self, b: Self) -> Self {
        Self {
            re: self.re + b.re,
            im: self.im + b.im,
        }
    }

    #[inline(always)]
    fn mul(self, b: Self) -> Self {
        Self {
            re: self.re * b.re - self.im * b.im,
            im: self.re * b.im + self.im * b.re,
        }
    }

    #[inline(always)]
    fn scale(self, b: F) -> Self {
        Self {
            re: self.re * b,
            im: self.im * b,
        }
    }

    #[inline(always)]
    fn select(mask: F, yes: Self, no: Self) -> Self {
        Self {
            re: mask.blend(yes.re, no.re),
            im: mask.blend(yes.im, no.im),
        }
    }

    #[inline(always)]
    fn lane(self, i: usize) -> Index {
        Index::new(self.re.to_array()[i], self.im.to_array()[i])
    }
}

#[derive(Clone, Copy)]
pub(super) struct Channels<F: Lanes> {
    pub s: C<F>,
    pub p: C<F>,
    pub real: bool,
}

impl<F: Lanes> Channels<F> {
    #[inline(always)]
    pub fn unit(simd: F::Simd) -> Self {
        let one = C::one(simd);
        Self {
            s: one,
            p: one,
            real: true,
        }
    }
}

#[derive(Clone, Copy)]
struct FieldPacket<F: Lanes> {
    re: V<F>,
    im: V<F>,
}

impl<F: Lanes> FieldPacket<F> {
    #[inline(always)]
    fn from_pair(s: V<F>, p: V<F>, x: C<F>, y: C<F>) -> Self {
        Self {
            re: s.scaled(x.re).plus(p.scaled(y.re)),
            im: s.scaled(x.im).plus(p.scaled(y.im)),
        }
    }

    #[inline(always)]
    fn power(self) -> F {
        let Self { re, im } = self;
        (re.x * re.x + im.x * im.x) + (re.y * re.y + im.y * im.y) + (re.z * re.z + im.z * im.z)
    }

    #[inline(always)]
    fn lanes(self) -> [ComplexField; 4] {
        let re = self.re.into_lanes();
        let im = self.im.into_lanes();
        std::array::from_fn(|i| ComplexField::from_fn(|j, _| Index::new(re[i][j], im[i][j])))
    }
}

pub(super) struct LightPacket<F: Lanes> {
    input: JonesVector,
    launched: F,
    transported: F,
    field: [C<F>; 2],
    field_axis: V<F>,
    input_pair: (V<F>, V<F>),
    first_pair: (V<F>, V<F>),
    carried: (V<F>, V<F>),
    readout: [[C<F>; 2]; 2],
    input_power: F,
    real_field: bool,
    real_readout: bool,
}

pub(super) struct LightHit<F: Lanes> {
    pub incoming: V<F>,
    pub normal: V<F>,
    pub outgoing: V<F>,
    pub active: F,
    pub branch: F,
    pub reflected: F,
    pub channels: Channels<F>,
}

impl<F: Lanes> LightPacket<F> {
    #[inline(always)]
    pub fn new(simd: F::Simd, input: JonesVector) -> Self {
        let zero = simd.zero();
        let vzero = simd.vec_zero();
        let czero = C::zero(simd);
        let cone = C::one(simd);
        Self {
            input,
            launched: zero,
            transported: zero,
            field: [czero; 2],
            field_axis: vzero,
            input_pair: (vzero, vzero),
            first_pair: (vzero, vzero),
            carried: (vzero, vzero),
            readout: [[cone, czero], [czero, cone]],
            input_power: zero,
            real_field: input.ex.im == 0.0 && input.ey.im == 0.0,
            real_readout: true,
        }
    }

    #[inline(always)]
    pub fn apply<const OPERATOR: bool>(&mut self, simd: F::Simd, hit: LightHit<F>) {
        let LightHit {
            incoming,
            normal,
            outgoing,
            active,
            branch,
            reflected,
            channels,
        } = hit;
        let mut s = incident_s(simd, incoming, normal);
        let mut p = s.cross(incoming);

        let launch = active & !self.launched;
        if launch.any() {
            if OPERATOR {
                self.input_pair = blend_pair(launch, (s, p), self.input_pair);
            }
            let x = C::broadcast(simd, self.input.ex);
            let y = C::broadcast(simd, self.input.ey);
            let field = FieldPacket::from_pair(s, p, x, y);
            self.field = [C::select(launch, x, self.field[0]), C::select(launch, y, self.field[1])];
            self.field_axis = V::blend(launch, s, self.field_axis);
            self.input_power = launch.blend(field.power(), self.input_power);
            self.launched |= launch;
        }

        let off_plane = branch & s.dot(outgoing).abs().cmp_gt(simd.splat(1e-9));
        if off_plane.any() {
            let k = p.cross(s);
            let (turn, norm) = k.cross(outgoing).normalized();
            let use_turn = off_plane & norm.cmp_gt(simd.splat(1e-9));
            s = V::blend(use_turn, turn, s);
            p = V::blend(use_turn, turn.cross(k), p);
        }
        let one = simd.one();
        let handedness = reflected.blend(-one, one);

        // Change transverse coordinates directly. The second coefficient is
        // always expressed along s × k, so a reflection signs it on exit.
        let a = s.dot(self.field_axis);
        let b = p.dot(self.field_axis);
        let [x, y] = self.field;
        self.real_field &= channels.real;
        if self.real_field {
            let next_x = (a * x.re - b * y.re) * channels.s.re;
            let next_y = (b * x.re + a * y.re) * (channels.p.re * handedness);
            self.field[0].re = branch.blend(next_x, x.re);
            self.field[1].re = branch.blend(next_y, self.field[1].re);
        } else {
            let next_x = x.scale(a).add(y.scale(-b));
            let next_y = x.scale(b).add(y.scale(a));
            self.field = [
                C::select(branch, channels.s.mul(next_x), x),
                C::select(branch, channels.p.mul(next_y).scale(handedness), y),
            ];
        }
        self.field_axis = V::blend(branch, s, self.field_axis);
        if OPERATOR {
            let p_cross = s.cross(outgoing).scaled(handedness);
            let norm = p_cross.dot(p_cross).sqrt();
            let valid_leave = norm.cmp_gt(simd.splat(f64::MIN_POSITIVE)) & norm.is_finite();
            let leave = p_cross.scaled(one / norm);
            let p_leave = V::blend(valid_leave, leave, simd.vec_zero());
            self.accumulate_operator(simd, branch, s, p, p_leave, channels);
        }
    }

    #[inline(always)]
    fn accumulate_operator(
        &mut self,
        simd: F::Simd,
        branch: F,
        s: V<F>,
        p: V<F>,
        p_leave: V<F>,
        channels: Channels<F>,
    ) {
        let first = branch & !self.transported;
        if first.any() {
            let seed_s = s.normalized().0;
            let seed_p = p.minus(seed_s.scaled(p.dot(seed_s))).normalized().0;
            self.first_pair = blend_pair(first, (seed_s, seed_p), self.first_pair);
            self.carried = blend_pair(first, (seed_s, seed_p), self.carried);
            self.transported |= first;
        }
        let a = self.carried.0.dot(s);
        let b = self.carried.0.dot(p);
        let c = self.carried.1.dot(s);
        let d = self.carried.1.dot(p);
        let aligned = a.abs().cmp_gt(simd.splat(1.0 - 1e-9));
        let next_s = s.scaled(a);
        let next_p = p_leave.scaled(d);
        let carried = if (aligned | !branch).all() {
            (next_s, next_p)
        } else {
            (
                V::blend(aligned, next_s, next_s.plus(p_leave.scaled(b))),
                V::blend(aligned, next_p, next_p.plus(s.scaled(c))),
            )
        };
        let carry = branch & p_leave.dot(p_leave).cmp_gt(simd.splat(f64::MIN_POSITIVE));
        self.carried = blend_pair(carry, carried, self.carried);

        let change = [[a, b], [c, d]];
        let previous = self.readout;
        self.real_readout &= channels.real;
        if self.real_readout {
            for i in 0..2 {
                let h0 = (channels.s.re * (change[i][0] * a)) + (channels.p.re * (change[i][1] * b));
                let h1 = (channels.s.re * (change[i][0] * c)) + (channels.p.re * (change[i][1] * d));
                for j in 0..2 {
                    let entry = previous[0][j].re * h0 + previous[1][j].re * h1;
                    self.readout[i][j].re = branch.blend(entry, previous[i][j].re);
                }
            }
        } else {
            for i in 0..2 {
                let h0 = channels
                    .s
                    .scale(change[i][0] * a)
                    .add(channels.p.scale(change[i][1] * b));
                let h1 = channels
                    .s
                    .scale(change[i][0] * c)
                    .add(channels.p.scale(change[i][1] * d));
                for j in 0..2 {
                    let entry = h0.mul(previous[0][j]).add(h1.mul(previous[1][j]));
                    self.readout[i][j] = C::select(branch, entry, previous[i][j]);
                }
            }
        }
    }

    #[inline(always)]
    pub fn complete(&self, i: usize, summary: TraceSummary, field: ComplexField) -> PolarizedBundleRay {
        let launched = self.launched.move_mask() & (1 << i) != 0;
        let transported = self.transported.move_mask() & (1 << i) != 0;
        let pair = |(s, p): (V<F>, V<F>)| (s.into_lanes()[i], p.into_lanes()[i]);
        PolarizedBundleRay {
            summary,
            field,
            input_basis: launched.then(|| pair(self.input_pair)),
            output_basis: transported.then(|| pair(self.carried)),
            first_pair: pair(self.first_pair),
            readout: self.readout.map(|row| row.map(|z| z.lane(i))),
            input_power: self.input_power.to_array()[i],
        }
    }

    #[inline(always)]
    pub fn complete_field(&self, i: usize, summary: TraceSummary, field: ComplexField) -> PolarizedFieldRay {
        PolarizedFieldRay {
            summary,
            field,
            input_power: self.input_power.to_array()[i],
        }
    }

    #[inline(always)]
    pub fn lane(&self, i: usize, field: ComplexField) -> Polarization {
        let launched = self.launched.move_mask() & (1 << i) != 0;
        let transported = self.transported.move_mask() & (1 << i) != 0;
        let pair = |(s, p): (V<F>, V<F>)| (s.into_lanes()[i], p.into_lanes()[i]);
        Polarization {
            field,
            launch: (!launched).then_some(self.input),
            input_basis: launched.then(|| pair(self.input_pair)),
            carried: transported.then(|| {
                let (s, p) = pair(self.carried);
                BeamFrame::from_transported_pair(s, p)
            }),
            first_pair: transported.then(|| pair(self.first_pair)),
            readout: self.readout.map(|row| row.map(|z| z.lane(i))),
            input_power: self.input_power.to_array()[i],
            carried_power: launched.then(|| field.iter().map(|z| z.norm_sqr()).sum()),
        }
    }

    #[inline(always)]
    pub fn world_fields(&self, simd: F::Simd, direction: V<F>) -> [ComplexField; 4] {
        let s = self.field_axis;
        let (p, norm) = s.cross(direction).normalized();
        let p = V::blend(
            norm.cmp_gt(simd.splat(f64::MIN_POSITIVE)) & norm.is_finite(),
            p,
            simd.vec_zero(),
        );
        FieldPacket::from_pair(s, p, self.field[0], self.field[1]).lanes()
    }
}

#[inline(always)]
fn incident_s<F: Lanes>(simd: F::Simd, incoming: V<F>, normal: V<F>) -> V<F> {
    let zero = simd.zero();
    let one = simd.one();
    let cross = incoming.cross(normal);
    let cross2 = cross.dot(cross);
    // Largest f64 whose correctly rounded square root is at most 1e-12.
    // Selecting before the square root gives both paths the same normalization.
    const DEGENERATE_CROSS2: f64 = 1.000_000_000_000_000_1e-24;
    let degenerate = cross2.cmp_le(simd.splat(DEGENERATE_CROSS2));
    let reversed = incoming.dot(normal).cmp_gt(zero);
    let oriented = cross.scaled(reversed.blend(-one, one));
    if degenerate.none() {
        return oriented.scaled(one / cross2.sqrt());
    }
    let use_x = incoming.x.abs().cmp_lt(simd.splat(0.9));
    let seed = V {
        x: use_x.blend(one, zero),
        y: use_x.blend(zero, one),
        z: zero,
    };
    let axis = seed.minus(incoming.scaled(use_x.blend(incoming.x, incoming.y)));
    let norm = degenerate.blend(axis.dot(axis), cross2).sqrt();
    V::blend(degenerate, axis, oriented).scaled(one / norm)
}

#[inline(always)]
fn blend_pair<F: Lanes>(mask: F, yes: (V<F>, V<F>), no: (V<F>, V<F>)) -> (V<F>, V<F>) {
    (V::blend(mask, yes.0, no.0), V::blend(mask, yes.1, no.1))
}
