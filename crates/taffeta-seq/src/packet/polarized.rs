use taffeta_core::fresnel::Index;
use taffeta_core::nalgebra::Matrix3;
use taffeta_core::polarization::{BeamFrame, ComplexField, JonesMatrix, JonesVector};
use taffeta_core::{Ray, Vec3};
use wide::{CmpGt, CmpLe, CmpLt};

use super::PacketProgram;
use super::lanes::{F, V};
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
    trace_bundle(
        system,
        rays,
        input,
        force_scalar,
        PolarizedOutput::Operator(out),
    )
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
    trace_bundle(
        system,
        rays,
        input,
        force_scalar,
        PolarizedOutput::Field(out),
    )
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
        let len = 1 + rays[1..]
            .iter()
            .take_while(|r| r.wavelength_nm == wavelength)
            .count();
        let (group, rest) = rays.split_at(len);
        if !force_scalar
            && len > 1
            && let Some(program) = PacketProgram::compile(system, wavelength)
        {
            match &mut out {
                PolarizedOutput::Field(out) => {
                    for chunk in group.chunks(4) {
                        program.trace_packet_polarized(
                            chunk,
                            *input,
                            PolarizedOutput::Field(out),
                        )?;
                    }
                }
                PolarizedOutput::Operator(out) => {
                    for chunk in group.chunks(4) {
                        program.trace_packet_polarized(
                            chunk,
                            *input,
                            PolarizedOutput::Operator(out),
                        )?;
                    }
                }
            }
        } else {
            for &ray in group {
                let state =
                    PolarizedState::new(ray, system.object().nk(wavelength), None, Some(*input));
                out.finish_scalar(system, 0, state)?;
            }
        }
        rays = rest;
    }
    Ok(())
}

impl PolarizedOutput<'_> {
    pub fn finish_scalar(
        &mut self,
        system: &ResolvedSystem,
        start: usize,
        mut state: PolarizedState,
    ) -> Result<()> {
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
    pub fn trace_polarized(
        &self,
        rays: &[Ray],
        input: &JonesVector,
        out: &mut Vec<PolarizedBundleRay>,
    ) -> Result<()> {
        if rays
            .iter()
            .any(|ray| ray.wavelength_nm != self.wavelength_nm)
        {
            return trace_polarized_bundle(self.system, rays, input, false, out);
        }
        out.clear();
        out.reserve(rays.len());
        for chunk in rays.chunks(4) {
            self.trace_packet_polarized(chunk, *input, PolarizedOutput::Operator(out))?;
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
pub(super) struct C {
    pub re: F,
    pub im: F,
}

impl C {
    const ZERO: Self = Self::real(F::ZERO);
    const ONE: Self = Self::real(F::ONE);

    pub const fn real(re: F) -> Self {
        Self { re, im: F::ZERO }
    }

    fn broadcast(z: Index) -> Self {
        Self {
            re: F::splat(z.re),
            im: F::splat(z.im),
        }
    }

    pub fn lanes(z: [Index; 4]) -> Self {
        Self {
            re: F::new(z.map(|z| z.re)),
            im: F::new(z.map(|z| z.im)),
        }
    }

    #[inline]
    fn add(self, b: Self) -> Self {
        Self {
            re: self.re + b.re,
            im: self.im + b.im,
        }
    }

    #[inline]
    fn mul(self, b: Self) -> Self {
        Self {
            re: self.re * b.re - self.im * b.im,
            im: self.re * b.im + self.im * b.re,
        }
    }

    #[inline]
    fn scale(self, b: F) -> Self {
        Self {
            re: self.re * b,
            im: self.im * b,
        }
    }

    #[inline]
    fn select(mask: F, yes: Self, no: Self) -> Self {
        Self {
            re: mask.blend(yes.re, no.re),
            im: mask.blend(yes.im, no.im),
        }
    }

    fn lane(self, i: usize) -> Index {
        Index::new(self.re.to_array()[i], self.im.to_array()[i])
    }
}

#[derive(Clone, Copy)]
pub(super) struct Channels {
    pub s: C,
    pub p: C,
    pub real: bool,
}

impl Channels {
    pub const UNIT: Self = Self {
        s: C::ONE,
        p: C::ONE,
        real: true,
    };
}

#[derive(Clone, Copy)]
struct FieldPacket {
    re: V,
    im: V,
}

impl FieldPacket {
    #[inline]
    fn from_pair(s: V, p: V, x: C, y: C) -> Self {
        Self {
            re: s.scaled(x.re).plus(p.scaled(y.re)),
            im: s.scaled(x.im).plus(p.scaled(y.im)),
        }
    }

    #[inline]
    fn power(self) -> F {
        let Self { re, im } = self;
        (re.x * re.x + im.x * im.x) + (re.y * re.y + im.y * im.y) + (re.z * re.z + im.z * im.z)
    }

    fn lanes(self) -> [ComplexField; 4] {
        let re = self.re.into_lanes();
        let im = self.im.into_lanes();
        std::array::from_fn(|i| ComplexField::from_fn(|j, _| Index::new(re[i][j], im[i][j])))
    }
}

pub(super) struct LightPacket {
    input: JonesVector,
    launched: F,
    transported: F,
    field: [C; 2],
    field_axis: V,
    input_pair: (V, V),
    first_pair: (V, V),
    carried: (V, V),
    readout: [[C; 2]; 2],
    input_power: F,
    real_field: bool,
    real_readout: bool,
}

pub(super) struct LightHit {
    pub incoming: V,
    pub normal: V,
    pub outgoing: V,
    pub active: F,
    pub branch: F,
    pub reflected: F,
    pub channels: Channels,
}

impl LightPacket {
    pub fn new(input: JonesVector) -> Self {
        Self {
            input,
            launched: F::ZERO,
            transported: F::ZERO,
            field: [C::ZERO; 2],
            field_axis: V::ZERO,
            input_pair: (V::ZERO, V::ZERO),
            first_pair: (V::ZERO, V::ZERO),
            carried: (V::ZERO, V::ZERO),
            readout: [[C::ONE, C::ZERO], [C::ZERO, C::ONE]],
            input_power: F::ZERO,
            real_field: input.ex.im == 0.0 && input.ey.im == 0.0,
            real_readout: true,
        }
    }

    #[inline]
    pub fn apply<const OPERATOR: bool>(&mut self, hit: LightHit) {
        let LightHit {
            incoming,
            normal,
            outgoing,
            active,
            branch,
            reflected,
            channels,
        } = hit;
        let mut s = incident_s(incoming, normal);
        let mut p = s.cross(incoming);

        let launch = active & !self.launched;
        if launch.any() {
            if OPERATOR {
                self.input_pair = blend_pair(launch, (s, p), self.input_pair);
            }
            let x = C::broadcast(self.input.ex);
            let y = C::broadcast(self.input.ey);
            let field = FieldPacket::from_pair(s, p, x, y);
            self.field = [
                C::select(launch, x, self.field[0]),
                C::select(launch, y, self.field[1]),
            ];
            self.field_axis = V::blend(launch, s, self.field_axis);
            self.input_power = launch.blend(field.power(), self.input_power);
            self.launched |= launch;
        }

        let off_plane = branch & s.dot(outgoing).abs().cmp_gt(F::splat(1e-9));
        if off_plane.any() {
            let k = p.cross(s);
            let (turn, norm) = k.cross(outgoing).normalized();
            let use_turn = off_plane & norm.cmp_gt(F::splat(1e-9));
            s = V::blend(use_turn, turn, s);
            p = V::blend(use_turn, turn.cross(k), p);
        }
        let handedness = reflected.blend(-F::ONE, F::ONE);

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
            let (leave, norm) = p_cross.normalized();
            let valid_leave = norm.cmp_gt(F::splat(f64::MIN_POSITIVE)) & norm.is_finite();
            let p_leave = V::blend(valid_leave, leave, V::ZERO);
            self.accumulate_operator(branch, s, p, p_leave, channels);
        }
    }

    #[inline]
    fn accumulate_operator(&mut self, branch: F, s: V, p: V, p_leave: V, channels: Channels) {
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
        let aligned = a.abs().cmp_gt(F::splat(1.0 - 1e-9));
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
        let carry = branch & p_leave.dot(p_leave).cmp_gt(F::splat(f64::MIN_POSITIVE));
        self.carried = blend_pair(carry, carried, self.carried);

        let change = [[a, b], [c, d]];
        let previous = self.readout;
        self.real_readout &= channels.real;
        if self.real_readout {
            for i in 0..2 {
                let h0 = channels.s.re * (change[i][0] * a) + channels.p.re * (change[i][1] * b);
                let h1 = channels.s.re * (change[i][0] * c) + channels.p.re * (change[i][1] * d);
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

    #[inline]
    pub fn complete(
        &self,
        i: usize,
        summary: TraceSummary,
        field: ComplexField,
    ) -> PolarizedBundleRay {
        let launched = self.launched.move_mask() & (1 << i) != 0;
        let transported = self.transported.move_mask() & (1 << i) != 0;
        let pair = |(s, p): (V, V)| (s.into_lanes()[i], p.into_lanes()[i]);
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

    #[inline]
    pub fn complete_field(
        &self,
        i: usize,
        summary: TraceSummary,
        field: ComplexField,
    ) -> PolarizedFieldRay {
        PolarizedFieldRay {
            summary,
            field,
            input_power: self.input_power.to_array()[i],
        }
    }

    pub fn lane(&self, i: usize, field: ComplexField) -> Polarization {
        let launched = self.launched.move_mask() & (1 << i) != 0;
        let transported = self.transported.move_mask() & (1 << i) != 0;
        let pair = |(s, p): (V, V)| (s.into_lanes()[i], p.into_lanes()[i]);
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

    pub fn world_fields(&self, direction: V) -> [ComplexField; 4] {
        let s = self.field_axis;
        let (p, norm) = s.cross(direction).normalized();
        let p = V::blend(
            norm.cmp_gt(F::splat(f64::MIN_POSITIVE)) & norm.is_finite(),
            p,
            V::ZERO,
        );
        FieldPacket::from_pair(s, p, self.field[0], self.field[1]).lanes()
    }
}

#[inline]
fn incident_s(incoming: V, normal: V) -> V {
    let cross = incoming.cross(normal);
    let cross2 = cross.dot(cross);
    // Largest f64 whose correctly rounded square root is at most 1e-12.
    // Selecting before the square root gives both paths the same normalization.
    const DEGENERATE_CROSS2: f64 = 1.000_000_000_000_000_1e-24;
    let degenerate = cross2.cmp_le(F::splat(DEGENERATE_CROSS2));
    let use_x = incoming.x.abs().cmp_lt(F::splat(0.9));
    let seed = V {
        x: use_x.blend(F::ONE, F::ZERO),
        y: use_x.blend(F::ZERO, F::ONE),
        z: F::ZERO,
    };
    let axis = seed.minus(incoming.scaled(use_x.blend(incoming.x, incoming.y)));
    let reversed = incoming.dot(normal).cmp_gt(F::ZERO);
    let oriented = cross.scaled(reversed.blend(-F::ONE, F::ONE));
    let norm = degenerate.blend(axis.dot(axis), cross2).sqrt();
    V::blend(degenerate, axis, oriented).divided_by(norm)
}

#[inline]
fn blend_pair(mask: F, yes: (V, V), no: (V, V)) -> (V, V) {
    (V::blend(mask, yes.0, no.0), V::blend(mask, yes.1, no.1))
}
