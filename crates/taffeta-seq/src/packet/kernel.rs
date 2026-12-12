use taffeta_core::compensated::CompensatedSum;
use taffeta_core::fresnel::Index;
use taffeta_core::interaction::{BranchKind, Context, SimpleInteraction};
use taffeta_core::polarization::{JonesVector, branch_amplitudes};
use taffeta_core::{Hit, Ray, Vec3, snell};
use wide::{CmpGe, CmpGt, CmpLt};

use super::geometry::{Intersection, aperture_mask, intersect};
use super::lanes::{F, V, each, mask};
use super::polarized::{C, Channels, LightHit, LightPacket, PolarizedOutput};
use super::{BundleRay, Operation, PacketProgram};
use crate::Result;
use crate::polarized::{PolarizedState, return_branches, take_branches};
use crate::system::SurfaceRole;
use crate::trace::{BlockReason, SurfaceRecord, TraceBuffers, TraceState};

enum Output<'a> {
    Scalar(&'a mut TraceBuffers, &'a mut Vec<BundleRay>),
    Polarized(JonesVector, PolarizedOutput<'a>),
}

impl PacketProgram<'_> {
    pub(crate) fn trace_packet(
        &self,
        rays: &[Ray],
        reference: Option<&[f64]>,
        buffers: &mut TraceBuffers,
        out: &mut Vec<BundleRay>,
    ) -> Result<()> {
        self.trace_kernel::<false, false>(rays, reference, Output::Scalar(buffers, out))
    }

    pub(super) fn trace_packet_polarized(
        &self,
        rays: &[Ray],
        input: JonesVector,
        out: PolarizedOutput<'_>,
    ) -> Result<()> {
        match out {
            PolarizedOutput::Field(_) => {
                self.trace_kernel::<true, false>(rays, None, Output::Polarized(input, out))
            }
            PolarizedOutput::Operator(_) => {
                self.trace_kernel::<true, true>(rays, None, Output::Polarized(input, out))
            }
        }
    }

    #[inline]
    fn trace_kernel<const POLARIZED: bool, const OPERATOR: bool>(
        &self,
        rays: &[Ray],
        reference: Option<&[f64]>,
        output: Output<'_>,
    ) -> Result<()> {
        let mut light = if POLARIZED {
            let Output::Polarized(input, _) = &output else {
                unreachable!()
            };
            Some(LightPacket::new(*input))
        } else {
            None
        };
        let input: [Ray; 4] = std::array::from_fn(|i| rays.get(i).copied().unwrap_or(rays[0]));
        let mut p = V::from_lanes(input.map(|r| r.origin));
        let mut d = V::from_lanes(input.map(|r| r.direction));
        let mut energy = F::new(input.map(|r| r.energy));
        let mut n = F::splat(self.indices.object().re);
        let mut n_im = F::splat(self.indices.object().im);
        let mut active = mask(std::array::from_fn(|i| i < rays.len()));
        let mut fallback = [None; 4];
        let mut blocked = [None; 4];
        let mut image = [None; 4];
        let mut opl = [CompensatedSum::new(); 4];
        let mut path = [CompensatedSum::new(); 4];
        let mut polarized_opl = F::ZERO;
        let mut polarized_path = F::ZERO;
        let mut count = [0; 4];
        let mut tir = [0; 4];
        let mut throughput = F::ONE;
        let image_index = self.system.image_index();

        for (i, (op, row)) in self.ops.iter().zip(self.system.surfaces()).enumerate() {
            let (origin, incoming) = op.localize(p, d);
            let (incoming, norm) = incoming.normalized();
            let valid = origin.finite()
                & incoming.finite()
                & norm.cmp_ge(F::splat(1e-15))
                & energy.is_finite()
                & energy.cmp_ge(F::ZERO);
            let hit = intersect(op.profile, origin, incoming, op.aperture, active & valid);
            // The scalar loop validates interaction results even at a virtual hit
            // before deciding that a negative segment cannot be followed.
            let exceptional = !valid | hit.fallback | (hit.hit & hit.t.cmp_lt(F::ZERO));
            let found = active & hit.hit & !exceptional;
            let vignetted = !aperture_mask(op.aperture, hit.point);
            let front = incoming.dot(hit.normal).cmp_lt(F::ZERO);
            let normal = V::blend(front, hit.normal, hit.normal.scaled(-F::ONE));
            let mut channels = Channels::UNIT;
            let bend = op.bend::<POLARIZED>(
                Incident {
                    direction: incoming,
                    normal,
                    n,
                    n_im,
                    energy,
                    front,
                    found,
                },
                &hit,
                self.wavelength_nm,
                &mut channels,
            );
            let n_next = F::splat(op.n_next.re);
            let global_point = op.global_point(hit.point);
            let outgoing_direction = op.global_direction(bend.direction);
            let (direction, norm) = outgoing_direction.normalized();
            let outgoing_energy = energy * bend.weight;
            let good_output = if op.interaction == SimpleInteraction::Absorbing {
                !F::ZERO
            } else {
                global_point.finite()
                    & direction.finite()
                    & norm.cmp_ge(F::splat(1e-15))
                    & outgoing_energy.is_finite()
                    & outgoing_energy.cmp_ge(F::ZERO)
            };
            let retry = active & (exceptional | (found & (!good_output | bend.fallback)));
            let accepted = found & !retry;
            let crossed = accepted & bend.crossed;
            let reflected = accepted & bend.tir;
            let missed = active & !found & !retry;
            let absorbed = accepted & mask([op.interaction == SimpleInteraction::Absorbing; 4]);
            let clipped = accepted & vignetted & !absorbed;
            for lane in each(retry.move_mask()) {
                fallback[lane] = Some(i);
            }
            if row.role != SurfaceRole::Dummy {
                for lane in each(missed.move_mask()) {
                    blocked[lane] = Some(BlockReason::Miss { surface: row.index });
                }
                active &= !missed;
            }
            for lane in each(absorbed.move_mask()) {
                blocked[lane] = Some(BlockReason::Absorbed { surface: row.index });
            }
            for lane in each(clipped.move_mask()) {
                blocked[lane] = Some(BlockReason::Aperture { surface: row.index });
            }
            let segment_opl = match reference {
                Some(chief) => n * (hit.t - chief.get(i).copied().unwrap_or(0.0)),
                None => n * hit.t,
            };
            let segments = hit.t.to_array();
            let optical = segment_opl.to_array();
            let accepted_bits = accepted.move_mask();
            if POLARIZED {
                polarized_opl = accepted.blend(polarized_opl + segment_opl, polarized_opl);
                polarized_path = accepted.blend(polarized_path + hit.t, polarized_path);
                for lane in each(accepted_bits) {
                    count[lane] += 1;
                }
            } else if accepted_bits == 0b1111 {
                for lane in 0..4 {
                    path[lane].add(segments[lane]);
                    opl[lane].add(optical[lane]);
                    count[lane] += 1;
                }
            } else {
                for lane in each(accepted_bits) {
                    path[lane].add(segments[lane]);
                    opl[lane].add(optical[lane]);
                    count[lane] += 1;
                }
            }
            for lane in each(reflected.move_mask()) {
                tir[lane] += 1;
            }
            let n_after = crossed.blend(n_next, n);
            if !POLARIZED && Some(row.index) == image_index && accepted_bits != 0 {
                let before = d.into_lanes();
                let normals = op.global_direction(normal).into_lanes();
                let points = global_point.into_lanes();
                let local = hit.point.into_lanes();
                let directions = direction.into_lanes();
                let before_index = n.to_array();
                let after_index = n_after.to_array();
                let tir_bits = reflected.move_mask();
                let clipped_bits = vignetted.move_mask();
                for lane in each(accepted_bits) {
                    let kind = if tir_bits & (1 << lane) != 0 {
                        Some(BranchKind::TotalInternalReflection)
                    } else {
                        bend.kind
                    };
                    image[lane] = Some(SurfaceRecord {
                        index: row.index,
                        point: points[lane],
                        local: local[lane],
                        normal: normals[lane],
                        incoming: before[lane],
                        direction: kind.map_or(before[lane], |_| directions[lane]),
                        kind,
                        segment_mm: segments[lane],
                        opl_mm: optical[lane],
                        cumulative_opl_mm: opl[lane].value(),
                        n_before: before_index[lane],
                        n_after: after_index[lane],
                        vignetted: clipped_bits & (1 << lane) != 0,
                        incident_angle_deg: (-before[lane].dot(&normals[lane]))
                            .clamp(-1.0, 1.0)
                            .acos()
                            .to_degrees(),
                    });
                }
            }

            let outgoing = accepted & !absorbed;
            if POLARIZED && let Some(light) = &mut light {
                light.apply::<OPERATOR>(LightHit {
                    incoming: d,
                    normal: op.global_direction(normal),
                    outgoing: outgoing_direction,
                    active: accepted,
                    branch: outgoing,
                    reflected: !bend.crossed,
                    channels,
                });
            }
            throughput = (outgoing & energy.cmp_gt(F::ZERO))
                .blend(throughput * (outgoing_energy / energy), throughput);
            p = V::blend(outgoing, global_point, p);
            d = V::blend(outgoing, direction, d);
            n = n_after;
            n_im = crossed.blend(F::splat(op.n_next.im), n_im);
            energy = outgoing.blend(outgoing_energy, energy);
            active &= !(retry | clipped | absorbed);
            if active.none() {
                break;
            }
        }

        let origins = p.into_lanes();
        let directions = d.into_lanes();
        let energies = energy.to_array();
        let media = n.to_array();
        let imaginary = n_im.to_array();
        let weights = throughput.to_array();
        let polarized_opl = polarized_opl.to_array();
        let polarized_path = polarized_path.to_array();
        let fields = light.as_ref().map(|light| light.world_fields(d));
        let mut output = output;
        for lane in 0..rays.len() {
            let state = TraceState {
                current: Ray {
                    origin: origins[lane],
                    direction: directions[lane],
                    energy: energies[lane],
                    wavelength_nm: self.wavelength_nm,
                },
                n_current: Index::new(media[lane], imaginary[lane]),
                opl: opl[lane],
                path: path[lane],
                throughput: weights[lane],
                tir: tir[lane],
                reached: count[lane],
            };
            match &mut output {
                Output::Scalar(buffers, out) if !POLARIZED => {
                    let summary = if let Some(start) = fallback[lane] {
                        let result = buffers.resume_image(
                            self.system,
                            &self.indices,
                            start,
                            state,
                            reference,
                        )?;
                        image[lane] = buffers.records().first().copied().or(image[lane]);
                        result
                    } else {
                        state.finish(blocked[lane])
                    };
                    out.push(BundleRay {
                        summary,
                        image: image[lane],
                    });
                }
                Output::Polarized(_, out) if POLARIZED => {
                    let medium = state.n_current;
                    let mut summary = state.finish(blocked[lane]);
                    summary.opl_mm = polarized_opl[lane];
                    summary.path_mm = polarized_path[lane];
                    if let (Some(light), Some(fields)) = (&light, &fields) {
                        if let Some(start) = fallback[lane] {
                            let state = PolarizedState {
                                summary,
                                medium,
                                light: light.lane(lane, fields[lane]),
                            };
                            out.finish_scalar(self.system, start, state)?;
                        } else {
                            match out {
                                PolarizedOutput::Field(out) if !OPERATOR => {
                                    out.push(light.complete_field(lane, summary, fields[lane]))
                                }
                                PolarizedOutput::Operator(out) if OPERATOR => {
                                    out.push(light.complete(lane, summary, fields[lane]))
                                }
                                _ => unreachable!(),
                            }
                        }
                    }
                }
                _ => unreachable!(),
            }
        }
        Ok(())
    }
}

struct Bend {
    direction: V,
    weight: F,
    kind: Option<BranchKind>,
    crossed: F,
    tir: F,
    fallback: F,
}

#[derive(Clone, Copy)]
struct Incident {
    direction: V,
    normal: V,
    n: F,
    n_im: F,
    energy: F,
    front: F,
    found: F,
}

impl Operation<'_> {
    #[inline]
    fn localize(&self, p: V, d: V) -> (V, V) {
        if let Some((offset, _)) = self.translation {
            return (p.translated(offset), d);
        }
        let frame = &self.surface.frame;
        (
            V::from_lanes(p.into_lanes().map(|p| frame.to_local_point(p))),
            V::from_lanes(d.into_lanes().map(|d| frame.to_local_direction(d))),
        )
    }

    #[inline]
    fn global_point(&self, point: V) -> V {
        if let Some((_, offset)) = self.translation {
            point.translated(offset)
        } else {
            V::from_lanes(
                point
                    .into_lanes()
                    .map(|p| self.surface.frame.to_global_point(p)),
            )
        }
    }

    #[inline]
    fn global_direction(&self, direction: V) -> V {
        if self.translation.is_some() {
            direction
        } else {
            V::from_lanes(
                direction
                    .into_lanes()
                    .map(|d| self.surface.frame.to_global_direction(d)),
            )
        }
    }

    #[inline]
    fn bend<const POLARIZED: bool>(
        &self,
        incident: Incident,
        hit: &Intersection,
        wavelength: f64,
        channels: &mut Channels,
    ) -> Bend {
        let Incident {
            direction: d,
            normal,
            n,
            n_im,
            energy,
            front,
            found,
        } = incident;
        let mut bend = Bend {
            direction: d,
            weight: F::ONE,
            kind: None,
            crossed: F::ZERO,
            tir: F::ZERO,
            fallback: F::ZERO,
        };
        let branching = match self.interaction {
            SimpleInteraction::PassThrough => {
                bend.kind = Some(BranchKind::Transmitted);
                bend.crossed = !F::ZERO;
                return bend;
            }
            SimpleInteraction::Absorbing => return bend,
            SimpleInteraction::Refractive(refract) => refract.branching,
            SimpleInteraction::Reflective(reflect) => reflect.branching,
        };
        let dot = d.dot(normal);
        let reflected = d.minus(normal.scaled(F::splat(2.0) * dot));
        let reflect = matches!(self.interaction, SimpleInteraction::Reflective(_));
        let cos = (-dot).max(F::ZERO).min(F::ONE);
        if reflect {
            bend.kind = Some(BranchKind::Reflected);
            bend.direction = reflected;
        } else {
            let n2 = F::splat(self.n_next.re);
            let eta = n / n2;
            let ci = dot.cmp_gt(F::ZERO).blend(dot, -dot);
            let k = F::ONE - eta * eta * (F::ONE - ci * ci);
            bend.tir = k.cmp_lt(F::ZERO);
            bend.crossed = !bend.tir;
            bend.kind = Some(BranchKind::Refracted);
            let against = V::blend(dot.cmp_gt(F::ZERO), normal.scaled(-F::ONE), normal);
            let refracted = d
                .scaled(eta)
                .plus(against.scaled(eta * ci - k.sqrt()))
                .normalized()
                .0;
            bend.direction = V::blend(bend.tir, reflected, refracted);
        }
        if !reflect && self.bare_fresnel {
            let (t, valid, transmission) =
                transmission::<POLARIZED>(n, F::splat(self.n_next.re), cos);
            bend.weight = bend.tir.blend(F::ONE, t);
            bend.fallback = !bend.tir & !valid;
            if POLARIZED {
                *channels = transmission;
                if (found & bend.tir).any() {
                    self.polarized_channels(
                        incident,
                        hit,
                        wavelength,
                        found & bend.tir,
                        &mut bend,
                        channels,
                    );
                }
            } else if branching {
                bend.fallback |= !bend.tir & energy.cmp_gt(F::splat(f64::MAX / 2.0));
            }
        } else if POLARIZED {
            if found.any() {
                self.polarized_channels(incident, hit, wavelength, found, &mut bend, channels);
            }
        } else if let Some(coating) = self.coating {
            let mut weights = [1.0; 4];
            let mut secondary = [false; 4];
            let cos = cos.to_array();
            let front = front.move_mask();
            let n = n.to_array();
            let n_im = n_im.to_array();
            let energies = energy.to_array();
            let directions = d.into_lanes();
            let normals = normal.into_lanes();
            for i in each((found & !bend.tir).move_mask()) {
                let power = coating.answer(
                    cos[i],
                    wavelength,
                    Index::new(n[i], n_im[i]),
                    self.n_next,
                    front & (1 << i) != 0,
                    &mut None,
                );
                let (r, t) = (power.r(), power.t());
                weights[i] = if reflect { r } else { t };
                // A failed secondary ray is still a scalar error, even when
                // the sequential caller only follows the primary.
                let weight = if reflect { t } else { r };
                if branching && weight > 0.0 {
                    let direction = if reflect {
                        snell::refract(&directions[i], &normals[i], n[i], self.n_next.re)
                    } else {
                        Some(snell::reflect(&directions[i], &normals[i]))
                    };
                    secondary[i] = direction.is_some_and(|direction| {
                        Ray::new(
                            Vec3::zeros(),
                            self.surface.frame.to_global_direction(direction),
                            wavelength,
                            energies[i] * weight,
                        )
                        .is_err()
                    });
                }
            }
            bend.weight = F::new(weights);
            bend.fallback = mask(secondary);
        }
        bend
    }

    /// The scalar fused interaction door for coated and complex-amplitude lanes.
    fn polarized_channels(
        &self,
        incident: Incident,
        hit: &Intersection,
        wavelength: f64,
        lanes: F,
        bend: &mut Bend,
        channels: &mut Channels,
    ) {
        let Incident {
            direction,
            normal,
            n,
            n_im,
            front,
            ..
        } = incident;
        let incoming = direction.into_lanes();
        let normals = normal.into_lanes();
        let points = hit.point.into_lanes();
        let times = hit.t.to_array();
        let n = n.to_array();
        let n_im = n_im.to_array();
        let front = front.move_mask();
        let mut directions = bend.direction.into_lanes();
        let mut weights = bend.weight.to_array();
        let mut s = channels.s.re.to_array().map(|re| Index::new(re, 0.0));
        let mut p = channels.p.re.to_array().map(|re| Index::new(re, 0.0));
        let mut branches = take_branches();
        for i in each(lanes.move_mask()) {
            let hit = Hit {
                t: times[i],
                point: points[i],
                normal: normals[i],
                front_face: front & (1 << i) != 0,
            };
            let ctx = Context::new(
                incoming[i],
                &hit,
                Index::new(n[i], n_im[i]),
                self.n_next,
                wavelength,
                self.coating,
            )
            .with_amplitudes();
            branches.clear();
            self.surface.interaction.interact(&ctx, &mut branches);
            if let Some(primary) = branches.first() {
                let amplitudes = branch_amplitudes(&ctx, primary, self.surface.interaction.kind());
                directions[i] = primary.direction;
                weights[i] = primary.weight;
                s[i] = amplitudes.s;
                p[i] = amplitudes.p;
            }
        }
        bend.direction = V::from_lanes(directions);
        bend.weight = F::new(weights);
        *channels = Channels {
            s: C::lanes(s),
            p: C::lanes(p),
            real: s.iter().chain(&p).all(|z| z.im == 0.0),
        };
        return_branches(branches);
    }
}

/// Real Fresnel powers, retaining the grouping of the transparent scalar
/// amplitude calculation. If its radicand crosses the critical angle due to
/// rounding while Snell's does not, the scalar complex path settles that lane.
#[inline]
fn transmission<const POLARIZED: bool>(n1: F, n2: F, cos: F) -> (F, F, Channels) {
    let s1 = (F::ONE - cos * cos).max(F::ZERO).sqrt();
    let s2 = s1 * n1 * n2 / (n2 * n2);
    let k = F::ONE - s2 * s2;
    let c2 = k.sqrt();
    let a = n1 * cos;
    let b = n2 * c2;
    let ab = a + b;
    let pden = n2 * cos + n1 * c2;
    let ts = (a * 2.0) * ab / (ab * ab);
    let tp = (a * 2.0) * pden / (pden * pden);
    let flux = a.cmp_gt(F::ZERO).blend(b / a, F::ZERO);
    let ps = (ts * ts * flux).max(F::ZERO);
    let pp = (tp * tp * flux).max(F::ZERO);
    let t = F::splat(0.5) * (ps + pp);
    let channels = if POLARIZED {
        let amplitude = |raw: F, power: F| {
            let target = power.sqrt();
            let norm = raw.abs();
            (norm.cmp_gt(F::splat(f64::MIN_POSITIVE)) & target.cmp_gt(F::ZERO))
                .blend(raw * (target / norm), target)
        };
        Channels {
            s: C::real(amplitude(ts, ps)),
            p: C::real(amplitude(tp, pp)),
            real: true,
        }
    } else {
        Channels::UNIT
    };
    (
        t,
        k.cmp_ge(F::ZERO) & ts.is_finite() & tp.is_finite() & flux.is_finite(),
        channels,
    )
}
