use taffeta_core::compensated::CompensatedSum;
use taffeta_core::fresnel::Index;
use taffeta_core::interaction::{BranchKind, Context, SimpleInteraction};
use taffeta_core::polarization::{JonesVector, branch_amplitudes};
use taffeta_core::{Hit, Ray, Vec3, snell};

use super::geometry::{Intersection, aperture_mask, intersect};
#[cfg(target_arch = "x86_64")]
use super::lanes::Avx2;
use super::lanes::{Fallback, Lanes, Simd4, V, each};
use super::polarized::{C, Channels, LightHit, LightPacket, PolarizedOutput};
use super::{BundleRay, Operation, PacketProgram};
use crate::Result;
use crate::polarized::{PolarizedState, return_branches, take_branches};
use crate::system::SurfaceRole;
use crate::trace::{BlockReason, SurfaceRecord, TraceBuffers, TraceState};

#[derive(Clone, Copy)]
struct SimdSum<F: Lanes> {
    sum: F,
    comp: F,
}

impl<F: Lanes> SimdSum<F> {
    #[inline(always)]
    fn new(simd: F::Simd) -> Self {
        let z = simd.zero();
        Self { sum: z, comp: z }
    }

    #[inline(always)]
    fn add_masked(&mut self, mask: F, term: F) {
        let sum = self.sum + term;
        let finite = sum.is_finite();
        let ge = self.sum.abs().cmp_ge(term.abs());
        let larger = ge.blend(self.sum, term);
        let smaller = ge.blend(term, self.sum);
        let next_comp = finite.blend(self.comp + ((larger - sum) + smaller), self.comp);
        self.comp = mask.blend(next_comp, self.comp);
        self.sum = mask.blend(sum, self.sum);
    }

    #[inline(always)]
    fn value(self) -> F {
        self.sum + self.comp
    }

    #[inline(always)]
    fn into_lane(self, i: usize) -> CompensatedSum {
        let mut c = CompensatedSum::new();
        c.add(self.sum.to_array()[i]);
        c.add(self.comp.to_array()[i]);
        c
    }
}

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
        self.trace_bundle_scalar(rays, reference, buffers, out)
    }

    pub(super) fn trace_bundle_scalar(
        &self,
        rays: &[Ray],
        reference: Option<&[f64]>,
        buffers: &mut TraceBuffers,
        out: &mut Vec<BundleRay>,
    ) -> Result<()> {
        #[cfg(target_arch = "x86_64")]
        if let Some(v3) = pulp::x86::V3::try_new() {
            struct Run<'a, 'b> {
                program: &'a PacketProgram<'b>,
                simd: Avx2,
                rays: &'a [Ray],
                reference: Option<&'a [f64]>,
                buffers: &'a mut TraceBuffers,
                out: &'a mut Vec<BundleRay>,
            }
            impl pulp::NullaryFnOnce for Run<'_, '_> {
                type Output = Result<()>;

                #[inline(always)]
                fn call(self) -> Self::Output {
                    for chunk in self.rays.chunks(4) {
                        self.program.trace_kernel_body::<_, false, false>(
                            self.simd,
                            chunk,
                            self.reference,
                            Output::Scalar(self.buffers, self.out),
                        )?;
                    }
                    Ok(())
                }
            }
            return v3.vectorize(Run {
                program: self,
                simd: Avx2(v3),
                rays,
                reference,
                buffers,
                out,
            });
        }
        self.trace_bundle_scalar_fallback(rays, reference, buffers, out)
    }

    pub(super) fn trace_bundle_scalar_fallback(
        &self,
        rays: &[Ray],
        reference: Option<&[f64]>,
        buffers: &mut TraceBuffers,
        out: &mut Vec<BundleRay>,
    ) -> Result<()> {
        for chunk in rays.chunks(4) {
            self.trace_kernel_body::<_, false, false>(Fallback, chunk, reference, Output::Scalar(buffers, out))?;
        }
        Ok(())
    }

    pub(super) fn trace_bundle_polarized(
        &self,
        rays: &[Ray],
        input: JonesVector,
        out: PolarizedOutput<'_>,
    ) -> Result<()> {
        match out {
            PolarizedOutput::Field(out) => {
                self.trace_bundle_polarized_mode::<false>(rays, input, PolarizedOutput::Field(out))
            }
            PolarizedOutput::Operator(out) => {
                self.trace_bundle_polarized_mode::<true>(rays, input, PolarizedOutput::Operator(out))
            }
        }
    }

    fn trace_bundle_polarized_mode<const OPERATOR: bool>(
        &self,
        rays: &[Ray],
        input: JonesVector,
        out: PolarizedOutput<'_>,
    ) -> Result<()> {
        #[cfg(target_arch = "x86_64")]
        if let Some(v3) = pulp::x86::V3::try_new() {
            struct Run<'a, 'b, const OPERATOR: bool> {
                program: &'a PacketProgram<'b>,
                simd: Avx2,
                rays: &'a [Ray],
                input: JonesVector,
                out: PolarizedOutput<'a>,
            }
            impl<const OPERATOR: bool> pulp::NullaryFnOnce for Run<'_, '_, OPERATOR> {
                type Output = Result<()>;

                #[inline(always)]
                fn call(self) -> Self::Output {
                    self.program
                        .trace_bundle_polarized_with::<_, OPERATOR>(self.simd, self.rays, self.input, self.out)
                }
            }
            return v3.vectorize(Run::<OPERATOR> {
                program: self,
                simd: Avx2(v3),
                rays,
                input,
                out,
            });
        }
        self.trace_bundle_polarized_with::<_, OPERATOR>(Fallback, rays, input, out)
    }

    #[inline(always)]
    fn trace_bundle_polarized_with<S: Simd4, const OPERATOR: bool>(
        &self,
        simd: S,
        rays: &[Ray],
        input: JonesVector,
        mut out: PolarizedOutput<'_>,
    ) -> Result<()> {
        for chunk in rays.chunks(4) {
            let output = match &mut out {
                PolarizedOutput::Field(out) => Output::Polarized(input, PolarizedOutput::Field(out)),
                PolarizedOutput::Operator(out) => Output::Polarized(input, PolarizedOutput::Operator(out)),
            };
            self.trace_kernel_body::<S, true, OPERATOR>(simd, chunk, None, output)?;
        }
        Ok(())
    }

    #[inline(always)]
    fn trace_kernel_body<S: Simd4, const POLARIZED: bool, const OPERATOR: bool>(
        &self,
        simd: S,
        rays: &[Ray],
        reference: Option<&[f64]>,
        output: Output<'_>,
    ) -> Result<()> {
        let zero = simd.zero();
        let one = simd.one();
        let mut light = if POLARIZED {
            let Output::Polarized(input, _) = &output else {
                unreachable!()
            };
            Some(LightPacket::new(simd, *input))
        } else {
            None
        };
        let input: [Ray; 4] = std::array::from_fn(|i| rays.get(i).copied().unwrap_or(rays[0]));
        let mut p = V::<S::F>::from_lanes(simd, input.map(|r| r.origin));
        let mut d = V::<S::F>::from_lanes(simd, input.map(|r| r.direction));
        let mut energy = simd.load(input.map(|r| r.energy));
        let mut n = simd.splat(self.indices.object().re);
        let mut n_im = simd.splat(self.indices.object().im);
        let mut active = simd.mask(std::array::from_fn(|i| i < rays.len()));
        let mut fallback = [None; 4];
        let mut blocked = [None; 4];
        let mut image = [None; 4];
        let mut opl = SimdSum::new(simd);
        let mut path = SimdSum::new(simd);
        let mut polarized_opl = zero;
        let mut polarized_path = zero;
        let mut count = [0; 4];
        let mut tir = [0; 4];
        let mut throughput = one;
        let image_index = self.system.image_index();
        // The loss of each lane's medium, and `∫α ds` so far. The path does not
        // depend on the energy, so one exponential at the end serves them all.
        let absorbs = self.indices.absorbs();
        let mut alpha = simd.splat(self.indices.absorbed_per_mm(None));
        let mut depth = zero;

        for (i, (op, row)) in self.ops.iter().zip(self.system.surfaces()).enumerate() {
            let (origin, incoming) = op.localize(simd, p, d);
            let (incoming, norm) = incoming.normalized();
            let valid = origin.finite()
                & incoming.finite()
                & norm.cmp_ge(simd.splat(1e-15))
                & energy.is_finite()
                & energy.cmp_ge(zero);
            let hit = intersect(simd, op.profile, origin, incoming, op.aperture, active & valid);
            // The scalar loop validates interaction results even at a virtual hit
            // before deciding that a negative segment cannot be followed.
            let exceptional = !valid | hit.fallback | (hit.hit & hit.t.cmp_lt(zero));
            let found = active & hit.hit & !exceptional;
            let vignetted = !aperture_mask(simd, op.aperture, hit.point);
            let front = incoming.dot(hit.normal).cmp_lt(zero);
            let normal = V::blend(front, hit.normal, hit.normal.scaled(-one));
            let mut channels = Channels::unit(simd);
            let bend = op.bend::<S::F, POLARIZED>(
                simd,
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
            let n_next = simd.splat(op.n_next.re);
            let global_point = op.global_point(simd, hit.point);
            let outgoing_direction = op.global_direction(simd, bend.direction);
            let (direction, norm) = outgoing_direction.normalized();
            let outgoing_energy = energy * bend.weight;
            let good_output = if op.interaction == SimpleInteraction::Absorbing {
                !zero
            } else {
                global_point.finite()
                    & direction.finite()
                    & norm.cmp_ge(simd.splat(1e-15))
                    & outgoing_energy.is_finite()
                    & outgoing_energy.cmp_ge(zero)
            };
            let retry = active & (exceptional | (found & (!good_output | bend.fallback)));
            let accepted = found & !retry;
            let crossed = accepted & bend.crossed;
            let reflected = accepted & bend.tir;
            let missed = active & !found & !retry;
            let absorbed = if op.interaction == SimpleInteraction::Absorbing {
                accepted
            } else {
                zero
            };
            let clipped = accepted & vignetted & !absorbed;
            if (retry | missed | absorbed | clipped | reflected).any() {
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
                for lane in each(reflected.move_mask()) {
                    tir[lane] += 1;
                }
            }
            let segment_opl = match reference {
                Some(chief) => n * (hit.t - chief.get(i).copied().unwrap_or(0.0)),
                None => n * hit.t,
            };
            if absorbs {
                depth = accepted.blend(depth + alpha * hit.t, depth);
                alpha = crossed.blend(simd.splat(op.absorbed_per_mm), alpha);
            }
            let accepted_bits = accepted.move_mask();
            if POLARIZED {
                polarized_opl = accepted.blend(polarized_opl + segment_opl, polarized_opl);
                polarized_path = accepted.blend(polarized_path + hit.t, polarized_path);
            } else {
                path.add_masked(accepted, hit.t);
                opl.add_masked(accepted, segment_opl);
            }
            if accepted_bits == 0b1111 {
                for c in &mut count {
                    *c += 1;
                }
            } else {
                for lane in each(accepted_bits) {
                    count[lane] += 1;
                }
            }
            let n_after = crossed.blend(n_next, n);
            if !POLARIZED && Some(row.index) == image_index && accepted_bits != 0 {
                let segments = hit.t.to_array();
                let optical = segment_opl.to_array();
                let cumulative = opl.value().to_array();
                let before = d.into_lanes();
                let normals = op.global_direction(simd, normal).into_lanes();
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
                        cumulative_opl_mm: cumulative[lane],
                        n_before: before_index[lane],
                        n_after: after_index[lane],
                        vignetted: clipped_bits & (1 << lane) != 0,
                        incident_angle_deg: (-before[lane].dot(&normals[lane])).clamp(-1.0, 1.0).acos().to_degrees(),
                    });
                }
            }

            let outgoing = accepted & !absorbed;
            if POLARIZED && let Some(light) = &mut light {
                light.apply::<OPERATOR>(
                    simd,
                    LightHit {
                        incoming: d,
                        normal: op.global_direction(simd, normal),
                        outgoing: outgoing_direction,
                        active: accepted,
                        branch: outgoing,
                        reflected: !bend.crossed,
                        channels,
                    },
                );
            }
            throughput = (outgoing & energy.cmp_gt(zero)).blend(throughput * (outgoing_energy / energy), throughput);
            p = V::blend(outgoing, global_point, p);
            d = V::blend(outgoing, direction, d);
            n = n_after;
            n_im = crossed.blend(simd.splat(op.n_next.im), n_im);
            energy = outgoing.blend(outgoing_energy, energy);
            active &= !(retry | clipped | absorbed);
            if active.none() {
                break;
            }
        }

        let origins = p.into_lanes();
        let directions = d.into_lanes();
        let mut energies = energy.to_array();
        let media = n.to_array();
        let imaginary = n_im.to_array();
        let mut weights = throughput.to_array();
        let (alpha, mut kept) = (alpha.to_array(), [1.0; 4]);
        if absorbs {
            kept = depth.to_array().map(|depth: f64| (-depth).exp());
            for lane in 0..4 {
                energies[lane] *= kept[lane];
                weights[lane] *= kept[lane];
            }
        }
        let opl_values = if POLARIZED {
            polarized_opl.to_array()
        } else {
            opl.value().to_array()
        };
        let path_values = if POLARIZED {
            polarized_path.to_array()
        } else {
            path.value().to_array()
        };
        let fields = light.as_ref().map(|light| light.world_fields(simd, d));
        let mut output = output;
        for lane in 0..rays.len() {
            let current = Ray {
                origin: origins[lane],
                direction: directions[lane],
                energy: energies[lane],
                wavelength_nm: self.wavelength_nm,
            };
            match &mut output {
                Output::Scalar(buffers, out) if !POLARIZED => {
                    let summary = if let Some(start) = fallback[lane] {
                        let state = TraceState {
                            current,
                            n_current: Index::new(media[lane], imaginary[lane]),
                            opl: opl.into_lane(lane),
                            path: path.into_lane(lane),
                            throughput: weights[lane],
                            tir: tir[lane],
                            reached: count[lane],
                        };
                        let result =
                            buffers.resume_image(self.system, &self.indices, (start, state, alpha[lane]), reference)?;
                        image[lane] = buffers.records().first().copied().or(image[lane]);
                        result
                    } else {
                        crate::trace::TraceSummary {
                            blocked: blocked[lane],
                            total_internal_reflections: tir[lane],
                            exit: current,
                            opl_mm: opl_values[lane],
                            path_mm: path_values[lane],
                            throughput: weights[lane],
                            reached: count[lane],
                        }
                    };
                    out.push(BundleRay {
                        summary,
                        image: image[lane],
                    });
                }
                Output::Polarized(_, out) if POLARIZED => {
                    let medium = Index::new(media[lane], imaginary[lane]);
                    let summary = crate::trace::TraceSummary {
                        blocked: blocked[lane],
                        total_internal_reflections: tir[lane],
                        exit: current,
                        opl_mm: opl_values[lane],
                        path_mm: path_values[lane],
                        throughput: weights[lane],
                        reached: count[lane],
                    };
                    if let (Some(light), Some(fields)) = (&light, &fields) {
                        if let Some(start) = fallback[lane] {
                            let mut state = PolarizedState {
                                summary,
                                medium,
                                absorbed_per_mm: alpha[lane],
                                light: light.lane(lane, fields[lane]),
                            };
                            if absorbs {
                                state.light.scale(kept[lane]);
                            }
                            out.finish_scalar(self.system, start, state)?;
                        } else {
                            match out {
                                PolarizedOutput::Field(out) if !OPERATOR => {
                                    let mut ray = light.complete_field(lane, summary, fields[lane]);
                                    if absorbs {
                                        ray.scale(kept[lane]);
                                    }
                                    out.push(ray);
                                }
                                PolarizedOutput::Operator(out) if OPERATOR => {
                                    let mut ray = light.complete(lane, summary, fields[lane]);
                                    if absorbs {
                                        ray.scale(kept[lane]);
                                    }
                                    out.push(ray);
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

struct Bend<F: Lanes> {
    direction: V<F>,
    weight: F,
    kind: Option<BranchKind>,
    crossed: F,
    tir: F,
    fallback: F,
}

#[derive(Clone, Copy)]
struct Incident<F: Lanes> {
    direction: V<F>,
    normal: V<F>,
    n: F,
    n_im: F,
    energy: F,
    front: F,
    found: F,
}

impl Operation<'_> {
    #[inline(always)]
    fn localize<F: Lanes>(&self, simd: F::Simd, p: V<F>, d: V<F>) -> (V<F>, V<F>) {
        if let Some((offset, _)) = self.translation {
            return (p.translated(offset), d);
        }
        let frame = &self.surface.frame;
        (
            V::from_lanes(simd, p.into_lanes().map(|p| frame.to_local_point(p))),
            V::from_lanes(simd, d.into_lanes().map(|d| frame.to_local_direction(d))),
        )
    }

    #[inline(always)]
    fn global_point<F: Lanes>(&self, simd: F::Simd, point: V<F>) -> V<F> {
        if let Some((_, offset)) = self.translation {
            point.translated(offset)
        } else {
            V::from_lanes(simd, point.into_lanes().map(|p| self.surface.frame.to_global_point(p)))
        }
    }

    #[inline(always)]
    fn global_direction<F: Lanes>(&self, simd: F::Simd, direction: V<F>) -> V<F> {
        if self.translation.is_some() {
            direction
        } else {
            V::from_lanes(
                simd,
                direction
                    .into_lanes()
                    .map(|d| self.surface.frame.to_global_direction(d)),
            )
        }
    }

    #[inline(always)]
    fn bend<F: Lanes, const POLARIZED: bool>(
        &self,
        simd: F::Simd,
        incident: Incident<F>,
        hit: &Intersection<F>,
        wavelength: f64,
        channels: &mut Channels<F>,
    ) -> Bend<F> {
        let zero = simd.zero();
        let one = simd.one();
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
            weight: one,
            kind: None,
            crossed: zero,
            tir: zero,
            fallback: zero,
        };
        let branching = match self.interaction {
            SimpleInteraction::PassThrough => {
                bend.kind = Some(BranchKind::Transmitted);
                bend.crossed = !zero;
                return bend;
            }
            SimpleInteraction::Absorbing => return bend,
            SimpleInteraction::Refractive(refract) => refract.branching,
            SimpleInteraction::Reflective(reflect) => reflect.branching,
        };
        let dot = d.dot(normal);
        let reflected = d.minus(normal.scaled(simd.splat(2.0) * dot));
        let reflect = matches!(self.interaction, SimpleInteraction::Reflective(_));
        let cos = (-dot).max(zero).min(one);
        if reflect {
            bend.kind = Some(BranchKind::Reflected);
            bend.direction = reflected;
        } else {
            let n2 = simd.splat(self.n_next.re);
            let eta = n / n2;
            let ci = dot.cmp_gt(zero).blend(dot, -dot);
            let k = one - eta * eta * (one - ci * ci);
            bend.tir = k.cmp_lt(zero);
            bend.crossed = !bend.tir;
            bend.kind = Some(BranchKind::Refracted);
            let against = V::blend(dot.cmp_gt(zero), normal.scaled(-one), normal);
            let refracted = d.scaled(eta).plus(against.scaled(eta * ci - k.sqrt())).normalized().0;
            bend.direction = V::blend(bend.tir, reflected, refracted);
        }
        if !reflect && self.bare_fresnel {
            let (t, valid, transmission) = transmission::<F, POLARIZED>(simd, n, simd.splat(self.n_next.re), cos);
            bend.weight = bend.tir.blend(one, t);
            bend.fallback = !bend.tir & !valid;
            if POLARIZED {
                *channels = transmission;
                if (found & bend.tir).any() {
                    self.polarized_channels(incident, hit, wavelength, found & bend.tir, &mut bend, channels);
                }
            } else if branching {
                bend.fallback |= !bend.tir & energy.cmp_gt(simd.splat(f64::MAX / 2.0));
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
            bend.weight = simd.load(weights);
            bend.fallback = simd.mask(secondary);
        }
        bend
    }

    #[inline(always)]
    fn polarized_channels<F: Lanes>(
        &self,
        incident: Incident<F>,
        hit: &Intersection<F>,
        wavelength: f64,
        lanes: F,
        bend: &mut Bend<F>,
        channels: &mut Channels<F>,
    ) {
        let simd = lanes.simd();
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
        bend.direction = V::from_lanes(simd, directions);
        bend.weight = simd.load(weights);
        *channels = Channels {
            s: C::lanes(simd, s),
            p: C::lanes(simd, p),
            real: s.iter().chain(&p).all(|z| z.im == 0.0),
        };
        return_branches(branches);
    }
}

/// Real Fresnel powers, retaining the grouping of the transparent scalar
/// amplitude calculation. If its radicand crosses the critical angle due to
/// rounding while Snell's does not, the scalar complex path settles that lane.
#[inline(always)]
fn transmission<F: Lanes, const POLARIZED: bool>(simd: F::Simd, n1: F, n2: F, cos: F) -> (F, F, Channels<F>) {
    let zero = simd.zero();
    let one = simd.one();
    let s1 = (one - cos * cos).max(zero).sqrt();
    let s2 = s1 * n1 * n2 / (n2 * n2);
    let k = one - s2 * s2;
    let c2 = k.sqrt();
    let a = n1 * cos;
    let b = n2 * c2;
    let ab = a + b;
    let pden = n2 * cos + n1 * c2;
    let ts = (a * 2.0) * ab / (ab * ab);
    let tp = (a * 2.0) * pden / (pden * pden);
    let flux = a.cmp_gt(zero).blend(b / a, zero);
    let ps = (ts * ts * flux).max(zero);
    let pp = (tp * tp * flux).max(zero);
    let t = simd.splat(0.5) * (ps + pp);
    let channels = if POLARIZED {
        let sqrt_flux = flux.max(zero).sqrt();
        Channels {
            s: C::real(simd, ts * sqrt_flux),
            p: C::real(simd, tp * sqrt_flux),
            real: true,
        }
    } else {
        Channels::unit(simd)
    };
    (
        t,
        k.cmp_ge(zero) & ts.is_finite() & tp.is_finite() & flux.is_finite(),
        channels,
    )
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use std::hint::black_box;
    use std::sync::Arc;
    use std::time::Instant;

    use taffeta_core::aperture::Aperture;
    use taffeta_core::fresnel::Index;
    use taffeta_core::geometry::{Asphere, Conic};
    use taffeta_core::interaction::{PassThrough, Reflective, Refractive};
    use taffeta_core::material::{Constant, MaterialLibrary, Vacuum};
    use taffeta_core::polarization::JonesVector;
    use taffeta_core::{CoordinateBreak, Ray, Surface, Vec3};

    use super::*;
    use crate::aiming::{AimingMode, Launcher};
    use crate::analysis::PupilPattern;
    use crate::field::Field;
    use crate::packet::polarized::{PolarizedBundleRay, PolarizedFieldRay, PolarizedOutput};
    use crate::presets;
    use crate::system::{Conjugate, SeqSurface, SequentialSystem};

    fn cooke() -> crate::ResolvedSystem {
        let mut catalogue = MaterialLibrary::new();
        catalogue.insert(Arc::new(Vacuum));
        // The published design's SK16 crown is modelled with the current
        // N-SK16 preset, pinned to its d-line index for the pinned numbers.
        catalogue.insert(Arc::new(Constant::real("N-SK16", 1.62041)));
        catalogue.insert(Arc::new(Constant::real("F2", 1.62004)));
        presets::cooke_triplet_50mm(&catalogue)
            .unwrap()
            .with_image_plane(43.5928, Some(20.0))
            .unwrap()
            .resolve()
            .unwrap()
    }

    fn cooke_rays(system: &crate::ResolvedSystem, field: Field, rings: usize) -> Vec<Ray> {
        let launcher = Launcher::new(system, 587.5618)
            .unwrap()
            .with_pupil_radius(5.0)
            .with_mode(AimingMode::Paraxial);
        let launch = launcher.for_field(field).unwrap();
        PupilPattern::hexapolar(rings)
            .points()
            .into_iter()
            .map(|p| launch.launch(p).unwrap())
            .collect()
    }

    fn assert_scalar_close(dispatched: &[BundleRay], fallback: &[BundleRay], tol: f64) {
        assert_eq!(dispatched.len(), fallback.len());
        for (i, (a, b)) in dispatched.iter().zip(fallback).enumerate() {
            assert_eq!(a.summary.blocked, b.summary.blocked, "ray {i} blocked");
            assert_eq!(a.summary.reached, b.summary.reached, "ray {i} reached");
            assert_eq!(
                a.summary.total_internal_reflections, b.summary.total_internal_reflections,
                "ray {i} tir"
            );
            assert!((a.summary.opl_mm - b.summary.opl_mm).abs() <= tol, "ray {i} opl");
            assert!((a.summary.path_mm - b.summary.path_mm).abs() <= tol, "ray {i} path");
            assert!(
                (a.summary.throughput - b.summary.throughput).abs() <= tol,
                "ray {i} throughput"
            );
            assert!(
                (a.summary.exit.origin - b.summary.exit.origin).amax() <= tol,
                "ray {i} origin"
            );
            assert!(
                (a.summary.exit.direction - b.summary.exit.direction).amax() <= tol,
                "ray {i} direction"
            );
            match (a.image, b.image) {
                (Some(ai), Some(bi)) => {
                    assert_eq!((ai.index, ai.kind, ai.vignetted), (bi.index, bi.kind, bi.vignetted));
                    assert!((ai.point - bi.point).amax() <= tol, "ray {i} image point");
                    assert!((ai.opl_mm - bi.opl_mm).abs() <= tol, "ray {i} image opl");
                    assert!(
                        (ai.cumulative_opl_mm - bi.cumulative_opl_mm).abs() <= tol,
                        "ray {i} image cum opl"
                    );
                }
                (None, None) => {}
                _ => panic!("ray {i}: image presence mismatch"),
            }
        }
    }

    fn assert_polarized_close(
        dispatched: &[PolarizedBundleRay],
        fallback: &[PolarizedBundleRay],
        dispatched_field: &[PolarizedFieldRay],
        fallback_field: &[PolarizedFieldRay],
        tol: f64,
    ) {
        assert_eq!(dispatched.len(), fallback.len());
        assert_eq!(dispatched_field.len(), fallback_field.len());
        for (i, ((a, b), (af, bf))) in dispatched
            .iter()
            .zip(fallback)
            .zip(dispatched_field.iter().zip(fallback_field))
            .enumerate()
        {
            assert_eq!(a.summary.blocked, b.summary.blocked, "ray {i}");
            assert_eq!(a.summary.reached, b.summary.reached, "ray {i}");
            assert!((a.summary.opl_mm - b.summary.opl_mm).abs() <= tol, "ray {i} opl");
            assert!((a.power() - b.power()).abs() <= tol, "ray {i} power");
            for (x, y) in a.field.iter().zip(&b.field) {
                assert!((*x - y).norm() <= tol, "ray {i} field");
            }
            for (x, y) in af.field.iter().zip(&bf.field) {
                assert!((*x - y).norm() <= tol, "ray {i} field-only");
            }
            for (x, y) in a.prt().iter().zip(&b.prt()) {
                assert!((*x - y).norm() <= tol, "ray {i} PRT");
            }
        }
    }

    #[test]
    fn dispatched_and_fallback_agree_on_cooke_scalar_and_polarized() {
        let system = cooke();
        let program = PacketProgram::compile(&system, 587.5618).unwrap();
        let state = JonesVector::new(Index::new(0.3, 0.6), Index::new(0.2, -0.5));

        for field in [Field::on_axis(), Field::angle_y(8.0), Field::angle_y(16.0)] {
            let rays = cooke_rays(&system, field, 8);
            let chief = crate::trace::trace(&system, &rays[0]).unwrap();
            let segments: Vec<_> = chief.records.iter().map(|r| r.segment_mm).collect();

            for reference in [None, Some(segments.as_slice())] {
                let mut dispatched = Vec::new();
                let mut fallback = Vec::new();
                let mut b1 = TraceBuffers::default();
                let mut b2 = TraceBuffers::default();
                program
                    .trace_bundle_scalar(&rays, reference, &mut b1, &mut dispatched)
                    .unwrap();
                program
                    .trace_bundle_scalar_fallback(&rays, reference, &mut b2, &mut fallback)
                    .unwrap();
                assert_scalar_close(&dispatched, &fallback, 1e-12);
            }

            let mut disp_op = Vec::new();
            let mut fall_op = Vec::new();
            let mut disp_field = Vec::new();
            let mut fall_field = Vec::new();
            program
                .trace_bundle_polarized(&rays, state, PolarizedOutput::Operator(&mut disp_op))
                .unwrap();
            program
                .trace_bundle_polarized_with::<_, true>(Fallback, &rays, state, PolarizedOutput::Operator(&mut fall_op))
                .unwrap();
            program
                .trace_bundle_polarized(&rays, state, PolarizedOutput::Field(&mut disp_field))
                .unwrap();
            program
                .trace_bundle_polarized_with::<_, false>(
                    Fallback,
                    &rays,
                    state,
                    PolarizedOutput::Field(&mut fall_field),
                )
                .unwrap();
            assert_polarized_close(&disp_op, &fall_op, &disp_field, &fall_field, 1e-12);
        }
    }

    #[test]
    fn dispatched_and_fallback_agree_on_asphere_and_fold() {
        let air = Arc::new(Vacuum);
        let glass = Arc::new(Constant::real("glass", 1.62));
        let asphere = Asphere::from_radius(24.0, -0.5, vec![0.001, 0.0007, 0.00002]).unwrap();
        let mut stop = SeqSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(PassThrough)),
            air.clone(),
            2.0,
        );
        stop.surface.aperture = Some(Aperture::circular(4.5));
        let mut system = SequentialSystem::new(air.clone(), Conjugate::Infinite);
        system.push(stop);
        system.push(SeqSurface::new(
            Surface::new(Arc::new(asphere), Arc::new(Refractive::default())),
            glass.clone(),
            6.0,
        ));
        system.push(
            SeqSurface::new(
                Surface::new(Arc::new(Conic::plane()), Arc::new(Reflective::default())),
                glass,
                10.0,
            )
            .with_break(CoordinateBreak::new(Vec3::zeros(), Vec3::new(30.0, 0.0, 0.0))),
        );
        system.push(SeqSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(PassThrough)),
            air,
            0.0,
        ));
        let resolved = system.resolve().unwrap();
        let program = PacketProgram::compile(&resolved, 587.5618).unwrap();
        let rays: Vec<_> = (0..25)
            .map(|i| {
                let x = i as f64 * 0.4 - 4.8;
                Ray::new(Vec3::new(x, 0.2 * x, -5.0), Vec3::new(0.08, -0.04, 1.0), 587.5618, 1.0).unwrap()
            })
            .collect();

        let mut dispatched = Vec::new();
        let mut fallback = Vec::new();
        let mut b1 = TraceBuffers::default();
        let mut b2 = TraceBuffers::default();
        program
            .trace_bundle_scalar(&rays, None, &mut b1, &mut dispatched)
            .unwrap();
        program
            .trace_bundle_scalar_fallback(&rays, None, &mut b2, &mut fallback)
            .unwrap();
        assert_scalar_close(&dispatched, &fallback, 1e-12);

        let state = JonesVector::linear_45();
        let mut disp_op = Vec::new();
        let mut fall_op = Vec::new();
        let mut disp_field = Vec::new();
        let mut fall_field = Vec::new();
        program
            .trace_bundle_polarized(&rays, state, PolarizedOutput::Operator(&mut disp_op))
            .unwrap();
        program
            .trace_bundle_polarized_with::<_, true>(Fallback, &rays, state, PolarizedOutput::Operator(&mut fall_op))
            .unwrap();
        program
            .trace_bundle_polarized(&rays, state, PolarizedOutput::Field(&mut disp_field))
            .unwrap();
        program
            .trace_bundle_polarized_with::<_, false>(Fallback, &rays, state, PolarizedOutput::Field(&mut fall_field))
            .unwrap();
        assert_polarized_close(&disp_op, &fall_op, &disp_field, &fall_field, 1e-12);
    }

    #[test]
    fn dispatched_and_fallback_agree_on_mixed_tir() {
        let glass = Arc::new(Constant::real("glass", 1.5));
        let air = Arc::new(Vacuum);
        let mut system = SequentialSystem::new(glass, Conjugate::Infinite);
        system.push(SeqSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default())),
            air,
            0.0,
        ));
        let resolved = system.resolve().unwrap();
        let program = PacketProgram::compile(&resolved, 587.5618).unwrap();
        let rays = [0.2, 0.8, 0.4, 1.1, 0.9]
            .map(|x| Ray::new(Vec3::new(0.1, 0.0, -1.0), Vec3::new(x, 0.0, 0.6), 587.5618, 1.0).unwrap());

        let mut dispatched = Vec::new();
        let mut fallback = Vec::new();
        program
            .trace_bundle_scalar(&rays, None, &mut TraceBuffers::default(), &mut dispatched)
            .unwrap();
        program
            .trace_bundle_scalar_fallback(&rays, None, &mut TraceBuffers::default(), &mut fallback)
            .unwrap();
        assert_eq!(dispatched[0].summary.total_internal_reflections, 0);
        assert_eq!(dispatched[1].summary.total_internal_reflections, 1);
        assert_scalar_close(&dispatched, &fallback, 1e-12);
    }

    #[ignore = "release timing on a quiet machine"]
    #[test]
    fn dispatch_vs_fallback_ab_cost() {
        let system = cooke();
        let rays = cooke_rays(&system, Field::angle_y(8.0), 15);
        let program = PacketProgram::compile(&system, 587.5618).unwrap();
        let mut buffers = TraceBuffers::default();
        let mut out = Vec::new();
        let repeat = 100;
        let mut best = [f64::INFINITY; 2];
        for pass in 0..8 {
            for mode in [pass % 2, (pass + 1) % 2] {
                let start = Instant::now();
                for _ in 0..repeat {
                    out.clear();
                    if mode == 0 {
                        program
                            .trace_bundle_scalar_fallback(black_box(&rays), None, &mut buffers, &mut out)
                            .unwrap();
                    } else {
                        program
                            .trace_bundle_scalar(black_box(&rays), None, &mut buffers, &mut out)
                            .unwrap();
                    }
                    black_box(&out);
                }
                best[mode] = best[mode].min(start.elapsed().as_secs_f64() / repeat as f64);
            }
        }
        #[cfg(target_arch = "x86_64")]
        let avx2 = pulp::x86::V3::try_new().is_some();
        #[cfg(not(target_arch = "x86_64"))]
        let avx2 = false;
        println!(
            "B2_AB avx2={avx2} fallback={:.0} rays/s dispatched={:.0} rays/s speedup={:.2}x",
            rays.len() as f64 / best[0],
            rays.len() as f64 / best[1],
            best[0] / best[1]
        );
    }
}
