//! Opt-in sequential ray tracing with first-order ray differentials (L4).
//!
//! Kept in its own module so `trace.rs` (the default scalar and packet hot
//! path) is bit-for-bit unchanged when differentials are off.

use taffeta_core::compensated::CompensatedSum;
use taffeta_core::differential::{Footprint2D, RayDifferential};
use taffeta_core::fresnel::Index;
use taffeta_core::interaction::{BranchKind, InteractionKind};
use taffeta_core::types::Ray;

use crate::approach::approach;
use crate::error::{Result, SeqError};
use crate::system::{ResolvedSystem, SurfaceRole};
use crate::trace::{AbsorbingMedia, BlockReason, Indices, SurfaceRecord, TraceResult, t_min};

/// Outcome of a sequential ray trace with first-order ray differentials.
#[derive(Debug, Clone)]
pub struct DifferentialTraceResult {
    /// Standard sequential trace result (identical to [`crate::trace::trace_with`]).
    pub trace: TraceResult,
    /// Ray differential state after the last reached surface.
    pub differential: RayDifferential,
    /// Projected 2-D footprint at each reached surface, in `(surface_index, footprint)` order.
    pub surface_footprints: Vec<(usize, Footprint2D)>,
}

impl DifferentialTraceResult {
    /// Returns the projected 2-D footprint at `surface_index`, if the ray reached it.
    #[must_use]
    pub fn footprint_at(&self, surface_index: usize) -> Option<Footprint2D> {
        self.surface_footprints
            .iter()
            .find(|&&(idx, _)| idx == surface_index)
            .map(|&(_, fp)| fp)
    }
}

/// Traces one ray with its initial [`RayDifferential`] through `system`.
///
/// # Errors
/// As [`crate::trace::trace`]; also [`SeqError::Analysis`] for a system with a
/// gradient medium, whose bent rays the differentials do not follow.
pub fn trace_differential(
    system: &ResolvedSystem,
    ray: &Ray,
    differential: RayDifferential,
) -> Result<DifferentialTraceResult> {
    let indices = Indices::new(system, ray.wavelength_nm);
    trace_with_differential(system, ray, differential, &indices)
}

/// Traces one ray with its initial [`RayDifferential`] through `system` using
/// pre-evaluated `indices`.
///
/// The ray trajectory and records are identical to [`crate::trace::trace_with`];
/// this function runs a dedicated opt-in loop so the default scalar and packet
/// hot paths are completely untouched.
///
/// # Errors
/// As [`crate::trace::trace`]; also [`SeqError::Analysis`] for a system with a
/// gradient medium, whose bent rays the differentials do not follow.
pub fn trace_with_differential(
    system: &ResolvedSystem,
    ray: &Ray,
    mut differential: RayDifferential,
    indices: &Indices,
) -> Result<DifferentialTraceResult> {
    let mut records = Vec::with_capacity(system.len());
    let mut surface_footprints = Vec::with_capacity(system.len());
    let mut outgoing = Vec::with_capacity(2);

    let mut current = *ray;
    let mut n_current = indices.object();
    let mut opl = CompensatedSum::new();
    let mut path = CompensatedSum::new();
    let mut throughput = 1.0;
    let mut tir = 0_usize;
    let mut blocked: Option<BlockReason> = None;
    let wavelength_nm = current.wavelength_nm;

    for (index, s) in system.surfaces().iter().enumerate() {
        let n_next: Index = indices.after(index).unwrap_or_else(|| s.medium_after.nk(wavelength_nm));
        if s.medium_after.gradient().is_some() {
            return Err(SeqError::Analysis(format!(
                "ray differentials are not carried through a gradient medium (after surface {})",
                s.index
            )));
        }
        let lead = if s.detour {
            let Some(lead) = approach(system, index, &current, n_current, n_next)? else {
                if s.role == SurfaceRole::Dummy {
                    continue;
                }
                blocked = Some(BlockReason::Miss { surface: s.index });
                break;
            };
            current = lead.ray;
            Some(lead)
        } else {
            None
        };
        outgoing.clear();
        let Some(hit) = s.surface.trace(&current, t_min(), n_current, n_next, &mut outgoing)? else {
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

        // Transfer differential to the hit surface and record its 2-D footprint.
        differential.transfer(segment_mm, &current.direction, &hit.global.normal);
        let fp = differential.project_to_detector(&s.surface.frame, &current.direction);
        surface_footprints.push((s.index, fp));

        let segment_opl = n_current.re * segment_mm;
        opl.add(segment_opl);
        path.add(segment_mm);

        let primary = outgoing.first().copied();
        let crossing = primary.is_some_and(|o| o.kind.crosses());
        let n_after_record = if crossing { n_next } else { n_current };
        let direction = primary.map_or(current.direction, |o| o.ray.direction);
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
            cumulative_opl_mm: opl.value(),
            n_before: n_current.re,
            n_after: n_after_record.re,
            vignetted: hit.vignetted,
            incident_angle_deg: cos_i.acos().to_degrees(),
        });

        match primary {
            None => {
                blocked = Some(match s.kind() {
                    InteractionKind::Diffract => BlockReason::Evanescent { surface: s.index },
                    _ => BlockReason::Absorbed { surface: s.index },
                });
                break;
            }
            Some(out) => {
                let incoming_energy = current.energy;
                if incoming_energy > 0.0 {
                    throughput *= out.ray.energy / incoming_energy;
                }
                if out.kind == BranchKind::TotalInternalReflection {
                    tir += 1;
                }
                let (dn_du, dn_dv) = differential.normal_differentials(&s.surface, &hit);
                differential.apply_branch(
                    &s.surface,
                    &hit,
                    &current.direction,
                    &out.ray.direction,
                    out.kind,
                    n_current.re,
                    n_next.re,
                    wavelength_nm,
                    &dn_du,
                    &dn_dv,
                );
                if crossing {
                    n_current = n_next;
                }
                current = out.ray;
            }
        }

        if hit.vignetted {
            blocked = Some(BlockReason::Aperture { surface: s.index });
            break;
        }
    }

    if indices.absorbs() {
        let mut media = AbsorbingMedia::new(indices);
        for record in &records {
            let factor = media.run(record.index, record.segment_mm, record.kind);
            throughput *= factor;
            current.energy *= factor;
        }
    }

    Ok(DifferentialTraceResult {
        trace: TraceResult {
            start: *ray,
            records,
            blocked,
            total_internal_reflections: tir,
            exit: current,
            opl_mm: opl.value(),
            path_mm: path.value(),
            throughput,
        },
        differential,
        surface_footprints,
    })
}
