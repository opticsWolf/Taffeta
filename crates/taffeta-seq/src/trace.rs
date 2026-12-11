// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-geometric/src/sequential.rs
// (`TraceResult`, `BlockReason`, `trace_with`) and from OpticsLab @ c17e08a,
// crates/optics-core/src/prescription.rs (`SequentialPathRecord`, `trace_sequential`)
// (MIT OR Apache-2.0).
//!
//! The real-ray trace loop.
//!
//! Per surface: intersect the placed [`taffeta_core::Surface`], record the hit,
//! check the aperture, interact, and follow the **primary** branch. Nothing
//! that happens here is an error except a genuinely broken core call:
//!
//! - a vignetted ray is recorded with [`BlockReason::Aperture`] and the partial
//!   path is returned;
//! - total internal reflection is a branch ([`taffeta_core::BranchKind::TotalInternalReflection`]),
//!   counted in [`TraceResult::total_internal_reflections`], and the trace
//!   continues in the same medium;
//! - a mirror's branch is `Reflected`, the medium is unchanged and the axis
//!   folded at resolve time, so the next thickness runs along the reflected
//!   axis;
//! - a diffractive surface follows its primary order, emitting the other
//!   propagating ones; a ray for which no order propagates at all is blocked
//!   with [`BlockReason::Evanescent`];
//! - a non-finite index is an error, not NaN geometry: the surface rejects it
//!   before it intersects anything, and [`trace`] propagates that;
//! - the optical path accumulates `n·t` per segment on the medium the ray is
//!   actually in, so one number serves the OPD, the wavefront and the spot
//!   diagram.

use taffeta_core::fresnel::Index;
use taffeta_core::interaction::{BranchKind, InteractionKind};
use taffeta_core::types::{Ray, Vec3};

use crate::error::Result;
use crate::system::ResolvedSystem;

/// Why a ray stopped before the image surface.
///
/// A blocked ray is a normal outcome: the trace result keeps the part of the
/// path that exists, and analyses decide whether to drop it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BlockReason {
    /// The ray did not intersect the surface (its curvature cannot reach the
    /// ray height, or the surface is behind the ray).
    Miss {
        /// Index of the surface that was missed.
        surface: usize,
    },
    /// The hit lies outside the surface's clear aperture.
    Aperture {
        /// Index of the surface that clipped the ray.
        surface: usize,
    },
    /// The diffractive surface emitted nothing: no order of it propagates,
    /// because the phase kick is larger than either medium can carry.
    Evanescent {
        /// Index of the diffractive surface.
        surface: usize,
    },
    /// The surface emitted nothing for another reason: an absorber, a beam
    /// dump, or an interaction that produced no branch.
    Absorbed {
        /// Index of the absorbing surface.
        surface: usize,
    },
}

impl BlockReason {
    /// The surface the ray stopped at.
    #[must_use]
    pub fn surface(&self) -> usize {
        match self {
            Self::Miss { surface }
            | Self::Aperture { surface }
            | Self::Evanescent { surface }
            | Self::Absorbed { surface } => *surface,
        }
    }

    /// A short name for reports.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Miss { .. } => "miss",
            Self::Aperture { .. } => "aperture",
            Self::Evanescent { .. } => "evanescent",
            Self::Absorbed { .. } => "absorbed",
        }
    }
}

/// What happened at one surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceRecord {
    /// Index of the surface in the stack.
    pub index: usize,
    /// Hit point in global mm.
    pub point: Vec3,
    /// Hit point in the surface's local frame, mm.
    pub local: Vec3,
    /// Unit surface normal in global coordinates, facing the incoming ray.
    pub normal: Vec3,
    /// Unit direction of the incoming ray.
    pub incoming: Vec3,
    /// Unit direction of the outgoing primary ray. Equals `incoming` when the
    /// interaction produced nothing (absorbed or evanescent).
    pub direction: Vec3,
    /// How the primary branch was produced; `None` when there was none.
    pub kind: Option<BranchKind>,
    /// Length of the segment that ended at this surface, in mm.
    pub segment_mm: f64,
    /// Optical path of that segment, `n·t` in mm.
    pub opl_mm: f64,
    /// Optical path from the start ray to this surface, in mm.
    pub cumulative_opl_mm: f64,
    /// Index in front of the surface.
    pub n_before: f64,
    /// Index after it (the branch's medium).
    pub n_after: f64,
    /// Whether the hit lies outside the clear aperture.
    pub vignetted: bool,
    /// Angle of incidence in degrees.
    pub incident_angle_deg: f64,
}

/// The outcome of a sequential trace.
#[derive(Debug, Clone)]
pub struct TraceResult {
    /// The ray the trace started from.
    pub start: Ray,
    /// One record per surface reached, in order.
    pub records: Vec<SurfaceRecord>,
    /// Why the trace stopped early, if it did.
    pub blocked: Option<BlockReason>,
    /// Number of total internal reflections along the path.
    pub total_internal_reflections: usize,
    /// The ray leaving the last reached surface.
    pub exit: Ray,
    /// Total optical path from the start ray to the last reached surface, mm.
    pub opl_mm: f64,
    /// Total geometric path, mm.
    pub path_mm: f64,
    /// Product of the primary branch weights. An uncoated refracting surface
    /// charges the bare interface's unpolarized Fresnel transmittance
    /// ([`taffeta_core::interaction::Context::interface_split`]); `1` only for a
    /// lossless path.
    pub throughput: f64,
}

impl TraceResult {
    /// Number of surfaces reached.
    #[must_use]
    pub fn reached(&self) -> usize {
        self.records.len()
    }

    /// Whether the ray reached every surface without being blocked.
    #[must_use]
    pub fn is_complete(&self, system: &ResolvedSystem) -> bool {
        self.blocked.is_none() && self.records.len() == system.len()
    }

    /// The last hit point, in global mm.
    #[must_use]
    pub fn last_point(&self) -> Option<Vec3> {
        self.records.last().map(|r| r.point)
    }

    /// The record at the image surface, when the trace completed: the last
    /// surface the ray reached.
    #[must_use]
    pub fn image_record(&self) -> Option<&SurfaceRecord> {
        self.records.last()
    }

    /// The record at `system`'s image surface: the row whose role is
    /// [`SurfaceRole::Image`](crate::system::SurfaceRole::Image), or the last row
    /// when the design declares none.
    ///
    /// `None` when the ray did not reach that surface, which is what an
    /// analysis wants: a ray blocked in front of an image plane has no image
    /// point.
    #[must_use]
    pub fn record_at_image(&self, system: &ResolvedSystem) -> Option<&SurfaceRecord> {
        system.image_index().and_then(|index| self.record(index))
    }

    /// The hit at surface `index`.
    #[must_use]
    pub fn record(&self, index: usize) -> Option<&SurfaceRecord> {
        self.records.iter().find(|r| r.index == index)
    }

    /// The primary branch kind at surface `index`.
    #[must_use]
    pub fn kind_at(&self, index: usize) -> Option<BranchKind> {
        self.record(index).and_then(|r| r.kind)
    }
}

/// Traces one ray through a resolved system.
///
/// The ray must start in front of the first surface, in the object medium. Its
/// wavelength selects every index along the path.
///
/// # Errors
/// [`SeqError::Core`](crate::SeqError::Core) only when a core call rejects its
/// input: a non-finite value (a material with no index at this wavelength, a
/// frame that cannot be built). Vignetting, total internal reflection,
/// absorption and evanescent orders are recorded, not returned.
pub fn trace(system: &ResolvedSystem, ray: &Ray) -> Result<TraceResult> {
    let wavelength_nm = ray.wavelength_nm;
    let mut current = *ray;
    let mut n_current: Index = system.object().nk(wavelength_nm);
    let mut records: Vec<SurfaceRecord> = Vec::with_capacity(system.len());
    let mut opl_mm = 0.0;
    let mut path_mm = 0.0;
    let mut throughput = 1.0;
    let mut tir = 0usize;
    let mut blocked: Option<BlockReason> = None;

    for s in system.surfaces() {
        let n_next: Index = s.medium_after.nk(wavelength_nm);
        let mut outgoing = Vec::with_capacity(2);
        let Some(hit) = s.surface.trace(
            &current,
            t_min(),
            n_current,
            n_next,
            &mut outgoing,
        )?
        else {
            blocked = Some(BlockReason::Miss { surface: s.index });
            break;
        };
        let segment_mm = hit.global.t;
        if segment_mm < 0.0 {
            // A hit behind the launch point is not a sequential hit: the
            // surface is virtual on the wrong side.
            blocked = Some(BlockReason::Miss { surface: s.index });
            break;
        }
        let segment_opl = n_current.re * segment_mm;
        opl_mm += segment_opl;
        path_mm += segment_mm;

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
            cumulative_opl_mm: opl_mm,
            n_before: n_current.re,
            n_after: n_after_record.re,
            vignetted: hit.vignetted,
            incident_angle_deg: cos_i.acos().to_degrees(),
        });

        match primary {
            None => {
                // Why nothing came back is the interaction's own answer: a
                // diffractive surface emitted no propagating order, anything
                // else removed the ray on purpose.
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

    Ok(TraceResult {
        start: *ray,
        records,
        blocked,
        total_internal_reflections: tir,
        exit: current,
        opl_mm,
        path_mm,
        throughput,
    })
}

/// The lower bound on the ray parameter when intersecting a surface.
///
/// Zero accepts a hit exactly at the vertex, which is what a cemented interface
/// (two surfaces at the same vertex) produces; core geometry prefers a forward
/// hit and falls back to the nearest one, so a zero bound never turns a real hit
/// into a miss.
pub(crate) fn t_min() -> f64 {
    0.0
}

/// Traces a ray and insists that it reaches the image surface.
///
/// # Errors
/// [`SeqError::Core`](crate::SeqError::Core) as [`trace`], plus
/// [`SeqError::Analysis`](crate::SeqError::Analysis) naming the block reason when
/// the ray was clipped.
pub fn trace_through(system: &ResolvedSystem, ray: &Ray) -> Result<TraceResult> {
    let result = trace(system, ray)?;
    if let Some(reason) = result.blocked {
        return Err(crate::SeqError::Analysis(format!(
            "the ray was blocked at surface {} ({})",
            reason.surface(),
            reason.name()
        )));
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn block_reasons_name_their_surface() {
        assert_eq!(BlockReason::Miss { surface: 3 }.surface(), 3);
        assert_eq!(BlockReason::Aperture { surface: 1 }.name(), "aperture");
        assert_eq!(BlockReason::Evanescent { surface: 2 }.name(), "evanescent");
        assert_eq!(BlockReason::Absorbed { surface: 0 }.surface(), 0);
    }

    #[test]
    fn the_vertex_bound_accepts_a_zero_distance_hit() {
        assert_eq!(t_min(), 0.0);
    }
}
