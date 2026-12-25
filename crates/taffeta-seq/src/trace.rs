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
//!   diagram. It is summed with [`CompensatedSum`] (Neumaier), because a plain
//!   `+=` loses a digit per surface on a long path and the OPD is read to a
//!   fraction of a nanometre: `tests/path_length.rs` measures both.
//!
//! # Return legs
//!
//! A stack written with negative gaps lets the light run backwards along its
//! own axes after a mirror, so on a return leg the ray reaches each surface
//! from the far side of its local frame. Nothing here needs a special case for
//! that: `taffeta_core` orients a hit's normal against the incoming ray
//! (`Hit::front_face`) and [`taffeta_core::snell`] orients it again, so the
//! intersection is found along the reversed direction and the refraction is
//! evaluated with the media in stack order — which is the order the light
//! meets them. Both indices come from the stack, so a return leg into glass
//! refracts as glass → air on the way back out.
//!
//! A [`SurfaceRole::Dummy`] row is the one exception a reference plane needs:
//! it carries a break and a thickness and does nothing to the ray, so a plane
//! the ray runs past cannot block it. Such a row simply leaves no record.

use taffeta_core::compensated::CompensatedSum;
use taffeta_core::fresnel::Index;
use taffeta_core::interaction::{BranchKind, InteractionKind};
use taffeta_core::types::{Ray, Vec3};

use crate::approach::approach;
use crate::error::Result;
use crate::system::{ResolvedSystem, SurfaceRole};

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
    /// Real aiming found no ray to this pupil point on the stop. Usually none
    /// exists (because of a miss or total internal reflection in front of the
    /// stop), though in extreme fisheyes the search can miss a ray that does
    /// exist.
    Unreachable {
        /// Index of the stop surface.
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
            | Self::Absorbed { surface }
            | Self::Unreachable { surface } => *surface,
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
            Self::Unreachable { .. } => "unreachable",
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
    /// Optical path from the start ray to this surface, in mm — or, in a
    /// reference-relative trace
    /// ([`TraceBuffers::trace_to_image_relative`]), from the reference path to
    /// this ray's path so far.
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
    /// lossless path. With
    /// [bulk absorption](crate::SequentialSystem::with_bulk_absorption) it
    /// includes what the media absorb.
    pub throughput: f64,
}

impl TraceResult {
    /// Number of surfaces reached.
    #[must_use]
    pub fn reached(&self) -> usize {
        self.records.len()
    }

    /// Whether the ray reached every surface without being blocked.
    ///
    /// A [`SurfaceRole::Dummy`] row is not required: a reference plane the ray
    /// runs past acts on nothing, so it leaves no record and the ray is still
    /// complete.
    #[must_use]
    pub fn is_complete(&self, system: &ResolvedSystem) -> bool {
        let acting = system
            .surfaces()
            .iter()
            .filter(|s| s.role != SurfaceRole::Dummy)
            .count();
        self.blocked.is_none() && self.records.len() >= acting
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
    /// [`SurfaceRole::Image`], or the last row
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

/// Every medium's index at one wavelength, evaluated once.
///
/// [`trace`] evaluates one index per surface per ray, which is a dynamic
/// dispatch and a Sellmeier (or table) evaluation each time: `0.11 ms` of the
/// `1.31 ms` a 721-ray wavefront of the Cooke triplet spends in the trace. A
/// bundle analysis builds this once and calls [`trace_with`], which is the same
/// computation with that loop hoisted out of it.
#[derive(Debug, Clone, PartialEq)]
pub struct Indices {
    /// The index of the object medium.
    object: Index,
    /// The index of each surface's `medium_after`, in surface order.
    after: Vec<Index>,
    /// What each medium absorbs per mm, the object medium first. Empty unless
    /// the system asks for bulk absorption and has a medium that absorbs.
    absorbed_per_mm: Vec<f64>,
}

impl Indices {
    /// Evaluates the object medium and every surface's `medium_after` at
    /// `wavelength_nm`.
    ///
    /// A non-finite index is not an error here: [`trace_with`] reports it at the
    /// surface that uses it, exactly as [`trace`] does.
    #[must_use]
    pub fn new(system: &ResolvedSystem, wavelength_nm: f64) -> Self {
        let mut absorbed_per_mm = Vec::new();
        if system.bulk_absorption() {
            let media = std::iter::once(system.object()).chain(system.surfaces().iter().map(|s| &s.medium_after));
            absorbed_per_mm.extend(media.map(|medium| system.absorbed_per_mm(medium, wavelength_nm)));
            if absorbed_per_mm.iter().all(|&alpha| alpha == 0.0) {
                absorbed_per_mm.clear();
            }
        }
        Self {
            absorbed_per_mm,
            object: system.object().nk(wavelength_nm),
            after: system
                .surfaces()
                .iter()
                .map(|s| s.medium_after.nk(wavelength_nm))
                .collect(),
        }
    }

    /// The object medium's index.
    #[must_use]
    pub fn object(&self) -> Index {
        self.object
    }

    /// The index after surface `index`, when the `Indices` were built for this
    /// system.
    #[must_use]
    pub fn after(&self, index: usize) -> Option<Index> {
        self.after.get(index).copied()
    }

    /// Whether a ray loses energy between the surfaces.
    pub(crate) fn absorbs(&self) -> bool {
        !self.absorbed_per_mm.is_empty()
    }

    /// What the medium after surface `row` absorbs per mm; `None` is the object
    /// medium.
    pub(crate) fn absorbed_per_mm(&self, row: Option<usize>) -> f64 {
        let place = row.map_or(0, |row| row + 1);
        self.absorbed_per_mm.get(place).copied().unwrap_or(0.0)
    }
}

/// What a trace found, without owning the records.
///
/// The bulk-producing half of [`TraceResult`]: a bundle analysis that reuses its
/// buffers ([`TraceBuffers`]) reads the path it needs from here, and the records
/// — if it asked for any — from the buffers.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TraceSummary {
    /// Why the trace stopped early, if it did.
    pub blocked: Option<BlockReason>,
    /// Number of total internal reflections along the path.
    pub total_internal_reflections: usize,
    /// The ray leaving the last reached surface.
    pub exit: Ray,
    /// Total optical path from the start ray to the last reached surface, mm —
    /// or, in a reference-relative trace
    /// ([`TraceBuffers::trace_to_image_relative`]), this ray's optical path
    /// *difference* from the reference.
    ///
    /// Summed with [`CompensatedSum`], so a hundred-segment path keeps its last
    /// digits instead of drifting by `n·ε·Σ|term|`: a plain `+=` loses `3e-11 mm`
    /// on a 1e4 mm path, this loses one rounding
    /// (`crates/taffeta-seq/tests/path_length.rs`).
    pub opl_mm: f64,
    /// Total geometric path, mm, summed the same way.
    pub path_mm: f64,
    /// Product of the primary branch weights.
    pub throughput: f64,
    /// Number of surfaces reached, whether or not their record was kept.
    ///
    /// This is the count [`TraceResult::is_complete`] needs, and it is
    /// independent of which records were kept: a lean trace that stores one
    /// record still counts every surface it touched.
    pub reached: usize,
}

/// One ray's trace buffers, reused across the rays of a bundle.
///
/// [`trace`] allocates a record vector per ray, which a 721-ray wavefront does
/// 721 times; a bundle analysis traces its rays through one of these instead and
/// pays the allocations once. Two ways to trace:
///
/// - [`TraceBuffers::trace_all`], every surface's record, the same records
///   [`trace_with`] returns;
/// - [`TraceBuffers::trace_to_image`], the image surface's record alone, for an
///   analysis that only needs where the ray landed and how far it travelled.
///   The records of the other surfaces are the largest per-ray cost an OPD map
///   pays for nothing.
///
/// Either way the arithmetic is [`trace_with`]'s, in the same order, so a value
/// read out of these buffers is bit-identical to the one read out of a
/// [`TraceResult`].
#[derive(Debug, Clone, Default)]
pub struct TraceBuffers {
    /// The records of the last trace.
    records: Vec<SurfaceRecord>,
    /// The outgoing-branch buffer of the last trace, kept for the next one.
    outgoing: Vec<taffeta_core::Outgoing>,
}

impl TraceBuffers {
    /// Empty buffers, with room for `surfaces` records.
    #[must_use]
    pub fn with_capacity(surfaces: usize) -> Self {
        Self {
            records: Vec::with_capacity(surfaces),
            outgoing: Vec::with_capacity(2),
        }
    }

    /// The records of the last trace, in surface order.
    #[must_use]
    pub fn records(&self) -> &[SurfaceRecord] {
        &self.records
    }

    /// Traces one ray, keeping every surface's record.
    ///
    /// # Errors
    /// As [`trace`].
    pub fn trace_all(&mut self, system: &ResolvedSystem, ray: &Ray, indices: &Indices) -> Result<TraceSummary> {
        self.records.clear();
        trace_into(
            system,
            ray,
            indices,
            &mut self.outgoing,
            &mut self.records,
            Keep::All,
            None,
        )
    }

    /// Traces one ray, keeping the image surface's record alone.
    ///
    /// Every other surface is still intersected, still interacted with and still
    /// counted in [`TraceSummary::reached`]; only the record it would have cost
    /// is dropped.
    ///
    /// # Errors
    /// As [`trace`].
    pub fn trace_to_image(&mut self, system: &ResolvedSystem, ray: &Ray, indices: &Indices) -> Result<TraceSummary> {
        self.records.clear();
        let keep = match system.image_index() {
            Some(index) => Keep::Only(index),
            // A system with no image surface has no record to keep.
            None => Keep::None,
        };
        trace_into(system, ray, indices, &mut self.outgoing, &mut self.records, keep, None)
    }

    /// [`TraceBuffers::trace_to_image`], with the optical path measured against a
    /// **reference path** rather than from the launch.
    ///
    /// `reference` is one length in mm per surface index: the chief ray's own
    /// geometric segment to that surface, which is what
    /// [`TraceResult::records`]' [`SurfaceRecord::segment_mm`] holds for a
    /// [`trace_all`](TraceBuffers::trace_all) of the chief. Each segment of this
    /// ray then contributes `n·(t − t_chief)` and [`TraceSummary::opl_mm`] is the
    /// ray's optical path *difference* from the reference, in mm.
    ///
    /// That difference is the quantity an OPD is made of, and taking it segment by
    /// segment is the only way to keep its digits: two segment lengths are
    /// computed the same way for rays that differ by a fraction of a millimetre,
    /// so their difference is exact to a rounding, while subtracting two totals
    /// of a metre each would leave the last eleven decimal places of every term on
    /// the floor. `crates/taffeta-seq/tests/path_length.rs` measures both.
    ///
    /// A surface the reference does not cover — a row the chief missed, or a
    /// reference shorter than the stack — contributes absolutely, as if its
    /// reference length were zero. Records, if the system has an image surface,
    /// carry the relative values; that is the one thing a caller may not want, so
    /// the lean trace is the one this method offers.
    ///
    /// # Errors
    /// As [`trace`].
    pub fn trace_to_image_relative(
        &mut self,
        system: &ResolvedSystem,
        ray: &Ray,
        indices: &Indices,
        reference: &[f64],
    ) -> Result<TraceSummary> {
        self.records.clear();
        let keep = match system.image_index() {
            Some(index) => Keep::Only(index),
            None => Keep::None,
        };
        trace_into(
            system,
            ray,
            indices,
            &mut self.outgoing,
            &mut self.records,
            keep,
            Some(reference),
        )
    }

    /// The owned form of the last trace, [`TraceResult`] itself.
    #[must_use]
    pub fn into_result(self, start: Ray, summary: TraceSummary) -> TraceResult {
        TraceResult {
            start,
            records: self.records,
            blocked: summary.blocked,
            total_internal_reflections: summary.total_internal_reflections,
            exit: summary.exit,
            opl_mm: summary.opl_mm,
            path_mm: summary.path_mm,
            throughput: summary.throughput,
        }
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
    let indices = Indices::new(system, ray.wavelength_nm);
    trace_with(system, ray, &indices)
}

/// [`trace`] with the indices of the wavelength already evaluated.
///
/// `indices` must come from [`Indices::new`] for this same system and the ray's
/// wavelength; otherwise the trace is of a different system's glasses. The
/// result is identical to [`trace`]'s bit for bit, because the index of each
/// surface enters it exactly once either way.
///
/// # Errors
/// See [`trace`].
pub fn trace_with(system: &ResolvedSystem, ray: &Ray, indices: &Indices) -> Result<TraceResult> {
    let mut buffers = TraceBuffers::with_capacity(system.len());
    let summary = buffers.trace_all(system, ray, indices)?;
    Ok(buffers.into_result(*ray, summary))
}

/// Which records a trace keeps.
///
/// One loop serves both, so the lean variant skips the record construction
/// rather than repeating the trace: an analysis that wants nothing but the image
/// surface never builds a comatic record's fields at all. The test is the same
/// one every ray takes, so it predicts perfectly.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Keep {
    /// Every surface's record.
    All,
    /// The record of the surface with this index, and no other.
    Only(usize),
    /// Nothing: the summary alone.
    None,
}

impl Keep {
    /// Whether the record of the surface with this index is wanted.
    fn wants(self, index: usize) -> bool {
        match self {
            Self::All => true,
            Self::Only(kept) => kept == index,
            Self::None => false,
        }
    }
}

/// Live accumulator shared with a packet lane on scalar continuation.
pub(crate) struct TraceState {
    pub(crate) current: Ray,
    pub(crate) n_current: Index,
    pub(crate) opl: CompensatedSum,
    pub(crate) path: CompensatedSum,
    pub(crate) throughput: f64,
    pub(crate) tir: usize,
    pub(crate) reached: usize,
}

impl TraceState {
    pub(crate) fn new(current: Ray, n_current: Index) -> Self {
        Self {
            current,
            n_current,
            opl: CompensatedSum::new(),
            path: CompensatedSum::new(),
            throughput: 1.0,
            tir: 0,
            reached: 0,
        }
    }

    pub(crate) fn finish(self, blocked: Option<BlockReason>) -> TraceSummary {
        TraceSummary {
            blocked,
            total_internal_reflections: self.tir,
            exit: self.current,
            opl_mm: self.opl.value(),
            path_mm: self.path.value(),
            throughput: self.throughput,
            reached: self.reached,
        }
    }
}

impl TraceBuffers {
    /// Continues a live lane at the first surface the packet did not process, in a
    /// medium that absorbs `absorbed_per_mm`.
    pub(crate) fn resume_image(
        &mut self,
        system: &ResolvedSystem,
        indices: &Indices,
        (start, state, absorbed_per_mm): (usize, TraceState, f64),
        reference: Option<&[f64]>,
    ) -> Result<TraceSummary> {
        self.records.clear();
        let keep = system.image_index().map_or(Keep::None, Keep::Only);
        if indices.absorbs() {
            let mut media = AbsorbingMedia::within(indices, absorbed_per_mm);
            let records = (&mut self.records, &mut media);
            return trace_from(
                system,
                (start, state),
                indices,
                &mut self.outgoing,
                records,
                keep,
                reference,
            );
        }
        trace_from(
            system,
            (start, state),
            indices,
            &mut self.outgoing,
            (&mut self.records, &mut ()),
            keep,
            reference,
        )
    }
}

/// What the medium between two hits does to the energy.
///
/// The trace asks once per hit. The passive trace has `()` here, whose answer is
/// a constant the compiler folds away.
pub(crate) trait Bulk {
    /// Whether [`Self::cross`] does anything.
    const ACTIVE: bool = true;

    /// Whether a hit outside a clear aperture ends the trace.
    const CLIPS: bool = true;

    /// The factor on the energy for the run of `segment_mm` that ends on row
    /// `index` at `point`, entered with `energy`, with all that the medium does.
    /// `kind` says how the light leaves the row.
    fn cross(
        &mut self,
        index: usize,
        point: &Vec3,
        segment_mm: f64,
        kind: Option<BranchKind>,
        energy: f64,
    ) -> Result<f64>;
}

impl Bulk for () {
    const ACTIVE: bool = false;

    #[inline(always)]
    fn cross(&mut self, _: usize, _: &Vec3, _: f64, _: Option<BranchKind>, _: f64) -> Result<f64> {
        Ok(1.0)
    }
}

/// The passive trace, going on past the clear apertures.
struct Unclipped;

impl Bulk for Unclipped {
    const ACTIVE: bool = false;
    const CLIPS: bool = false;

    #[inline(always)]
    fn cross(&mut self, _: usize, _: &Vec3, _: f64, _: Option<BranchKind>, _: f64) -> Result<f64> {
        Ok(1.0)
    }
}

/// Where a ray crosses surface `index`, in that surface's frame, whether or not
/// a clear aperture on the way would have stopped it. `None` when the ray never
/// gets there for another reason, such as a miss.
///
/// The hits are [`trace`]'s own up to the first aperture the ray fails.
pub(crate) fn unclipped_hit(system: &ResolvedSystem, ray: &Ray, index: usize) -> Result<Option<Vec3>> {
    let indices = Indices::new(system, ray.wavelength_nm);
    let mut buffers = TraceBuffers::with_capacity(1);
    trace_from(
        system,
        (0, TraceState::new(*ray, indices.object)),
        &indices,
        &mut buffers.outgoing,
        (&mut buffers.records, &mut Unclipped),
        Keep::Only(index),
        None,
    )?;
    Ok(buffers.records.first().map(|record| record.local))
}

/// The absorption of the media along the path.
pub(crate) struct AbsorbingMedia<'a> {
    indices: &'a Indices,
    /// What the medium the ray is in absorbs per mm.
    absorbed_per_mm: f64,
}

impl<'a> AbsorbingMedia<'a> {
    /// For a ray that starts in the object medium.
    pub(crate) fn new(indices: &'a Indices) -> Self {
        Self::within(indices, indices.absorbed_per_mm(None))
    }

    /// For a ray on its way, in a medium that absorbs `absorbed_per_mm`.
    pub(crate) fn within(indices: &'a Indices, absorbed_per_mm: f64) -> Self {
        Self {
            indices,
            absorbed_per_mm,
        }
    }

    /// The factor for the run of `segment_mm` to surface `index`, which the light
    /// leaves as `kind`.
    pub(crate) fn run(&mut self, index: usize, segment_mm: f64, kind: Option<BranchKind>) -> f64 {
        let alpha = self.absorbed_per_mm;
        if kind.is_some_and(|kind| kind.crosses()) {
            self.absorbed_per_mm = self.indices.absorbed_per_mm(Some(index));
        }
        (-alpha * segment_mm).exp()
    }
}

impl Bulk for AbsorbingMedia<'_> {
    fn cross(&mut self, index: usize, _: &Vec3, segment_mm: f64, kind: Option<BranchKind>, _: f64) -> Result<f64> {
        Ok(self.run(index, segment_mm, kind))
    }
}

/// [`trace_with`], with `bulk` acting between the hits.
#[cold]
pub(crate) fn trace_all_with<B: Bulk>(
    system: &ResolvedSystem,
    ray: &Ray,
    indices: &Indices,
    bulk: &mut B,
) -> Result<TraceResult> {
    let mut buffers = TraceBuffers::with_capacity(system.len());
    let summary = trace_from(
        system,
        (0, TraceState::new(*ray, indices.object)),
        indices,
        &mut buffers.outgoing,
        (&mut buffers.records, bulk),
        Keep::All,
        None,
    )?;
    Ok(buffers.into_result(*ray, summary))
}

/// The trace loop itself, on caller-owned buffers.
///
/// `reference` is the chief ray's segment length per surface index, when the
/// caller wants the optical path *relative* to it: each segment then contributes
/// `n·(t − t_chief)` instead of `n·t`, which is the difference an OPD is made of
/// and keeps every digit of it (see [`TraceBuffers::trace_to_image_relative`]).
#[inline]
fn trace_into(
    system: &ResolvedSystem,
    ray: &Ray,
    indices: &Indices,
    outgoing: &mut Vec<taffeta_core::Outgoing>,
    records: &mut Vec<SurfaceRecord>,
    keep: Keep,
    reference: Option<&[f64]>,
) -> Result<TraceSummary> {
    let state = (0, TraceState::new(*ray, indices.object));
    if indices.absorbs() {
        let mut media = AbsorbingMedia::new(indices);
        return trace_from(system, state, indices, outgoing, (records, &mut media), keep, reference);
    }
    trace_from(system, state, indices, outgoing, (records, &mut ()), keep, reference)
}

#[inline]
fn trace_from<B: Bulk>(
    system: &ResolvedSystem,
    (start, state): (usize, TraceState),
    indices: &Indices,
    outgoing: &mut Vec<taffeta_core::Outgoing>,
    (records, bulk): (&mut Vec<SurfaceRecord>, &mut B),
    keep: Keep,
    reference: Option<&[f64]>,
) -> Result<TraceSummary> {
    let TraceState {
        mut current,
        mut n_current,
        mut opl,
        mut path,
        mut throughput,
        mut tir,
        mut reached,
    } = state;
    let wavelength_nm = current.wavelength_nm;
    let mut blocked: Option<BlockReason> = None;

    // One outgoing-branch buffer for the whole ray, cleared at every surface: a
    // bundle trace would otherwise allocate and free once per surface per ray
    // (5047 times for a 721-ray wavefront of the Cooke triplet), which measured
    // as a quarter of the trace's cost.
    for (index, s) in system.surfaces().iter().enumerate().skip(start) {
        // From `indices` when it covers this surface, and evaluated here when it
        // does not: a trace must never silently stop at the last surface the
        // indices happen to know.
        let mut n_next: Index = indices
            .after
            .get(index)
            .copied()
            .unwrap_or_else(|| s.medium_after.nk(wavelength_nm));
        let lead = if s.detour {
            let n_before = match index.checked_sub(1) {
                // The medium's own index at its vertex: `n_current` is the one
                // at the last hit, which in a gradient is another number.
                Some(previous) if system.surfaces()[previous].medium_after.gradient().is_some() => indices
                    .after(previous)
                    .unwrap_or_else(|| system.surfaces()[previous].medium_after.nk(wavelength_nm)),
                _ => n_current,
            };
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
            Some(lead)
        } else {
            None
        };
        outgoing.clear();
        let Some(hit) = s.surface.trace(&current, t_min(), n_current, n_next, outgoing)? else {
            if s.role == SurfaceRole::Dummy {
                // A reference plane does nothing to the ray, so a ray that runs
                // past it is not blocked by it: it leaves no record and the
                // trace goes on to the next surface.
                continue;
            }
            blocked = Some(BlockReason::Miss { surface: s.index });
            break;
        };
        let segment_mm = lead.map_or(0.0, |lead| lead.path_mm) + hit.global.t;
        if segment_mm < 0.0 && lead.is_none() {
            // A hit behind the launch point is not a sequential hit: the
            // surface is virtual on the wrong side. A reference plane is the
            // one row that cannot block the light, so it is simply skipped.
            if s.role == SurfaceRole::Dummy {
                continue;
            }
            blocked = Some(BlockReason::Miss { surface: s.index });
            break;
        }
        let chief_mm = reference.map(|chief| chief.get(index).copied().unwrap_or(0.0));
        let segment_opl = match (lead, chief_mm) {
            (Some(lead), chief_mm) => {
                lead.opl_mm + n_current.re * hit.global.t - lead.n_reference * chief_mm.unwrap_or(0.0)
            }
            (None, Some(chief_mm)) => n_current.re * (segment_mm - chief_mm),
            (None, None) => n_current.re * segment_mm,
        };
        opl.add(segment_opl);
        path.add(segment_mm);
        reached += 1;

        if B::ACTIVE {
            let kind = outgoing.first().map(|o| o.kind);
            let factor = bulk.cross(index, &hit.global.point, segment_mm, kind, current.energy)?;
            current.energy *= factor;
            throughput *= factor;
            for branch in outgoing.iter_mut() {
                branch.ray.energy *= factor;
            }
        }
        let primary = outgoing.first().copied();
        let crossing = primary.is_some_and(|o| o.kind.crosses());
        let n_after_record = if crossing { n_next } else { n_current };
        if keep.wants(s.index) {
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
        }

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

        if B::CLIPS && hit.vignetted {
            blocked = Some(BlockReason::Aperture { surface: s.index });
            break;
        }
    }

    Ok(TraceState {
        current,
        n_current,
        opl,
        path,
        throughput,
        tir,
        reached,
    }
    .finish(blocked))
}

/// The lower bound on the ray parameter when intersecting a surface.
///
/// Zero accepts a hit exactly at the vertex, which is what a cemented interface
/// (two surfaces at the same vertex) produces; core geometry prefers a forward
/// hit and falls back to the nearest one, so a zero bound never turns a real hit
/// into a miss.
///
/// It stays zero in Phase I's self-intersection rework, because a sequential
/// trace cannot re-hit a surface it has left: it walks the stack once, in order,
/// and each row is intersected exactly once. The bound only has to stop a hit
/// *behind* the launch, which the loop tests with `segment_mm < 0`. The
/// waveguide, whose search sees every surface at every hop, is the engine that
/// needed the fixed epsilon replaced (`taffeta_waveguide::TraceConfig::t_min`,
/// `taffeta_waveguide::scene::Rehit`).
pub(crate) fn t_min() -> f64 {
    0.0
}

pub use crate::differential::{DifferentialTraceResult, trace_differential, trace_with_differential};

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
        assert_eq!(BlockReason::Unreachable { surface: 4 }.surface(), 4);
        assert_eq!(BlockReason::Unreachable { surface: 4 }.name(), "unreachable");
    }

    #[test]
    fn the_vertex_bound_accepts_a_zero_distance_hit() {
        assert_eq!(t_min(), 0.0);
    }

    // ---- the real trace through a mirror and back ------------------------

    use std::sync::Arc;

    use taffeta_core::Conic;
    use taffeta_core::Surface;
    use taffeta_core::interaction::{PassThrough, Reflective, Refractive, ThinLens};
    use taffeta_core::material::{Constant, Material, Vacuum};

    use crate::system::{SeqSurface, SequentialSystem};

    type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

    fn air() -> Arc<dyn Material> {
        Arc::new(Vacuum)
    }

    /// A glass of index 1.5 at every wavelength.
    fn glass() -> Arc<dyn Material> {
        Arc::new(Constant::real("n=1.5", 1.5))
    }

    /// A flat row of the given interaction, medium and gap.
    fn flat(interaction: Arc<dyn taffeta_core::Interaction>, medium: Arc<dyn Material>, gap: f64) -> SeqSurface {
        SeqSurface::new(Surface::new(Arc::new(Conic::plane()), interaction), medium, gap)
    }

    #[track_caller]
    fn assert_close(got: f64, want: f64, tolerance: f64, what: &str) {
        let error = (got - want).abs();
        assert!(error <= tolerance, "{what}: got {got}, want {want}, |Δ| = {error:e}");
    }

    #[test]
    fn a_plane_mirror_folds_a_converging_beam_to_the_mirrored_focus() -> TestResult {
        // A 50 mm thin lens at the origin brings a parallel bundle to
        // (0, 0, 50). A flat mirror whose plane is z = y + 30 — a 45° fold
        // through (0, 0, 30) — reflects that point to (0, 20, 30), which is
        // where the real rays must meet: the focus lands at the mirror image of
        // where it was going.
        let mut system = SequentialSystem::vacuum();
        system.push(flat(Arc::new(ThinLens { focal_length_mm: 50.0 }), air(), 30.0));
        system.push(
            flat(Arc::new(Reflective::default()), air(), 0.0).with_break(taffeta_core::CoordinateBreak::new(
                Vec3::zeros(),
                Vec3::new(45.0, 0.0, 0.0),
            )),
        );
        let system = system.resolve()?;
        let focus = Vec3::new(0.0, 20.0, 30.0);
        for height in [0.25, 0.5, 1.0] {
            let ray = Ray::new(Vec3::new(0.0, height, -10.0), Vec3::z(), 587.5618, 1.0)?;
            let result = trace(&system, &ray)?;
            assert!(
                result.blocked.is_none(),
                "the ray reaches the mirror: {:?}",
                result.blocked
            );
            // Each ray, continued past the mirror, passes through the focus.
            let exit = result.exit;
            let along = (focus - exit.origin).dot(&exit.direction) / exit.direction.norm_squared();
            let miss = (exit.at(along) - focus).norm();
            assert_close(miss, 0.0, 1e-10, "the distance from the folded focus");
        }
        Ok(())
    }

    /// A refracting spherical face of the given radius, medium after it and gap.
    fn sphere(radius_mm: f64, medium: Arc<dyn Material>, gap: f64) -> Result<SeqSurface> {
        Ok(SeqSurface::new(
            Surface::new(
                Arc::new(Conic::from_radius(radius_mm, 0.0)?),
                Arc::new(Refractive::default()),
            ),
            medium,
            gap,
        ))
    }

    #[test]
    fn a_double_pass_spot_equals_the_unfolded_twins() -> TestResult {
        // A symmetric biconvex singlet — R = ±50 mm, 5 mm of n = 1.5 — a flat
        // mirror against its rear vertex, and the same lens again on the way
        // back, with a 20 mm image distance on the return leg. That is one
        // system in the file's spelling; the unfolded twin is two of the same
        // lens touching, with the same 20 mm to its own image.
        let lens = |stop: bool| -> Result<[SeqSurface; 2]> {
            let mut front = sphere(50.0, glass(), 5.0)?;
            front.surface = front.surface.with_aperture(taffeta_core::Aperture::circular(5.0));
            if stop {
                front.role = SurfaceRole::Stop;
            }
            Ok([front, sphere(-50.0, air(), 0.0)?])
        };
        let image_plane = || {
            let mut plane = flat(Arc::new(PassThrough), air(), 0.0);
            plane.role = SurfaceRole::Image;
            plane
        };

        let mut pass = SequentialSystem::vacuum();
        for row in lens(true)? {
            pass.push(row);
        }
        pass.push(flat(Arc::new(Reflective::default()), air(), 0.0));
        pass.push(sphere(-50.0, glass(), -5.0)?);
        pass.push(sphere(50.0, air(), -20.0)?);
        pass.push(image_plane());

        let mut twin = SequentialSystem::vacuum();
        for row in lens(true)? {
            twin.push(row);
        }
        for row in lens(false)? {
            twin.push(row);
        }
        if let Some(rear) = twin.surfaces.get_mut(3) {
            rear.thickness_mm = 20.0;
        }
        twin.push(image_plane());

        let pass = pass.resolve()?;
        let twin = twin.resolve()?;
        // Every ray lands in the same place on the image plane, to a part in a
        // billion of a millimetre: the double pass is the unfolded two lenses.
        for (height, field_deg) in [(0.0_f64, 0.0_f64), (1.5, 0.0), (0.0, 2.0), (-2.0, 3.0)] {
            // A launch from the object at infinity: the height sets the pupil,
            // the angle the field.
            let tilt = field_deg.to_radians().tan();
            let ray = Ray::new(
                Vec3::new(0.0, height, -10.0),
                Vec3::new(0.0, tilt, 1.0).normalize(),
                587.5618,
                1.0,
            )?;
            let pass_spot = trace(&pass, &ray)?
                .record_at_image(&pass)
                .map(|record| record.local)
                .ok_or("the double pass reaches its image")?;
            let twin_spot = trace(&twin, &ray)?
                .record_at_image(&twin)
                .map(|record| record.local)
                .ok_or("the twin reaches its image")?;
            assert!(
                (pass_spot - twin_spot).norm() < 1e-9,
                "height {height}, field {field_deg}°: {pass_spot:?} against {twin_spot:?}"
            );
        }
        // And the spot is not the vertex, so the comparison is not vacuous.
        let ray = Ray::new(Vec3::new(0.0, 1.5, -10.0), Vec3::z(), 587.5618, 1.0)?;
        let spot = trace(&pass, &ray)?
            .record_at_image(&pass)
            .map(|record| record.local)
            .ok_or("the double pass reaches its image")?;
        assert!(spot.y.abs() > 1e-3, "a defocused spot: {spot:?}");
        Ok(())
    }

    #[test]
    fn a_return_leg_refracts_with_the_media_in_stack_order() -> TestResult {
        // A 10 mm plate of n = 1.5 with a mirror on its back face, written the
        // way a file writes a double pass: the return gaps are negative, so the
        // light runs back along the surfaces' own axes and meets the entry
        // interface a second time from inside the glass.
        let mut system = SequentialSystem::vacuum();
        system.push(flat(Arc::new(Refractive::default()), glass(), 10.0));
        system.push(flat(Arc::new(Reflective::default()), glass(), -10.0));
        system.push(flat(Arc::new(Refractive::default()), air(), -5.0));
        let mut image = flat(Arc::new(PassThrough), air(), 0.0);
        image.role = SurfaceRole::Image;
        system.push(image);
        let system = system.resolve()?;
        assert!(system.surfaces()[2].reversed, "the second pass is a return leg");

        // In at 30° from air: 19.47° in the glass, back out at 30° on the far
        // side of the normal, travelling the other way.
        let incoming = Vec3::new(0.0, 30.0_f64.to_radians().sin(), 30.0_f64.to_radians().cos());
        let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), incoming, 587.5618, 1.0)?;
        let result = trace(&system, &ray)?;
        assert!(result.blocked.is_none(), "unblocked: {:?}", result.blocked);
        assert_eq!(result.reached(), 4, "every row is reached");
        // Media in stack order: air → glass at the entry, glass → air on the
        // way back out, although it is the same interface twice.
        let media: Vec<(f64, f64)> = result.records.iter().map(|r| (r.n_before, r.n_after)).collect();
        assert_eq!(media[0], (1.0, 1.5));
        assert_eq!(media[2], (1.5, 1.0));
        // 30° in air is 19.47° in the glass, and the exit is the incoming
        // direction with its normal component turned around.
        let exit = result.exit.direction;
        assert_close(exit.y, incoming.y, 1e-12, "the transverse direction is kept");
        assert_close(exit.z, -incoming.z, 1e-12, "the normal direction is reversed");
        // Optical path: 1·(the air) + 1.5·(the glass, both passes).
        let glass_path: f64 = result
            .records
            .iter()
            .filter(|r| r.n_before > 1.0)
            .map(|r| r.segment_mm)
            .sum();
        let air_path = result.path_mm - glass_path;
        assert_close(result.opl_mm, 1.5 * glass_path + air_path, 1e-12, "the optical path");
        Ok(())
    }
}
