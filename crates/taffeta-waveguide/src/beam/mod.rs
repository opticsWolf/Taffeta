//! Exact polygon beam tracing for planar waveguides.
//!
//! # Why planar waveguides make beam tracing exact
//!
//! Every surface built by [`SlabBuilder`](crate::SlabBuilder),
//! [`CascadeBuilder`](crate::CascadeBuilder) and
//! [`FacetArrayBuilder`](crate::FacetArrayBuilder) is a
//! [`Conic::plane`](taffeta_core::geometry::Conic::plane), and every grating
//! is a [`LinearGrating`](taffeta_core::phase::LinearGrating). Under planar
//! reflection, refraction, total internal reflection and linear diffraction, a
//! plane wave (one field angle and one wavelength) remains a plane wave at
//! every event. The light of one field is therefore a finite collection of
//! **beams**, each carrying a single unit direction, a planar polygon
//! cross-section, a power (and, in polarized mode, a complex 3-vector field),
//! and a re-weightable path signature. Nothing is sampled, so there is no Monte
//! Carlo noise.
//!
//! # Visibility rule
//!
//! A beam leaving surface `from` with world polygon `P` and unit direction `d`
//! is projected into a cross-section plane `(U, V)` normal to `d`. Because
//! every surface is planar, the travel distance `t_s(u, v)` from the beam's
//! departure plane to surface `s` is **affine** over `(u, v)`. Consequently:
//! - the forward half-space `{t_s >= 0}` is a half-plane;
//! - the region where surface `o` is nearer than surface `s`, `{t_o < t_s}`,
//!   is also a half-plane.
//!
//! The exact first-hit region of surface `s` is
//! `proj(aperture_s) ∩ P_uv ∩ {t_s >= 0} \ ⋃_{o ≠ s} (cand_o ∩ {t_o < t_s})`,
//! with ties (`t_o == t_s`) broken in favour of the lower surface id to match
//! [`Scene::nearest`](crate::Scene::nearest).
//!
//! Self-intersection is prevented by surface identity: every surface in a
//! planar scene has [`Rehit::Never`] (a straight beam
//! leaving a plane cannot meet that same plane again), so `from` is excluded
//! from the candidate set and `t_s >= 0` is exact even when an adjacent
//! surface touches `from` along a seam.
//!
//! For parallel-face grating slabs with no internal tilted mirrors, an
//! automatic 2-D translate-and-clip fast path (controlled by
//! [`BeamConfig::use_slab_fast_path`]) shifts each guided footprint directly in
//! plate `(x, y)` coordinates and clips against the face outline and regions,
//! matching the general 3-D visibility path to machine precision.
//!
//! # Probe-ray rule
//!
//! Each visible piece on surface `s` is lifted onto `s`'s local `(x, y)` plane
//! and split further by any [`Regional`](crate::Regional) footprints reported
//! by [`Interaction::regions`](taffeta_core::Interaction::regions). Because
//! every ray inside a beam meets `s` at the exact same angle of incidence, the
//! surface's interaction is evaluated **once per region piece** using a single
//! probe hit at an interior point of the piece (the centroid for convex
//! pieces, or the midpoint of the widest horizontal scanline interval for
//! non-convex or holed pieces), calling
//! [`Interaction::interact`](taffeta_core::Interaction::interact) with the
//! exact [`Context`] the ray tracer builds.
//!
//! # Absorption
//!
//! With [`BeamConfig::with_bulk_absorption`] a beam loses light on its way
//! through the media. The length of its rays is linear across it, so its
//! density on a surface becomes an exponential of a linear function, and stays
//! one. The beam carries the two numbers of that slope, and all powers and maps
//! integrate it in closed form. Parallel faces do not change the slope.
//!
//! # The one approximation
//!
//! Rectangular and polygonal apertures are represented **exactly**. Curved
//! apertures (`Circular`, `Elliptical`, `Annular`) are approximated by
//! equal-area regular `n`-gons whose vertex count `n` is chosen from the
//! radius (`512 <= n <= 2048`) and whose circumradius is compensated by
//! `sqrt((2π/n) / sin(2π/n))`. That keeps the relative area error below
//! `1e-12` (well below `1e-9`) and the maximum radial sagitta deviation
//! `R · (π/n)² / 6` below `~1 µm` for millimetre-scale optics.

mod aperture;
pub mod coherence;
mod decay;
pub mod eyebox;
mod merge;
mod phase_integral;
mod poly;
pub mod reweight;
mod visibility;

pub use coherence::{
    CoherenceDetector, CoherenceLedger, CoherenceMode, gaussian_coherence_length_mm, gaussian_coherence_weight,
};
pub use reweight::{
    CoatingDesign, PolarizedReweightResult, PolarizedReweightStats, PolarizedReweightTable, PolarizedReweightWorkspace,
    RegionKey, ScalarDesign, ScalarReweightResult, ScalarReweightStats, ScalarReweightTable, SourcePolarization,
    SpectralPolarizedReweightTable, SpectralReweightResult,
};

use core::cmp::Ordering;
use core::hash::{Hash, Hasher};
use std::collections::{BinaryHeap, HashMap};
use std::rc::Rc;

use taffeta_core::compensated::CompensatedSum;
use taffeta_core::fresnel::Index;
use taffeta_core::interaction::{Branch, BranchKind, Context, Diffractive};
use taffeta_core::polarization::{BeamFrame, ComplexField, JonesVector, Stokes, branch_amplitudes};
use taffeta_core::snell::Side;
use taffeta_core::{Hit, Surface, Vec3};

use crate::beam::decay::{Arrival, BulkLoss, Run, measure_from_origin, slope_bins};
use crate::beam::merge::{
    ArrPiece, Arrangement, DirectionClass, MediumTable, MergeKey, NormalClasses, basis_rotation_2x2, branch_jones_2x2,
    scale_stokes, transform_stokes,
};
use crate::beam::phase_integral::LinearPath;
use crate::beam::poly::{MIN_AREA, Poly2};
use crate::beam::visibility::{
    ArrangementVisibility, PlanarSurface, SlabFastPath, cross_section_basis, polygon_plane, propagate_beam,
};
use crate::error::{Error, Result};
use crate::scene::{Rehit, Scene, SurfaceRole};
use crate::source::SourceGrid;
use crate::weight_window::{BeamAdjointImportance, BeamImportanceEntry};

/// One interaction event class `(surface_id, region_index, branch_kind)` in a
/// re-weightable [`PathSignature`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EventKey {
    /// Surface id in the scene.
    pub surface: usize,
    /// Index into the surface's [`Regional`](crate::Regional) footprints, or
    /// `None` for the default interaction (or a non-regional surface).
    pub region: Option<usize>,
    /// Branch kind taken at this event.
    pub kind: BranchKind,
}

impl EventKey {
    /// Deterministic ordering key for keeping [`PathSignature::exponents`]
    /// sorted without requiring `Ord` on `BranchKind`.
    fn sort_tuple(&self) -> (usize, usize, u8, i32, u8) {
        let region_key = self.region.map_or(0, |r| r + 1);
        let (tag, order, side) = match self.kind {
            BranchKind::Refracted => (0, 0, 0),
            BranchKind::Reflected => (1, 0, 0),
            BranchKind::TotalInternalReflection => (2, 0, 0),
            BranchKind::Transmitted => (3, 0, 0),
            BranchKind::Diffracted { order, side } => (4, order, usize::from(side == Side::Reflect) as u8),
        };
        (self.surface, region_key, tag, order, side)
    }

    fn cmp_key(&self, other: &Self) -> Ordering {
        self.sort_tuple().cmp(&other.sort_tuple())
    }
}

impl Hash for EventKey {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.sort_tuple().hash(state);
    }
}

/// One scalar branch evaluation. The trace has one wavelength and one media
/// pair per surface side, so neither needs to be repeated here.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct ScalarQuery {
    event: EventKey,
    cosine_bits: u64,
    front_face: bool,
}

/// Keep the observation in the merge key as well. A custom interaction can
/// return different weights even for the same query (for example by position).
/// Only observations on delivered paths are checked for such conflicts.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct SignatureEvent {
    event: EventKey,
    scalar: Option<ScalarObservation>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
struct ScalarObservation {
    cosine_bits: u64,
    front_face: bool,
    weight_bits: u64,
}

impl SignatureEvent {
    fn scalar(event: EventKey, ctx: &Context<'_>, weight: f64) -> Self {
        Self {
            event,
            scalar: Some(ScalarObservation {
                cosine_bits: ctx.cos_i().to_bits(),
                front_face: ctx.hit.front_face,
                weight_bits: weight.to_bits(),
            }),
        }
    }

    fn cmp_key(&self, other: &Self) -> Ordering {
        self.event
            .cmp_key(&other.event)
            .then_with(|| self.scalar.cmp(&other.scalar))
    }
}

/// Policy for merging coplanar, co-directional beams into polygon arrangements.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MergePolicy {
    /// Trace every beam independently without merging (M1 behaviour, bit-identical).
    None,
    /// Merge beams that share the same surface, outgoing side, discrete
    /// direction class, and [`PathSignature`] exponent vector via full polygon
    /// arrangement overlay. Exact monomial re-weighting via
    /// [`PathSignature::evaluate_power`] remains valid.
    Signature,
    /// Merge beams that share the same surface, outgoing side, and discrete
    /// direction class via full polygon arrangement overlay regardless of path
    /// history. Path re-weighting is unavailable, [`DetectorBeam::signature`]
    /// is empty and non-reweightable, and [`PathSignature::evaluate_power`]
    /// returns `None`.
    Geometry,
    /// Adaptive merging: at each pop, first coalesces beams with identical
    /// footprints (`1e-12` mm vertex tolerance after canonical rotation) at
    /// O(1) cost, then attempts polygon overlay on partially overlapping pieces
    /// only when a bounding-box pre-test shows substantial overlap and keeps
    /// the overlay only if it does not increase the piece count; otherwise
    /// propagates the inputs unmerged.
    ///
    /// When `preserve_signature` is `true`, beams are keyed by
    /// [`PathSignature`] exponent vector so monomial re-weighting stays exact;
    /// when `false`, beams are keyed by geometry/direction only (fastest,
    /// non-reweightable).
    Auto {
        /// Whether to include the [`PathSignature`] exponent vector in the
        /// merge key (`true`) or merge by geometry/direction only (`false`).
        preserve_signature: bool,
    },
}

impl Default for MergePolicy {
    /// [`MergePolicy::Auto`] keyed by geometry and direction
    /// ([`MergePolicy::auto_geometry`]): never slower than [`MergePolicy::None`]
    /// on the M1b benches, but not re-weightable. Use
    /// `Auto { preserve_signature: true }` or [`MergePolicy::None`] when
    /// [`PathSignature::evaluate_power`] is needed.
    fn default() -> Self {
        Self::auto_geometry()
    }
}

impl MergePolicy {
    /// Convenience constructor for [`MergePolicy::Auto`] keyed by geometry and
    /// direction only (fastest, non-reweightable).
    #[must_use]
    pub const fn auto_geometry() -> Self {
        Self::Auto {
            preserve_signature: false,
        }
    }

    /// Convenience constructor for [`MergePolicy::Auto`] keyed by
    /// [`PathSignature`] exponent vector (re-weightable).
    #[must_use]
    pub const fn auto_signature() -> Self {
        Self::Auto {
            preserve_signature: true,
        }
    }

    /// Whether this policy tracks exact [`PathSignature`] exponent vectors.
    #[must_use]
    pub const fn tracks_signature(self) -> bool {
        matches!(
            self,
            Self::None
                | Self::Signature
                | Self::Auto {
                    preserve_signature: true
                }
        )
    }

    /// Whether this policy uses adaptive pop-time coincidence/overlay merging.
    #[must_use]
    pub const fn is_auto(self) -> bool {
        matches!(self, Self::Auto { .. })
    }
}

/// Re-weightable path signature: a sparse exponent vector over
/// `(surface, region, branch_kind)` together with the geometric area-split
/// factor along the path.
///
/// In scalar mode, when each `(surface, region, branch_kind)` has a single
/// branch weight `w(event)` (for example, a grating plate at a fixed guided
/// angle), the realized power of a beam is:
///
/// ```text
/// power = input_power * area_factor * Π_{(event, count)} w(event)^count
/// ```
///
/// This is the hook for re-weighting detector beams under new coupler
/// efficiencies without retracing the geometry. Under [`MergePolicy::Geometry`],
/// beams with distinct histories are merged, so signatures are empty and
/// non-reweightable and [`Self::evaluate_power`] returns `None`.
#[derive(Debug, Clone, PartialEq)]
pub struct PathSignature {
    /// Sparse `(event, count)` exponent vector, sorted by [`EventKey`].
    pub exponents: Vec<(EventKey, u32)>,
    /// Product of geometric area fractions across all aperture and region
    /// splits along this path (independent of interaction efficiencies). With
    /// bulk absorption it includes the share of light the media let through.
    pub area_factor: f64,
    query_exponents: Vec<(SignatureEvent, u32)>,
    /// Whether this signature represents an exact monomial path (`false` when
    /// beams with distinct histories were merged under [`MergePolicy::Geometry`]).
    reweightable: bool,
}

impl Default for PathSignature {
    fn default() -> Self {
        Self::new()
    }
}

impl PathSignature {
    /// Empty launch signature with `area_factor = 1.0`.
    #[must_use]
    pub fn new() -> Self {
        Self {
            exponents: Vec::new(),
            area_factor: 1.0,
            query_exponents: Vec::new(),
            reweightable: true,
        }
    }

    /// Empty non-reweightable signature produced when beams with distinct path
    /// histories are merged under [`MergePolicy::Geometry`].
    #[must_use]
    pub(crate) fn untracked() -> Self {
        Self {
            exponents: Vec::new(),
            area_factor: 0.0,
            query_exponents: Vec::new(),
            reweightable: false,
        }
    }

    /// Whether this signature retains branch counts (`true` for
    /// [`MergePolicy::None`] and [`MergePolicy::Signature`]; `false` for
    /// [`MergePolicy::Geometry`]).
    #[must_use]
    pub fn is_reweightable(&self) -> bool {
        self.reweightable
    }

    /// Multiplies [`Self::area_factor`] by a geometric split fraction.
    pub fn record_area_fraction(&mut self, fraction: f64) {
        self.area_factor *= fraction;
    }

    /// Increments the exponent count for `key`.
    pub fn record_branch(&mut self, key: EventKey) {
        self.record_event(SignatureEvent {
            event: key,
            scalar: None,
        });
    }

    fn record_event(&mut self, event: SignatureEvent) {
        increment_exponent(&mut self.exponents, event.event, EventKey::cmp_key, 1);
        increment_exponent(&mut self.query_exponents, event, SignatureEvent::cmp_key, 1);
    }

    fn from_queries(queries: Option<&[(SignatureEvent, u32)]>, area_factor: f64) -> Self {
        let Some(queries) = queries else {
            return Self::untracked();
        };
        let mut signature = Self::new();
        signature.area_factor = area_factor;
        signature.query_exponents = queries.to_vec();
        for &(event, count) in queries {
            increment_exponent(&mut signature.exponents, event.event, EventKey::cmp_key, count);
        }
        signature
    }

    /// Computes scalar power from `input_power`, [`Self::area_factor`], and
    /// a lookup assigning one absolute weight to every use of an [`EventKey`].
    /// Use [`ScalarReweightTable`] for traced weights that vary with incidence
    /// angle or side.
    ///
    /// Returns `None` when the beam was merged across distinct path histories
    /// under [`MergePolicy::Geometry`].
    #[must_use]
    pub fn evaluate_power(&self, input_power: f64, mut weight_of: impl FnMut(&EventKey) -> f64) -> Option<f64> {
        if !self.reweightable {
            return None;
        }
        let mut power = input_power * self.area_factor;
        for (key, count) in &self.exponents {
            let w = weight_of(key);
            #[allow(clippy::cast_possible_wrap)]
            let exp = *count as i32;
            power *= w.powi(exp);
        }
        Some(power)
    }
}

/// Initial polarization state of a [`BeamLaunch`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum LaunchPolarization {
    /// A Jones vector written in the `(ŝ, p̂_in)` pair of the **first** surface
    /// each launched piece meets, matching
    /// [`Tracer::trace_one_polarized`](crate::Tracer::trace_one_polarized).
    Jones(JonesVector),
    /// A complex 3-vector field already written in world coordinates, matching
    /// [`Tracer::trace_one_polarized_field`](crate::Tracer::trace_one_polarized_field).
    Field(ComplexField),
}

/// Polarization state carried along a propagating [`Beam`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BeamPolarization {
    /// The complex 3-vector electric field in world coordinates (`|E|² = power`),
    /// or `None` while still carrying an unresolved launch [`JonesVector`].
    pub field: Option<ComplexField>,
    /// Unresolved launch Jones vector, converted to a world field at the first
    /// surface hit.
    pub pending_jones: Option<JonesVector>,
    /// Readout pair carried along the beam through folds.
    pub beam_frame: Option<BeamFrame>,
}

/// One plane-wave beam in flight.
#[derive(Debug, Clone, PartialEq)]
pub struct Beam {
    /// Outer boundary vertices in **world** coordinates, coplanar, convex or
    /// non-convex, on the surface the beam leaves or on the launch plane.
    pub polygon: Vec<Vec3>,
    /// Optional hole contours in **world** coordinates (for annular or
    /// obscured beams).
    pub holes: Vec<Vec<Vec3>>,
    /// Unit propagation direction in world coordinates.
    pub direction: Vec3,
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// Total optical power carried by the beam.
    pub power: f64,
    /// Slope of the density on the surface the beam leaves, in its local
    /// coordinates and per mm: it falls as `exp(−slope·r)`. Zero for a uniform
    /// beam; only bulk absorption changes it.
    pub slope: [f64; 2],
    /// Polarization state when tracing in polarized mode.
    pub polarization: Option<BeamPolarization>,
    /// Number of interactions behind this beam.
    pub depth: u32,
    /// Number of total internal reflections behind this beam.
    pub tir_count: u32,
    /// Surface id the beam just left, or `None` at launch.
    pub from: Option<usize>,
    /// Re-weightable path signature of `(surface, region, branch_kind)` counts.
    pub signature: PathSignature,
}

impl Beam {
    /// Exact cross-section area normal to [`Self::direction`], in mm².
    #[must_use]
    pub fn cross_section_area(&self) -> f64 {
        if self.polygon.len() < 3 {
            return 0.0;
        }
        let p0 = self.polygon[0];
        let (u, v) = cross_section_basis(&self.direction);
        let outer: Vec<[f64; 2]> = self
            .polygon
            .iter()
            .map(|p| {
                let r = *p - p0;
                [r.dot(&u), r.dot(&v)]
            })
            .collect();
        let holes: Vec<Vec<[f64; 2]>> = self
            .holes
            .iter()
            .map(|h| {
                h.iter()
                    .map(|p| {
                        let r = *p - p0;
                        [r.dot(&u), r.dot(&v)]
                    })
                    .collect()
            })
            .collect();
        Poly2::with_holes(outer, holes).map_or(0.0, |p| p.area())
    }

    /// Mean power per unit cross-section area normal to [`Self::direction`].
    #[must_use]
    pub fn power_density(&self) -> f64 {
        let area = self.cross_section_area();
        if area > MIN_AREA { self.power / area } else { 0.0 }
    }
}

/// Limits and options for [`BeamTracer`].
#[derive(Debug, Clone, PartialEq)]
pub struct BeamConfig {
    /// Relative energy cutoff: children carrying less than
    /// `energy_cutoff * launch.power` are culled and booked into
    /// [`BeamResult::cutoff`].
    pub energy_cutoff: f64,
    /// Maximum number of interactions along one beam branch.
    pub max_depth: u32,
    /// Safety cap on the total surface–piece interactions of one
    /// [`BeamTracer::trace_field`] call; remaining beams go to `cutoff`.
    pub max_interactions: usize,
    /// Optional surface id of the eyebox detector.
    pub eyebox: Option<usize>,
    /// Whether to propagate the complex electric field and record Stokes
    /// vectors on detector beams.
    pub polarized: bool,
    /// Whether to use the 2-D translate-and-clip fast path automatically on
    /// parallel-face grating slabs with no internal tilted facets. Defaults to
    /// `true`; set to `false` to force the general 3-D visibility engine.
    pub use_slab_fast_path: bool,
    /// Beam-merging policy. Defaults to [`MergePolicy::auto_geometry`].
    pub merge: MergePolicy,
    /// Whether to union adjacent pieces with equal densities (`1e-12` relative)
    /// when popping a merged arrangement. Defaults to `true`.
    pub union_equal_density: bool,
    /// When `true`, applies `energy_cutoff` per individual piece (matching
    /// [`MergePolicy::None`]'s per-beam cutoff) instead of only to whole popped
    /// arrangements. Defaults to `true`.
    pub piece_cutoff: bool,
    /// Whether the media absorb along the path; see
    /// [`Self::with_bulk_absorption`]. Off by default.
    pub bulk_absorption: bool,
}

impl Default for BeamConfig {
    fn default() -> Self {
        Self {
            energy_cutoff: 1e-12,
            max_depth: 64,
            max_interactions: 1_000_000,
            eyebox: None,
            polarized: false,
            use_slab_fast_path: true,
            merge: MergePolicy::default(),
            union_equal_density: true,
            piece_cutoff: true,
            bulk_absorption: false,
        }
    }
}

impl BeamConfig {
    /// Sets the relative energy cutoff.
    #[must_use]
    pub fn with_energy_cutoff(mut self, cutoff: f64) -> Self {
        self.energy_cutoff = cutoff;
        self
    }

    /// Sets the maximum interaction depth.
    #[must_use]
    pub fn with_max_depth(mut self, max_depth: u32) -> Self {
        self.max_depth = max_depth;
        self
    }

    /// Sets the maximum interaction count.
    #[must_use]
    pub fn with_max_interactions(mut self, max_interactions: usize) -> Self {
        self.max_interactions = max_interactions;
        self
    }

    /// Declares the eyebox detector surface id.
    #[must_use]
    pub fn with_eyebox(mut self, detector: usize) -> Self {
        self.eyebox = Some(detector);
        self
    }

    /// Enables or disables polarized tracing.
    #[must_use]
    pub fn with_polarized(mut self, polarized: bool) -> Self {
        self.polarized = polarized;
        self
    }

    /// Enables or disables the 2-D slab fast path for parallel-face plates.
    #[must_use]
    pub fn with_slab_fast_path(mut self, enabled: bool) -> Self {
        self.use_slab_fast_path = enabled;
        self
    }

    /// Sets the beam-merging policy.
    #[must_use]
    pub fn with_merge(mut self, merge: MergePolicy) -> Self {
        self.merge = merge;
        self
    }

    /// Enables or disables unioning adjacent equal-density pieces in merged
    /// arrangements (default `true`).
    #[must_use]
    pub fn with_merge_union(mut self, enabled: bool) -> Self {
        self.union_equal_density = enabled;
        self
    }

    /// Enables or disables per-piece energy cutoffs in merged modes (default
    /// `false`, which applies the cutoff to whole popped arrangements).
    ///
    /// When `true`, each child or piece below `energy_cutoff * launch.power`
    /// is booked into [`BeamResult::cutoff`] immediately, matching
    /// [`MergePolicy::None`]'s per-beam cutoff rule.
    #[must_use]
    pub fn with_piece_cutoff(mut self, enabled: bool) -> Self {
        self.piece_cutoff = enabled;
        self
    }

    /// Lets the media absorb along the path, as
    /// [`TraceConfig::with_bulk_absorption`](crate::TraceConfig::with_bulk_absorption)
    /// does for rays, from the launch plane on.
    ///
    /// The loss is exact, also where a tilted facet makes the path longer on
    /// one side of the beam than on the other, and it is booked in
    /// [`BeamResult::absorbed`]. The re-weighting tables of this tracer include
    /// it. Light that leaves the scene pays nothing for its last run, and
    /// neither does light that an absorbing rim takes in the slab fast path.
    #[must_use]
    pub fn with_bulk_absorption(mut self) -> Self {
        self.bulk_absorption = true;
        self
    }
}

/// A plane-wave launch for [`BeamTracer::trace_field`].
#[derive(Debug, Clone, PartialEq)]
pub struct BeamLaunch {
    /// Outer boundary of the launch aperture on the launch plane, in world mm.
    pub polygon: Vec<Vec3>,
    /// Optional hole contours on the launch plane, in world mm.
    pub holes: Vec<Vec<Vec3>>,
    /// Unit propagation direction in world coordinates.
    pub direction: Vec3,
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// Total optical power of the launched beam.
    pub power: f64,
    /// Optional polarization state for polarized tracing.
    pub polarization: Option<LaunchPolarization>,
}

impl BeamLaunch {
    /// Constructs a scalar plane-wave launch.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the polygon has fewer than 3 vertices,
    /// `direction` is zero or non-finite, `wavelength_nm` is not positive, or
    /// `power` is negative or non-finite.
    pub fn new(polygon: Vec<Vec3>, direction: Vec3, wavelength_nm: f64, power: f64) -> Result<Self> {
        if polygon.len() < 3 || !polygon.iter().all(|p| p.iter().all(|v| v.is_finite())) {
            return Err(Error::InvalidParameter(
                "launch polygon must have at least 3 finite vertices".into(),
            ));
        }
        let norm = direction.norm();
        if !(norm.is_finite() && norm > 1e-15) {
            return Err(Error::InvalidParameter(
                "launch direction must be a non-zero finite vector".into(),
            ));
        }
        crate::error::positive(wavelength_nm, "launch wavelength")?;
        crate::error::non_negative(power, "launch power")?;
        Ok(Self {
            polygon,
            holes: Vec::new(),
            direction: direction / norm,
            wavelength_nm,
            power,
            polarization: None,
        })
    }

    /// Attaches a launch [`JonesVector`], resolved in the first hit surface's
    /// `(ŝ, p̂_in)` pair.
    #[must_use]
    pub fn with_jones(mut self, state: JonesVector) -> Self {
        self.polarization = Some(LaunchPolarization::Jones(state));
        self
    }

    /// Attaches a world-frame [`ComplexField`], updating [`Self::power`] to
    /// `|field|²` to match
    /// [`Tracer::trace_one_polarized_field`](crate::Tracer::trace_one_polarized_field).
    #[must_use]
    pub fn with_field(mut self, field: ComplexField) -> Self {
        self.power = field_power(&field);
        self.polarization = Some(LaunchPolarization::Field(field));
        self
    }

    /// Builds a launch from one `(field, wavelength)` entry of a
    /// [`SourceGrid`].
    ///
    /// Uses the pupil grid's extent as the launch rectangle on the source's
    /// launch plane `(right, up)`. For a regular cell-centre grid produced by
    /// [`PupilGrid::square`](crate::PupilGrid::square), the cell half-step is
    /// restored so the polygon matches the exact `[-half_w, half_w] × [-half_h, half_h]`
    /// aperture at every grid density. The launch power is
    /// `grid.total_flux / (grid.n_fields() * grid.n_wavelengths())`, matching
    /// the sum of ray energies in `grid.rays()` for that `(field, wavelength)`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `field` or `wavelength` is out of range,
    /// or if the pupil grid has zero spatial extent (e.g. a single point).
    pub fn from_source_grid(grid: &SourceGrid, field: usize, wavelength: usize) -> Result<Self> {
        if let Some(distance) = grid.source_distance_mm {
            return Err(Error::InvalidParameter(format!(
                "beam tracer requires a collimated (plane-wave) source, but SourceGrid has a finite-distance point source ({distance} mm)"
            )));
        }
        let angles = grid.field_angles();
        let &(theta_x, theta_y) = angles
            .get(field)
            .ok_or_else(|| Error::InvalidParameter(format!("field index {field} out of range ({})", angles.len())))?;
        let &wavelength_nm = grid.wavelengths_nm.get(wavelength).ok_or_else(|| {
            Error::InvalidParameter(format!(
                "wavelength index {wavelength} out of range ({})",
                grid.wavelengths_nm.len()
            ))
        })?;
        let (x0, x1, y0, y1) = pupil_extent(&grid.pupil.points)?;
        let right = grid.right();
        let up = grid.up;
        let (pu, pv) = grid.pupil_axes.unwrap_or((right, up));
        let direction = (grid.forward * (theta_x.cos() * theta_y.cos())
            + right * theta_x.sin()
            + up * (theta_y.sin() * theta_x.cos()))
        .normalize();
        let backoff = direction * grid.backoff_mm;
        let polygon = vec![
            grid.origin + pu * x0 + pv * y0 - backoff,
            grid.origin + pu * x1 + pv * y0 - backoff,
            grid.origin + pu * x1 + pv * y1 - backoff,
            grid.origin + pu * x0 + pv * y1 - backoff,
        ];
        #[allow(clippy::cast_precision_loss)]
        let power = grid.total_flux / (grid.n_fields() * grid.n_wavelengths()) as f64;
        Self::new(polygon, direction, wavelength_nm, power)
    }
}

/// One beam footprint recorded on a detector surface.
#[derive(Debug, Clone, PartialEq)]
pub struct DetectorBeam {
    /// Surface id of the detector in the scene.
    pub surface: usize,
    /// Outer boundary polygon in the detector surface's local `(x, y)` mm.
    pub polygon: Vec<[f64; 2]>,
    /// Optional hole contours in the detector surface's local `(x, y)` mm.
    pub holes: Vec<Vec<[f64; 2]>>,
    /// Optical power delivered by this beam footprint.
    pub power: f64,
    /// Slope of its density in local coordinates, per mm: the density falls as
    /// `exp(−slope·r)`. Zero for a uniform footprint; only bulk absorption
    /// changes it.
    pub slope: [f64; 2],
    /// World-frame electric field removed at the detector in polarized mode.
    pub field: Option<ComplexField>,
    /// Stokes vector in the detector hit's `(ŝ, p̂_in)` pair in polarized mode.
    pub stokes: Option<Stokes>,
    /// Re-weightable path signature of `(surface, region, branch_kind)` counts.
    pub signature: PathSignature,
    /// Interaction depth when this beam reached the detector.
    pub depth: u32,
    /// Total internal reflections before arrival.
    pub tir_count: u32,
}

impl DetectorBeam {
    /// Exact area of the detector footprint (outer minus holes), in mm².
    #[must_use]
    pub fn area(&self) -> f64 {
        Poly2::with_holes(self.polygon.clone(), self.holes.clone()).map_or(0.0, |p| p.area())
    }
}

/// Optical path of a detector footprint from a single plane-wave launch.
///
/// The optical path is affine in the detector's local coordinates. Its
/// gradient is the tangential component of the incident optical wavevector
/// divided by the vacuum wavenumber. Interface amplitudes carry their own
/// phase in [`DetectorBeam::field`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DetectorBeamPhase {
    path_at_origin: CompensatedSum,
    gradient: [f64; 2],
    direction: Vec3,
}

impl DetectorBeamPhase {
    /// Optical path in mm at the detector-local position `[x, y]` in mm.
    #[must_use]
    pub fn optical_path_mm(&self, position: [f64; 2]) -> f64 {
        let mut path = self.path_at_origin;
        path.add(self.gradient[0] * position[0]);
        path.add(self.gradient[1] * position[1]);
        path.value()
    }

    /// Unit incident propagation direction in world coordinates at the detector.
    ///
    /// This is the direction used to rotate the world-frame complex field into
    /// the detector's local `(x, y)` transverse frame (the same detector-frame
    /// convention as [`Eyebox::stokes_map`](crate::Eyebox::stokes_map)).
    #[must_use]
    pub fn incident_direction(&self) -> Vec3 {
        self.direction
    }

    /// Optical path in mm of this footprint minus another at the same position.
    ///
    /// Both footprints must use the same detector coordinates and phase
    /// reference. Footprints from one launch share that reference.
    #[must_use]
    pub fn difference_mm(&self, other: &Self, position: [f64; 2]) -> f64 {
        let mut difference = self.path_at_origin;
        difference.add(-other.path_at_origin.plain());
        difference.add(-other.path_at_origin.compensation());
        difference.add((self.gradient[0] - other.gradient[0]) * position[0]);
        difference.add((self.gradient[1] - other.gradient[1]) * position[1]);
        difference.value()
    }

    /// The same difference as a linear function of the detector position.
    pub(crate) fn path_difference(&self, other: &Self) -> LinearPath {
        LinearPath {
            constant: self.difference_mm(other, [0.0; 2]),
            gradient: [
                self.gradient[0] - other.gradient[0],
                self.gradient[1] - other.gradient[1],
            ],
        }
    }
}

/// Phase-resolved trace of one source point, wavelength, and polarization state.
#[derive(Debug, Clone, PartialEq)]
pub struct PhasedBeamResult {
    result: BeamResult,
    phases: Vec<DetectorBeamPhase>,
    wavelength_nm: f64,
}

impl PhasedBeamResult {
    /// The ordinary beam trace result, including its incoherent power ledger.
    #[must_use]
    pub fn result(&self) -> &BeamResult {
        &self.result
    }

    /// Vacuum wavelength of the phase-resolved launch, in nm.
    #[must_use]
    pub fn wavelength_nm(&self) -> f64 {
        self.wavelength_nm
    }

    /// Each detector footprint and the optical path associated with it.
    pub fn detector_beams(&self) -> impl ExactSizeIterator<Item = (&DetectorBeam, &DetectorBeamPhase)> {
        self.result.detector_beams.iter().zip(&self.phases)
    }
}

/// Result of tracing one plane-wave field with [`BeamTracer::trace_field`].
#[derive(Debug, Clone, Default, PartialEq)]
pub struct BeamResult {
    /// Total launched power.
    pub input: f64,
    /// Power removed at [`SurfaceRole::Detector`] surfaces.
    pub delivered: f64,
    /// Power removed at [`SurfaceRole::Optical`] surfaces, and in the media with
    /// [`BeamConfig::with_bulk_absorption`].
    pub absorbed: f64,
    /// Power removed at [`SurfaceRole::Edge`] side walls.
    pub edge: f64,
    /// Power culled by `energy_cutoff`, `max_depth`, or `max_interactions`.
    pub cutoff: f64,
    /// Power that missed every surface and left the scene.
    pub escaped: f64,
    /// Every beam footprint delivered to a detector surface.
    pub detector_beams: Vec<DetectorBeam>,
    /// First scalar branch weight observed per [`EventKey`], a summary for
    /// tracing diagnostics. The scalar table uses the delivered query history.
    pub observed_weights: Vec<(EventKey, f64)>,
    /// Total beams popped and propagated from the work stack.
    pub beams_traced: usize,
    /// Number of geometric or branch splits that produced more than one piece
    /// or child beam.
    pub beams_split: usize,
    /// Number of beams culled by `energy_cutoff`, `max_depth`, or
    /// `max_interactions`.
    pub beams_culled: usize,
    /// Total surface–piece interactions evaluated.
    pub interactions: usize,
    /// Deepest interaction depth reached.
    pub max_depth: u32,
    /// Number of merged arrangements popped from the worklist (`0` for
    /// [`MergePolicy::None`]).
    pub arrangements_popped: usize,
    /// Total polygon pieces propagated across all popped arrangements (`0` for
    /// [`MergePolicy::None`]).
    pub merged_pieces_popped: usize,
    /// Peak number of disjoint polygon pieces held in any single pending
    /// arrangement (`0` for [`MergePolicy::None`]).
    pub peak_pending_arrangement: usize,
    /// Total pieces eliminated by unioning adjacent equal-density polygons
    /// (`0` for [`MergePolicy::None`]).
    pub union_pieces_saved: usize,
    /// Number of pieces merged by exact footprint coincidence under
    /// [`MergePolicy::Auto`] (`0` for other policies).
    pub exact_coincidence_merges: usize,
    /// Number of partial-overlap clusters whose trial overlay was accepted
    /// (did not fragment) under [`MergePolicy::Auto`] (`0` for other policies).
    pub overlays_accepted: usize,
    /// Number of partial-overlap clusters whose trial overlay was rejected
    /// (fragmented) under [`MergePolicy::Auto`] (`0` for other policies).
    pub overlays_rejected: usize,
    /// Merged pieces popped at each depth `d` (indexed by `d`; empty for
    /// [`MergePolicy::None`]).
    pub pieces_by_depth: Vec<usize>,
    /// Cumulative nanoseconds spent in arrangement overlay (`deposit`) during a
    /// merged trace (`0` for [`MergePolicy::None`]).
    pub overlay_ns: u64,
    /// Cumulative nanoseconds spent in equal-density polygon unioning during a
    /// merged trace (`0` for [`MergePolicy::None`]).
    pub union_ns: u64,
    /// Cumulative nanoseconds spent in visibility & clipping during a merged
    /// trace (`0` for [`MergePolicy::None`]).
    pub visibility_ns: u64,
    /// Cumulative nanoseconds spent in surface interaction evaluation during a
    /// merged trace (`0` for [`MergePolicy::None`]).
    pub interact_ns: u64,
}

impl BeamResult {
    /// Sum of the five energy buckets: `delivered + absorbed + edge + cutoff + escaped`.
    #[must_use]
    pub fn accounted(&self) -> f64 {
        self.delivered + self.absorbed + self.edge + self.cutoff + self.escaped
    }

    /// Unaccounted energy `input - accounted`; zero in exact arithmetic.
    #[must_use]
    pub fn imbalance(&self) -> f64 {
        self.input - self.accounted()
    }

    /// Whether the energy ledger closes within `tolerance` absolute energy.
    #[must_use]
    pub fn closes(&self, tolerance: f64) -> bool {
        self.imbalance().abs() <= tolerance
    }

    /// Looks up the first scalar branch weight observed for `key`, if recorded.
    /// Later occurrences can have other weights.
    #[must_use]
    pub fn observed_weight(&self, key: &EventKey) -> Option<f64> {
        self.observed_weights
            .binary_search_by(|(k, _)| k.cmp_key(key))
            .ok()
            .map(|idx| self.observed_weights[idx].1)
    }

    /// Sum of [`DetectorBeam::stokes`] across all detector beams, or `None`
    /// for a scalar trace (or if no polarized detector beam arrived).
    /// The summands use their respective incidence bases. Interpret the
    /// polarization components together only for a common incidence basis.
    #[must_use]
    pub fn stokes_total(&self) -> Option<Stokes> {
        let mut total = Stokes::default();
        let mut any = false;
        for beam in &self.detector_beams {
            if let Some(stokes) = beam.stokes {
                total.add(&stokes);
                any = true;
            }
        }
        any.then_some(total)
    }

    fn record_observed_weight(&mut self, key: EventKey, weight: f64) {
        if let Err(idx) = self.observed_weights.binary_search_by(|(k, _)| k.cmp_key(&key)) {
            self.observed_weights.insert(idx, (key, weight));
        }
    }
}

/// Exact polygon beam tracer over a planar [`Scene`].
#[derive(Debug)]
pub struct BeamTracer<'a> {
    scene: &'a Scene,
    config: &'a BeamConfig,
    planes: Vec<PlanarSurface>,
    normals: NormalClasses,
    slab_fast: Option<SlabFastPath>,
}

impl<'a> BeamTracer<'a> {
    /// Validates that every surface in `scene` is planar and precomputes its
    /// world-space plane and aperture polygons.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if any surface is curved (naming the first
    /// curved surface), or if [`BeamConfig::eyebox`] names a surface id outside
    /// `scene`.
    pub fn new(scene: &'a Scene, config: &'a BeamConfig) -> Result<Self> {
        for (id, scene_surface) in scene.surfaces().iter().enumerate() {
            if Rehit::of(&scene_surface.surface) != Rehit::Never {
                let label = scene_surface.name.as_deref().unwrap_or("<unnamed>");
                return Err(Error::InvalidParameter(format!(
                    "beam tracer requires planar surfaces only, but surface {id} ({label}) is curved"
                )));
            }
        }
        if let Some(eyebox) = config.eyebox
            && eyebox >= scene.len()
        {
            return Err(Error::InvalidParameter(format!(
                "eyebox detector id {eyebox} is outside scene of {} surfaces",
                scene.len()
            )));
        }
        let planes: Vec<PlanarSurface> = scene.surfaces().iter().map(|s| PlanarSurface::of(&s.surface)).collect();
        let normals = NormalClasses::of(&planes);
        let slab_fast = if config.use_slab_fast_path {
            SlabFastPath::detect(scene, &planes)
        } else {
            None
        };
        Ok(Self {
            scene,
            config,
            planes,
            normals,
            slab_fast,
        })
    }

    /// Whether the 2-D slab fast path is active for this scene and config.
    #[must_use]
    pub fn uses_slab_fast_path(&self) -> bool {
        self.slab_fast.is_some()
    }

    /// The absorption of the media at a wavelength, if it is switched on and
    /// there is any.
    fn bulk_loss(&self, wavelength_nm: f64) -> Result<Option<BulkLoss>> {
        if self.config.bulk_absorption {
            BulkLoss::of(self.scene, wavelength_nm)
        } else {
            Ok(None)
        }
    }

    /// A beam on its way from surface `from`, or from the launch polygon.
    fn run<'l>(
        &self,
        loss: &'l BulkLoss,
        from: Option<usize>,
        polygon: &[Vec3],
        slope: [f64; 2],
        direction: Vec3,
    ) -> Option<Run<'l>> {
        if let Some(id) = from {
            let frame = &self.scene.surfaces()[id].surface.frame;
            return Some(Run::leaving(loss, frame, slope, direction));
        }
        if polygon.len() < 3 {
            return None;
        }
        let (start, normal) = polygon_plane(polygon, &direction);
        Some(Run::launch(loss, start, normal, direction))
    }

    /// A world polygon in the coordinates of the surface it lies on.
    fn on_surface(&self, from: Option<usize>, outer: &[Vec3], holes: &[Vec<Vec3>]) -> Option<Poly2> {
        let frame = &self.scene.surfaces()[from?].surface.frame;
        let local = |contour: &[Vec3]| -> Vec<[f64; 2]> {
            contour
                .iter()
                .map(|p| {
                    let p = frame.to_local_point(*p);
                    [p.x, p.y]
                })
                .collect()
        };
        Poly2::with_holes(local(outer), holes.iter().map(|hole| local(hole)).collect())
    }

    /// Traces a single plane-wave field launch through the planar scene.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if a material returns a non-finite refractive
    /// index, or if polarized mode is enabled without a launch polarization.
    pub fn trace_field(&self, launch: &BeamLaunch) -> Result<BeamResult> {
        if self.config.merge != MergePolicy::None {
            return self.trace_field_merged(launch);
        }
        self.trace_field_unmerged(launch, None)
    }

    /// Traces one polarized plane wave and retains each detector path's phase.
    ///
    /// Phase is referenced to the wavefront through the first launch vertex.
    /// A diffraction order's phase ramp is referenced to its surface frame
    /// origin. Trace distinct source points, wavelengths, or independent
    /// polarization states in separate calls.
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] unless polarized tracing is enabled,
    /// merging is disabled, and the launch has a vertex and polarization state.
    /// Also propagates errors from [`Self::trace_field`].
    pub fn trace_field_with_phase(&self, launch: &BeamLaunch) -> Result<PhasedBeamResult> {
        if !self.config.polarized || self.config.merge != MergePolicy::None || launch.polygon.is_empty() {
            return Err(Error::InvalidParameter(
                "phase tracing requires a polarized, unmerged plane-wave launch with an aperture".into(),
            ));
        }
        let mut phases = Vec::new();
        let result = self.trace_field_unmerged(launch, Some(&mut phases))?;
        Ok(PhasedBeamResult {
            result,
            phases,
            wavelength_nm: launch.wavelength_nm,
        })
    }

    fn trace_field_unmerged(
        &self,
        launch: &BeamLaunch,
        mut phases: Option<&mut Vec<DetectorBeamPhase>>,
    ) -> Result<BeamResult> {
        let cfg = self.config;
        let abs_cutoff = cfg.energy_cutoff * launch.power;
        let loss = self.bulk_loss(launch.wavelength_nm)?;

        let init_pol = if cfg.polarized {
            match launch.polarization {
                Some(LaunchPolarization::Jones(jones)) => Some(BeamPolarization {
                    field: None,
                    pending_jones: Some(jones),
                    beam_frame: None,
                }),
                Some(LaunchPolarization::Field(field)) => Some(BeamPolarization {
                    field: Some(field),
                    pending_jones: None,
                    beam_frame: None,
                }),
                None => {
                    return Err(Error::InvalidParameter(
                        "polarized beam trace requires BeamLaunch::polarization to be set".into(),
                    ));
                }
            }
        } else {
            None
        };

        let mut stack = vec![(
            Beam {
                polygon: launch.polygon.clone(),
                holes: launch.holes.clone(),
                direction: launch.direction,
                wavelength_nm: launch.wavelength_nm,
                power: launch.power,
                slope: [0.0; 2],
                polarization: init_pol,
                depth: 0,
                tir_count: 0,
                from: None,
                signature: PathSignature::new(),
            },
            phases.as_ref().map(|_| CompensatedSum::new()),
        )];

        let mut out = BeamResult {
            input: launch.power,
            ..BeamResult::default()
        };
        let mut branches: Vec<Branch> = Vec::with_capacity(8);

        while let Some((beam, path)) = stack.pop() {
            if beam.power < abs_cutoff || beam.depth > cfg.max_depth || out.interactions >= cfg.max_interactions {
                out.cutoff += beam.power;
                out.beams_culled += 1;
                continue;
            }
            out.beams_traced += 1;

            let run = loss
                .as_ref()
                .and_then(|loss| self.run(loss, beam.from, &beam.polygon, beam.slope, beam.direction));
            let mut prop = self
                .slab_fast
                .as_ref()
                .and_then(|fast| {
                    fast.try_propagate(&self.planes, &beam.polygon, &beam.holes, beam.direction, beam.from)
                })
                .unwrap_or_else(|| {
                    propagate_beam(
                        self.scene,
                        &self.planes,
                        &beam.polygon,
                        &beam.holes,
                        beam.direction,
                        beam.from,
                    )
                });
            if let Some(run) = &run {
                run.share_out(
                    self.scene,
                    &self.planes,
                    beam.slope,
                    || self.on_surface(beam.from, &beam.polygon, &beam.holes),
                    &mut prop,
                );
            }
            if prop.escaped_fraction > 0.0 {
                out.escaped += beam.power * prop.escaped_fraction;
            }
            if prop.edge_fraction > 0.0 {
                out.edge += beam.power * prop.edge_fraction;
            }
            if prop.pieces.len() > 1 {
                out.beams_split += prop.pieces.len() - 1;
            }

            for piece in prop.pieces {
                let mut piece_power = beam.power * piece.area_fraction;
                if piece_power <= 0.0 {
                    continue;
                }
                if out.interactions >= cfg.max_interactions {
                    out.cutoff += piece_power;
                    out.beams_culled += 1;
                    continue;
                }

                let id = piece.surface_id;
                let scene_surface = &self.scene.surfaces()[id];
                let surface = &scene_surface.surface;

                let Some([px, py]) = piece.local_poly.interior_point() else {
                    out.escaped += piece_power;
                    continue;
                };
                let arrival = run
                    .as_ref()
                    .map_or(Arrival::CLEAR, |run| run.arrive(self.scene, &piece));
                if run.is_some() {
                    let left = piece_power * arrival.kept;
                    out.absorbed += piece_power - left;
                    piece_power = left;
                    if piece_power <= 0.0 {
                        continue;
                    }
                }
                // Share of the beam's power that reaches the surface here.
                let piece_share = piece.area_fraction * arrival.kept;
                let local_dir = surface.frame.to_local_direction(beam.direction).normalize();
                let front_face = local_dir.z > 0.0;
                let local_normal = if front_face {
                    Vec3::new(0.0, 0.0, -1.0)
                } else {
                    Vec3::new(0.0, 0.0, 1.0)
                };
                let local_hit = Hit {
                    t: 0.0,
                    point: Vec3::new(px, py, 0.0),
                    normal: local_normal,
                    front_face,
                };
                let (n1, n2) = scene_surface.media(front_face, beam.wavelength_nm);
                check_indices(n1, n2)?;
                let path_at_surface = path.map(|mut path| {
                    let previous_origin = beam
                        .from
                        .map_or(launch.polygon[0], |id| self.scene.surfaces()[id].surface.frame.origin());
                    // A plane wave's phase advances by k·Δr between reference
                    // points, even when they lie on different rays.
                    let displacement = surface.frame.origin() - previous_origin;
                    path.add(n1.re * beam.direction.dot(&displacement));
                    path
                });

                let coating = surface.interaction.coating().or(surface.coating.as_deref());
                let mut ctx = Context::new(local_dir, &local_hit, n1, n2, beam.wavelength_nm, coating);
                if cfg.polarized {
                    ctx = ctx.with_amplitudes();
                }

                branches.clear();
                surface.interaction.interact(&ctx, &mut branches);
                out.interactions += 1;
                out.max_depth = out.max_depth.max(beam.depth + 1);

                let mut piece_sig = beam.signature.clone();
                piece_sig.record_area_fraction(piece_share);

                let world_outer: Vec<Vec3> = piece
                    .local_poly
                    .outer
                    .iter()
                    .map(|&[x, y]| surface.frame.to_global_point(Vec3::new(x, y, 0.0)))
                    .collect();
                let world_holes: Vec<Vec<Vec3>> = piece
                    .local_poly
                    .holes
                    .iter()
                    .map(|h| {
                        h.iter()
                            .map(|&[x, y]| surface.frame.to_global_point(Vec3::new(x, y, 0.0)))
                            .collect()
                    })
                    .collect();

                if cfg.polarized {
                    let global_normal = surface.frame.to_global_direction(local_normal).normalize();
                    let basis_in = taffeta_core::polarization::sp_basis_of_unit(&beam.direction, &global_normal);
                    let pol = beam.polarization.unwrap_or(BeamPolarization {
                        field: None,
                        pending_jones: None,
                        beam_frame: None,
                    });
                    let incident: ComplexField = if let Some(jones) = pol.pending_jones {
                        let scale = piece_power.max(0.0).sqrt();
                        let mut f = jones.to_field(&basis_in.0, &basis_in.1);
                        for z in f.iter_mut() {
                            *z *= scale;
                        }
                        f
                    } else {
                        let mut f = pol.field.unwrap_or_else(ComplexField::zeros);
                        let scale = piece_share.max(0.0).sqrt();
                        for z in f.iter_mut() {
                            *z *= scale;
                        }
                        f
                    };

                    let kind = surface.interaction.kind_at(&local_hit.point);
                    let mut carried = 0.0;
                    if branches.len() > 1 {
                        out.beams_split += branches.len() - 1;
                    }
                    for branch in &branches {
                        let out_dir = surface.frame.to_global_direction(branch.direction).normalize();
                        let amplitudes = branch_amplitudes(&ctx, branch, kind);
                        let pair_in = taffeta_core::polarization::turning_pair(&basis_in, &out_dir);
                        let p_leave = taffeta_core::polarization::p_out_of_unit(&pair_in.0, &out_dir, amplitudes.side);
                        let matrix = amplitudes.prt_diagonal_with(&pair_in, &p_leave);
                        let mut child_frame = pol.beam_frame.unwrap_or_else(|| BeamFrame::new(basis_in.0, basis_in.1));
                        child_frame.carry_through(&pair_in, &p_leave);
                        let child_field = matrix * incident;
                        let child_power = field_power(&child_field);
                        carried += child_power;

                        if child_power <= 0.0 {
                            continue;
                        }
                        if child_power < abs_cutoff || beam.depth + 1 > cfg.max_depth {
                            out.cutoff += child_power;
                            out.beams_culled += 1;
                            continue;
                        }
                        let mut sig = piece_sig.clone();
                        sig.record_branch(EventKey {
                            surface: id,
                            region: piece.region_index,
                            kind: branch.kind,
                        });
                        let is_tir = branch.kind == BranchKind::TotalInternalReflection;
                        stack.push((
                            Beam {
                                polygon: world_outer.clone(),
                                holes: world_holes.clone(),
                                direction: out_dir,
                                wavelength_nm: beam.wavelength_nm,
                                power: child_power,
                                slope: arrival.slope,
                                polarization: Some(BeamPolarization {
                                    field: Some(child_field),
                                    pending_jones: None,
                                    beam_frame: Some(child_frame),
                                }),
                                depth: beam.depth + 1,
                                tir_count: beam.tir_count + u32::from(is_tir),
                                from: Some(id),
                                signature: sig,
                            },
                            path_at_surface,
                        ));
                    }

                    let removed = (piece_power - carried).max(0.0);
                    if removed > 0.0 {
                        match scene_surface.role {
                            SurfaceRole::Detector => {
                                let mut stokes = Stokes::from_field(&incident, &basis_in.0, &basis_in.1);
                                if piece_power > 0.0 && (removed - piece_power).abs() > 1e-15 * piece_power {
                                    let scale = removed / piece_power;
                                    stokes.s0 *= scale;
                                    stokes.s1 *= scale;
                                    stokes.s2 *= scale;
                                    stokes.s3 *= scale;
                                }
                                out.delivered += removed;
                                out.detector_beams.push(DetectorBeam {
                                    surface: id,
                                    polygon: piece.local_poly.outer,
                                    holes: piece.local_poly.holes,
                                    power: removed,
                                    slope: arrival.slope,
                                    field: Some(incident),
                                    stokes: Some(stokes),
                                    signature: piece_sig,
                                    depth: beam.depth,
                                    tir_count: beam.tir_count,
                                });
                                if let (Some(phases), Some(path_at_origin)) = (phases.as_deref_mut(), path_at_surface) {
                                    phases.push(DetectorBeamPhase {
                                        path_at_origin,
                                        gradient: [n1.re * local_dir.x, n1.re * local_dir.y],
                                        direction: beam.direction,
                                    });
                                }
                            }
                            SurfaceRole::Optical => out.absorbed += removed,
                            SurfaceRole::Edge => out.edge += removed,
                        }
                    }
                } else {
                    let mut carried = 0.0;
                    if branches.len() > 1 {
                        out.beams_split += branches.len() - 1;
                    }
                    for branch in &branches {
                        let key = EventKey {
                            surface: id,
                            region: piece.region_index,
                            kind: branch.kind,
                        };
                        out.record_observed_weight(key, branch.weight);
                        let child_power = piece_power * branch.weight;
                        carried += child_power;
                        if child_power <= 0.0 {
                            continue;
                        }
                        if child_power < abs_cutoff || beam.depth + 1 > cfg.max_depth {
                            out.cutoff += child_power;
                            out.beams_culled += 1;
                            continue;
                        }
                        let out_dir = surface.frame.to_global_direction(branch.direction).normalize();
                        let mut sig = piece_sig.clone();
                        sig.record_event(SignatureEvent::scalar(key, &ctx, branch.weight));
                        let is_tir = branch.kind == BranchKind::TotalInternalReflection;
                        stack.push((
                            Beam {
                                polygon: world_outer.clone(),
                                holes: world_holes.clone(),
                                direction: out_dir,
                                wavelength_nm: beam.wavelength_nm,
                                power: child_power,
                                slope: arrival.slope,
                                polarization: None,
                                depth: beam.depth + 1,
                                tir_count: beam.tir_count + u32::from(is_tir),
                                from: Some(id),
                                signature: sig,
                            },
                            None,
                        ));
                    }

                    let removed = (piece_power - carried).max(0.0);
                    if removed > 0.0 {
                        match scene_surface.role {
                            SurfaceRole::Detector => {
                                out.delivered += removed;
                                out.detector_beams.push(DetectorBeam {
                                    surface: id,
                                    polygon: piece.local_poly.outer,
                                    holes: piece.local_poly.holes,
                                    power: removed,
                                    slope: arrival.slope,
                                    field: None,
                                    stokes: None,
                                    signature: piece_sig,
                                    depth: beam.depth,
                                    tir_count: beam.tir_count,
                                });
                            }
                            SurfaceRole::Optical => out.absorbed += removed,
                            SurfaceRole::Edge => out.edge += removed,
                        }
                    }
                }
            }
        }

        let _ = polygon_plane;

        Ok(out)
    }

    /// Computes exact adjoint eyebox importance `I(surface, side, direction_class, region)`
    /// by tracing `launches` forward through this planar scene and
    /// back-propagating delivered eyebox power from leaves to parents in one
    /// linear reverse pass.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if a material returns a non-finite
    /// refractive index.
    pub fn adjoint_importance(&self, launches: &[BeamLaunch], eyebox_detector: usize) -> Result<BeamAdjointImportance> {
        struct AdjointBeam {
            polygon: Vec<Vec3>,
            holes: Vec<Vec<Vec3>>,
            direction: Vec3,
            wavelength_nm: f64,
            power: f64,
            depth: u32,
            from: Option<usize>,
            node: Option<usize>,
        }

        struct AdjointNode {
            parent: Option<usize>,
            surface: usize,
            outgoing_front: bool,
            direction: Vec3,
            region: usize,
            power: f64,
            delivered: f64,
        }

        struct Bucket {
            region: usize,
            direction: Vec3,
            sum_delivered: f64,
            sum_power: f64,
        }

        let cfg = self.config;
        let num_surfaces = self.scene.surfaces().len();
        let mut buckets: Vec<Vec<Bucket>> = (0..num_surfaces * 2).map(|_| Vec::new()).collect();
        let mut total_launch_power = 0.0_f64;
        let mut total_eyebox_delivered = 0.0_f64;
        let mut branches: Vec<Branch> = Vec::with_capacity(8);

        for launch in launches {
            total_launch_power += launch.power;
            let abs_cutoff = cfg.energy_cutoff * launch.power;
            let mut nodes: Vec<AdjointNode> = Vec::new();
            let mut stack: Vec<AdjointBeam> = vec![AdjointBeam {
                polygon: launch.polygon.clone(),
                holes: launch.holes.clone(),
                direction: launch.direction,
                wavelength_nm: launch.wavelength_nm,
                power: launch.power,
                depth: 0,
                from: None,
                node: None,
            }];
            let mut interactions = 0_usize;

            while let Some(beam) = stack.pop() {
                if beam.power < abs_cutoff || beam.depth > cfg.max_depth || interactions >= cfg.max_interactions {
                    continue;
                }
                let prop = self
                    .slab_fast
                    .as_ref()
                    .and_then(|fast| {
                        fast.try_propagate(&self.planes, &beam.polygon, &beam.holes, beam.direction, beam.from)
                    })
                    .unwrap_or_else(|| {
                        propagate_beam(
                            self.scene,
                            &self.planes,
                            &beam.polygon,
                            &beam.holes,
                            beam.direction,
                            beam.from,
                        )
                    });

                for piece in prop.pieces {
                    let piece_power = beam.power * piece.area_fraction;
                    if piece_power <= 0.0 || interactions >= cfg.max_interactions {
                        continue;
                    }
                    let id = piece.surface_id;
                    let scene_surface = &self.scene.surfaces()[id];
                    let surface = &scene_surface.surface;

                    let Some([px, py]) = piece.local_poly.interior_point() else {
                        continue;
                    };
                    let local_dir = surface.frame.to_local_direction(beam.direction).normalize();
                    let front_face = local_dir.z > 0.0;
                    let local_normal = if front_face {
                        Vec3::new(0.0, 0.0, -1.0)
                    } else {
                        Vec3::new(0.0, 0.0, 1.0)
                    };
                    let local_hit = Hit {
                        t: 0.0,
                        point: Vec3::new(px, py, 0.0),
                        normal: local_normal,
                        front_face,
                    };
                    let (n1, n2) = scene_surface.media(front_face, beam.wavelength_nm);
                    check_indices(n1, n2)?;

                    let coating = surface.interaction.coating().or(surface.coating.as_deref());
                    let ctx = Context::new(local_dir, &local_hit, n1, n2, beam.wavelength_nm, coating);

                    branches.clear();
                    surface.interaction.interact(&ctx, &mut branches);
                    interactions += 1;

                    let region = piece.region_index.map_or(0, |r| r + 1);
                    let mut carried = 0.0_f64;

                    let world_outer: Vec<Vec3> = if branches.is_empty() {
                        Vec::new()
                    } else {
                        piece
                            .local_poly
                            .outer
                            .iter()
                            .map(|&[x, y]| surface.frame.to_global_point(Vec3::new(x, y, 0.0)))
                            .collect()
                    };
                    let world_holes: Vec<Vec<Vec3>> = if branches.is_empty() {
                        Vec::new()
                    } else {
                        piece
                            .local_poly
                            .holes
                            .iter()
                            .map(|h| {
                                h.iter()
                                    .map(|&[x, y]| surface.frame.to_global_point(Vec3::new(x, y, 0.0)))
                                    .collect()
                            })
                            .collect()
                    };

                    for branch in &branches {
                        let child_power = piece_power * branch.weight;
                        carried += child_power;
                        if child_power <= 0.0 || child_power < abs_cutoff || beam.depth + 1 > cfg.max_depth {
                            continue;
                        }
                        let out_dir = surface.frame.to_global_direction(branch.direction).normalize();
                        let outgoing_front = branch.direction.z >= 0.0;
                        let child_node = nodes.len();
                        nodes.push(AdjointNode {
                            parent: beam.node,
                            surface: id,
                            outgoing_front,
                            direction: out_dir,
                            region,
                            power: child_power,
                            delivered: 0.0,
                        });
                        stack.push(AdjointBeam {
                            polygon: world_outer.clone(),
                            holes: world_holes.clone(),
                            direction: out_dir,
                            wavelength_nm: beam.wavelength_nm,
                            power: child_power,
                            depth: beam.depth + 1,
                            from: Some(id),
                            node: Some(child_node),
                        });
                    }

                    let removed = (piece_power - carried).max(0.0);
                    if removed > 0.0 && scene_surface.role == SurfaceRole::Detector && id == eyebox_detector {
                        total_eyebox_delivered += removed;
                        if let Some(p_idx) = beam.node
                            && let Some(parent_node) = nodes.get_mut(p_idx)
                        {
                            parent_node.delivered += removed;
                        }
                    }
                }
            }

            // Linear reverse back-propagation from leaves to root.
            for idx in (0..nodes.len()).rev() {
                let del = nodes[idx].delivered;
                if del > 0.0
                    && let Some(parent_idx) = nodes[idx].parent
                    && let Some(parent_node) = nodes.get_mut(parent_idx)
                {
                    parent_node.delivered += del;
                }
            }

            // Aggregate per (surface, outgoing_front, region, direction_class).
            for node in &nodes {
                let slot_idx = node.surface * 2 + usize::from(node.outgoing_front);
                if let Some(slot) = buckets.get_mut(slot_idx) {
                    if let Some(existing) = slot
                        .iter_mut()
                        .find(|b| b.region == node.region && b.direction.dot(&node.direction) > 1.0 - 1e-6)
                    {
                        existing.sum_delivered += node.delivered;
                        existing.sum_power += node.power;
                    } else {
                        slot.push(Bucket {
                            region: node.region,
                            direction: node.direction,
                            sum_delivered: node.delivered,
                            sum_power: node.power,
                        });
                    }
                }
            }
        }

        let slots: Vec<Vec<BeamImportanceEntry>> = buckets
            .into_iter()
            .map(|slot| {
                slot.into_iter()
                    .map(|b| BeamImportanceEntry {
                        region: b.region,
                        direction: b.direction,
                        importance: if b.sum_power > 0.0 {
                            b.sum_delivered / b.sum_power
                        } else {
                            0.0
                        },
                        total_power: b.sum_power,
                    })
                    .collect()
            })
            .collect();

        let launch_imp = (total_launch_power > 0.0).then_some(total_eyebox_delivered / total_launch_power);
        Ok(BeamAdjointImportance::from_slots(slots, launch_imp))
    }

    /// Traces a single plane-wave field launch using the M1b arrangement
    /// transfer worklist (`MergePolicy::Signature`, `MergePolicy::Geometry`,
    /// or `MergePolicy::Auto`).
    fn trace_field_merged(&self, launch: &BeamLaunch) -> Result<BeamResult> {
        let cfg = self.config;
        let policy = cfg.merge;
        let track_sig = policy.tracks_signature();
        let is_auto = policy.is_auto();
        let abs_cutoff = cfg.energy_cutoff * launch.power;
        let loss = self.bulk_loss(launch.wavelength_nm)?;

        let launch_pol = if cfg.polarized {
            match launch.polarization {
                Some(pol) => Some(pol),
                None => {
                    return Err(Error::InvalidParameter(
                        "polarized beam trace requires BeamLaunch::polarization to be set".into(),
                    ));
                }
            }
        } else {
            None
        };

        let mut out = BeamResult {
            input: launch.power,
            ..BeamResult::default()
        };

        if launch.power < abs_cutoff || cfg.max_interactions == 0 {
            out.cutoff += launch.power;
            out.beams_culled += 1;
            return Ok(out);
        }

        let mut media = MediumTable::default();
        let mut worklist = MergeWorklist::new(is_auto);
        let mut branches: Vec<Branch> = Vec::with_capacity(8);

        // 1. Propagate the initial launch polygon from the launch plane.
        out.beams_traced += 1;
        let launch_prop = propagate_beam(
            self.scene,
            &self.planes,
            &launch.polygon,
            &launch.holes,
            launch.direction,
            None,
        );
        if launch_prop.escaped_fraction > 0.0 {
            out.escaped += launch.power * launch_prop.escaped_fraction;
        }
        if launch_prop.edge_fraction > 0.0 {
            out.edge += launch.power * launch_prop.edge_fraction;
        }
        if launch_prop.pieces.len() > 1 {
            out.beams_split += launch_prop.pieces.len() - 1;
        }

        let launch_run = loss
            .as_ref()
            .and_then(|loss| self.run(loss, None, &launch.polygon, [0.0; 2], launch.direction));
        let launch_dir_class = DirectionClass::launch();
        let launch_canon = cross_section_basis(&launch.direction);
        let launch_field_pow = match launch_pol {
            Some(LaunchPolarization::Field(ref f)) => field_power(f),
            _ => 0.0,
        };

        for hit in launch_prop.pieces {
            let piece_power = launch.power * hit.area_fraction;
            if piece_power <= 0.0 {
                continue;
            }
            if out.interactions >= cfg.max_interactions {
                out.cutoff += piece_power;
                out.beams_culled += 1;
                continue;
            }
            let piece_stokes_canon = if let Some(pol) = launch_pol {
                let surface = &self.scene.surfaces()[hit.surface_id].surface;
                let local_dir = surface.frame.to_local_direction(launch.direction).normalize();
                let front_face = local_dir.z > 0.0;
                let local_normal = if front_face {
                    Vec3::new(0.0, 0.0, -1.0)
                } else {
                    Vec3::new(0.0, 0.0, 1.0)
                };
                let global_normal = surface.frame.to_global_direction(local_normal).normalize();
                let basis_in = taffeta_core::polarization::sp_basis_of_unit(&launch.direction, &global_normal);
                let stokes_in = match pol {
                    LaunchPolarization::Jones(jones) => scale_stokes(jones.stokes(), piece_power),
                    LaunchPolarization::Field(field) => {
                        let raw = Stokes::from_field(&field, &basis_in.0, &basis_in.1);
                        if launch_field_pow > 0.0 {
                            scale_stokes(raw, piece_power / launch_field_pow)
                        } else {
                            Stokes::default()
                        }
                    }
                };
                let rot = basis_rotation_2x2(basis_in, launch_canon);
                Some(transform_stokes(rot, stokes_in))
            } else {
                None
            };

            let hit_af = if track_sig { hit.area_fraction } else { 0.0 };
            self.process_merged_hit(
                hit,
                launch_run.as_ref(),
                launch.direction,
                launch_canon,
                &launch_dir_class,
                launch.wavelength_nm,
                piece_power,
                piece_stokes_canon,
                hit_af,
                if track_sig { Some(&[]) } else { None },
                0,
                0,
                abs_cutoff,
                &mut media,
                &mut branches,
                &mut worklist,
                &mut out,
            )?;
        }

        // 2. Pop the highest-power pending arrangement until all pending power
        //    falls below the cutoff (or max_interactions is reached).
        while let Some(key_id) = worklist.pop_largest_valid() {
            let pending_power = worklist.entries[key_id].arrangement.total_power;
            if pending_power < abs_cutoff || out.interactions >= cfg.max_interactions {
                // Cutoff applies to the whole popped arrangement; because the
                // heap is max-ordered by power, every remaining pending
                // arrangement is also below cutoff.
                out.cutoff += pending_power;
                out.beams_culled += 1;
                worklist.entries[key_id].arrangement.take();
                worklist.drain_remaining(&mut out);
                break;
            }

            if is_auto && worklist.entries[key_id].arrangement.len() > 1 {
                let t_ov = std::time::Instant::now();
                let stats = worklist.entries[key_id]
                    .arrangement
                    .auto_merge(track_sig, cfg.union_equal_density);
                #[allow(clippy::cast_possible_truncation)]
                {
                    out.overlay_ns += t_ov.elapsed().as_nanos() as u64;
                }
                out.exact_coincidence_merges += stats.exact_coincidence_merges;
                out.overlays_accepted += stats.overlays_accepted;
                out.overlays_rejected += stats.overlays_rejected;
                out.union_pieces_saved += stats.union_pieces_saved;
                if stats.dropped_power > 0.0 {
                    out.cutoff += stats.dropped_power;
                }
            } else if !is_auto && cfg.union_equal_density && worklist.entries[key_id].arrangement.len() > 1 {
                let t_u = std::time::Instant::now();
                let saved = worklist.entries[key_id].arrangement.union_equal_density(track_sig);
                #[allow(clippy::cast_possible_truncation)]
                {
                    out.union_ns += t_u.elapsed().as_nanos() as u64;
                }
                out.union_pieces_saved += saved;
            }

            if cfg.piece_cutoff && abs_cutoff > 0.0 {
                let (culled_p, culled_n) = worklist.entries[key_id].arrangement.cull_small_pieces(abs_cutoff);
                if culled_n > 0 {
                    out.cutoff += culled_p;
                    out.beams_culled += culled_n;
                }
            }

            let (pieces, _popped_power) = worklist.entries[key_id].arrangement.take();
            if pieces.is_empty() {
                continue;
            }

            let from_id = worklist.entries[key_id].key.surface;
            let direction = worklist.entries[key_id].direction;
            let dir_class = worklist.entries[key_id].key.direction_class.clone();
            let sig_exps = worklist.entries[key_id].key.signature_exponents.clone();
            let depth = worklist.entries[key_id].min_depth;
            let tir_count = worklist.entries[key_id].min_tir_count;

            out.arrangements_popped += 1;
            out.merged_pieces_popped += pieces.len();
            out.beams_traced += pieces.len();
            let d_idx = depth as usize;
            if out.pieces_by_depth.len() <= d_idx {
                out.pieces_by_depth.resize(d_idx + 1, 0);
            }
            out.pieces_by_depth[d_idx] += pieces.len();

            if depth > cfg.max_depth {
                let culled_p: f64 = pieces.iter().map(ArrPiece::power).sum();
                out.cutoff += culled_p;
                out.beams_culled += 1;
                continue;
            }

            let in_canon = cross_section_basis(&direction);
            // All pieces of an arrangement have the slope of its key.
            let slope = pieces[0].slope;
            let run = loss
                .as_ref()
                .and_then(|loss| self.run(loss, Some(from_id), &[], slope, direction));

            if let Some(fast) = &self.slab_fast {
                let t_vis = std::time::Instant::now();
                let mut props: Vec<Option<crate::beam::visibility::Propagation>> = Vec::with_capacity(pieces.len());
                let mut need_general = false;
                for p in &pieces {
                    let prop = fast.try_propagate_local(&self.planes, &p.poly, direction, from_id);
                    if prop.is_none() {
                        need_general = true;
                    }
                    props.push(prop);
                }
                if need_general {
                    if let Some((vis, uvs)) =
                        ArrangementVisibility::prepare(self.scene, &self.planes, from_id, direction, &pieces)
                    {
                        for (slot, uv_opt) in props.iter_mut().zip(uvs) {
                            if slot.is_none() {
                                *slot = Some(match uv_opt {
                                    Some(uv) => vis.propagate_uv(&uv),
                                    None => crate::beam::visibility::Propagation {
                                        pieces: Vec::new(),
                                        escaped_fraction: 1.0,
                                        edge_fraction: 0.0,
                                    },
                                });
                            }
                        }
                    } else {
                        for slot in &mut props {
                            if slot.is_none() {
                                *slot = Some(crate::beam::visibility::Propagation {
                                    pieces: Vec::new(),
                                    escaped_fraction: 1.0,
                                    edge_fraction: 0.0,
                                });
                            }
                        }
                    }
                }
                #[allow(clippy::cast_possible_truncation)]
                {
                    out.visibility_ns += t_vis.elapsed().as_nanos() as u64;
                }

                let t_hits = std::time::Instant::now();
                for (piece, prop_opt) in pieces.into_iter().zip(props) {
                    let piece_total_power = piece.power();
                    let Some(mut prop) = prop_opt else {
                        out.escaped += piece_total_power;
                        continue;
                    };
                    if let Some(run) = &run {
                        run.share_out(self.scene, &self.planes, slope, || Some(piece.poly.clone()), &mut prop);
                    }
                    if prop.escaped_fraction > 0.0 {
                        out.escaped += piece_total_power * prop.escaped_fraction;
                    }
                    if prop.edge_fraction > 0.0 {
                        out.edge += piece_total_power * prop.edge_fraction;
                    }
                    if prop.pieces.len() > 1 {
                        out.beams_split += prop.pieces.len() - 1;
                    }
                    for hit in prop.pieces {
                        let hit_power = piece_total_power * hit.area_fraction;
                        if hit_power <= 0.0 {
                            continue;
                        }
                        if out.interactions >= cfg.max_interactions {
                            out.cutoff += hit_power;
                            out.beams_culled += 1;
                            continue;
                        }
                        let hit_stokes = piece
                            .stokes_density
                            .map(|sd| scale_stokes(sd, piece.measure * hit.area_fraction));
                        let hit_af = if track_sig {
                            piece.area_factor_density * piece.measure * hit.area_fraction
                        } else {
                            0.0
                        };
                        self.process_merged_hit(
                            hit,
                            run.as_ref(),
                            direction,
                            in_canon,
                            &dir_class,
                            launch.wavelength_nm,
                            hit_power,
                            hit_stokes,
                            hit_af,
                            sig_exps.as_ref().map(|exps| exps.as_slice()),
                            depth,
                            tir_count,
                            abs_cutoff,
                            &mut media,
                            &mut branches,
                            &mut worklist,
                            &mut out,
                        )?;
                    }
                }
                #[allow(clippy::cast_possible_truncation)]
                {
                    out.interact_ns += t_hits.elapsed().as_nanos() as u64;
                }
            } else {
                // General 3-D visibility directly without an intermediate `Vec<Option<Propagation>>`.
                let t_vis = std::time::Instant::now();
                let prepared = ArrangementVisibility::prepare(self.scene, &self.planes, from_id, direction, &pieces);
                let Some((vis, uvs)) = prepared else {
                    for piece in pieces {
                        out.escaped += piece.power();
                    }
                    continue;
                };
                #[allow(clippy::cast_possible_truncation)]
                {
                    out.visibility_ns += t_vis.elapsed().as_nanos() as u64;
                }

                for (piece, uv_opt) in pieces.into_iter().zip(uvs) {
                    let piece_total_power = piece.power();
                    let Some(uv) = uv_opt else {
                        out.escaped += piece_total_power;
                        continue;
                    };
                    let t_v = std::time::Instant::now();
                    let mut prop = vis.propagate_uv(&uv);
                    #[allow(clippy::cast_possible_truncation)]
                    {
                        out.visibility_ns += t_v.elapsed().as_nanos() as u64;
                    }
                    if let Some(run) = &run {
                        run.share_out(self.scene, &self.planes, slope, || Some(piece.poly.clone()), &mut prop);
                    }
                    if prop.escaped_fraction > 0.0 {
                        out.escaped += piece_total_power * prop.escaped_fraction;
                    }
                    if prop.edge_fraction > 0.0 {
                        out.edge += piece_total_power * prop.edge_fraction;
                    }
                    if prop.pieces.len() > 1 {
                        out.beams_split += prop.pieces.len() - 1;
                    }
                    let t_h = std::time::Instant::now();
                    for hit in prop.pieces {
                        let hit_power = piece_total_power * hit.area_fraction;
                        if hit_power <= 0.0 {
                            continue;
                        }
                        if out.interactions >= cfg.max_interactions {
                            out.cutoff += hit_power;
                            out.beams_culled += 1;
                            continue;
                        }
                        let hit_stokes = piece
                            .stokes_density
                            .map(|sd| scale_stokes(sd, piece.measure * hit.area_fraction));
                        let hit_af = if track_sig {
                            piece.area_factor_density * piece.measure * hit.area_fraction
                        } else {
                            0.0
                        };
                        self.process_merged_hit(
                            hit,
                            run.as_ref(),
                            direction,
                            in_canon,
                            &dir_class,
                            launch.wavelength_nm,
                            hit_power,
                            hit_stokes,
                            hit_af,
                            sig_exps.as_ref().map(|exps| exps.as_slice()),
                            depth,
                            tir_count,
                            abs_cutoff,
                            &mut media,
                            &mut branches,
                            &mut worklist,
                            &mut out,
                        )?;
                    }
                    #[allow(clippy::cast_possible_truncation)]
                    {
                        out.interact_ns += t_h.elapsed().as_nanos() as u64;
                    }
                }
            }
        }

        Ok(out)
    }

    #[allow(clippy::too_many_arguments)]
    fn process_merged_hit(
        &self,
        hit: crate::beam::visibility::HitPiece,
        run: Option<&Run<'_>>,
        in_dir: Vec3,
        in_canon: (Vec3, Vec3),
        in_dir_class: &DirectionClass,
        wavelength_nm: f64,
        mut piece_power: f64,
        mut piece_stokes_canon: Option<Stokes>,
        mut piece_area_factor: f64,
        in_sig_exps: Option<&[(SignatureEvent, u32)]>,
        depth: u32,
        tir_count: u32,
        abs_cutoff: f64,
        media: &mut MediumTable,
        branches: &mut Vec<Branch>,
        worklist: &mut MergeWorklist,
        out: &mut BeamResult,
    ) -> Result<()> {
        let cfg = self.config;
        let id = hit.surface_id;
        let scene_surface = &self.scene.surfaces()[id];
        let surface = &scene_surface.surface;

        let Some([px, py]) = hit.local_poly.interior_point() else {
            out.escaped += piece_power;
            return Ok(());
        };
        let mut slope = [0.0; 2];
        if let Some(run) = run {
            let arrival = run.arrive(self.scene, &hit);
            let left = piece_power * arrival.kept;
            out.absorbed += piece_power - left;
            piece_power = left;
            piece_stokes_canon = piece_stokes_canon.map(|stokes| scale_stokes(stokes, arrival.kept));
            piece_area_factor *= arrival.kept;
            slope = arrival.slope;
            if piece_power <= 0.0 {
                return Ok(());
            }
        }
        let local_dir = surface.frame.to_local_direction(in_dir).normalize();
        let front_face = local_dir.z > 0.0;
        let local_normal = if front_face {
            Vec3::new(0.0, 0.0, -1.0)
        } else {
            Vec3::new(0.0, 0.0, 1.0)
        };
        let local_hit = Hit {
            t: 0.0,
            point: Vec3::new(px, py, 0.0),
            normal: local_normal,
            front_face,
        };
        let (n1, n2) = scene_surface.media(front_face, wavelength_nm);
        check_indices(n1, n2)?;
        let in_med = media.intern(n1);
        let out_med = media.intern(n2);

        let coating = surface.interaction.coating().or(surface.coating.as_deref());
        let mut ctx = Context::new(local_dir, &local_hit, n1, n2, wavelength_nm, coating);
        if cfg.polarized {
            ctx = ctx.with_amplitudes();
        }

        branches.clear();
        surface.interaction.interact(&ctx, branches);
        out.interactions += 1;
        out.max_depth = out.max_depth.max(depth + 1);

        let hit_area = hit.local_poly.area();
        if hit_area <= MIN_AREA {
            out.escaped += piece_power;
            return Ok(());
        }
        let hit_measure = measure_from_origin(&hit.local_poly, slope);
        if !hit_measure.is_normal() {
            out.cutoff += piece_power;
            out.beams_culled += 1;
            return Ok(());
        }
        let inv_hit_area = 1.0 / hit_measure;

        if branches.len() > 1 {
            out.beams_split += branches.len() - 1;
        }

        if cfg.polarized {
            let global_normal = surface.frame.to_global_direction(local_normal).normalize();
            let basis_in = taffeta_core::polarization::sp_basis_of_unit(&in_dir, &global_normal);
            let kind = surface.interaction.kind_at(&local_hit.point);
            let stokes_in_canon = piece_stokes_canon.unwrap_or_default();
            let mut carried = 0.0;

            for (branch_idx, branch) in branches.iter().enumerate() {
                let out_dir = surface.frame.to_global_direction(branch.direction).normalize();
                let amplitudes = branch_amplitudes(&ctx, branch, kind);
                let pair_in = taffeta_core::polarization::turning_pair(&basis_in, &out_dir);
                let p_leave = taffeta_core::polarization::p_out_of_unit(&pair_in.0, &out_dir, amplitudes.side);
                let out_canon = cross_section_basis(&out_dir);
                let j = branch_jones_2x2(in_canon, pair_in, p_leave, amplitudes.s, amplitudes.p, out_canon);
                let child_stokes = transform_stokes(j, stokes_in_canon);
                let child_power = child_stokes.s0;
                carried += child_power;

                if child_power <= 0.0 {
                    continue;
                }
                if (cfg.piece_cutoff && child_power < abs_cutoff) || depth + 1 > cfg.max_depth {
                    out.cutoff += child_power;
                    out.beams_culled += 1;
                    continue;
                }

                let eff_kind = effective_branch_kind(surface, hit.region_index, branch_idx, branch, &ctx);
                let event = EventKey {
                    surface: id,
                    region: hit.region_index,
                    kind: eff_kind,
                };
                let child_dir_class =
                    in_dir_class.after_branch(&self.normals, id, hit.region_index, eff_kind, in_med, out_med);
                let outgoing_side = branch.direction.z > 0.0;
                let event = SignatureEvent { event, scalar: None };
                let child_sig_exps = in_sig_exps.map(|exps| Rc::new(insert_exponent(exps, event)));
                let key = MergeKey {
                    surface: id,
                    outgoing_side,
                    direction_class: child_dir_class,
                    signature_exponents: child_sig_exps,
                    slope: slope_bins(slope),
                };
                let child_stokes_density = scale_stokes(child_stokes, inv_hit_area);
                let is_tir = branch.kind == BranchKind::TotalInternalReflection;
                if let Some(arr_piece) = ArrPiece::new(
                    hit.local_poly.clone(),
                    slope,
                    child_power * inv_hit_area,
                    Some(child_stokes_density),
                    piece_area_factor * inv_hit_area,
                ) {
                    worklist.deposit(key, out_dir, arr_piece, depth + 1, tir_count + u32::from(is_tir), out);
                } else {
                    out.cutoff += child_power;
                }
            }

            let removed = (piece_power - carried).max(0.0);
            if removed > 0.0 {
                match scene_surface.role {
                    SurfaceRole::Detector => {
                        let rot_det = basis_rotation_2x2(in_canon, basis_in);
                        let mut det_stokes = transform_stokes(rot_det, stokes_in_canon);
                        if piece_power > 0.0 && (removed - piece_power).abs() > 1e-15 * piece_power {
                            det_stokes = scale_stokes(det_stokes, removed / piece_power);
                        }
                        let signature = PathSignature::from_queries(in_sig_exps, piece_area_factor);
                        out.delivered += removed;
                        out.detector_beams.push(DetectorBeam {
                            surface: id,
                            polygon: hit.local_poly.outer,
                            holes: hit.local_poly.holes,
                            power: removed,
                            slope,
                            field: None,
                            stokes: Some(det_stokes),
                            signature,
                            depth,
                            tir_count,
                        });
                    }
                    SurfaceRole::Optical => out.absorbed += removed,
                    SurfaceRole::Edge => out.edge += removed,
                }
            }
        } else {
            let mut carried = 0.0;
            for (branch_idx, branch) in branches.iter().enumerate() {
                let eff_kind = effective_branch_kind(surface, hit.region_index, branch_idx, branch, &ctx);
                let event = EventKey {
                    surface: id,
                    region: hit.region_index,
                    kind: eff_kind,
                };
                out.record_observed_weight(event, branch.weight);
                let child_power = piece_power * branch.weight;
                carried += child_power;
                if child_power <= 0.0 {
                    continue;
                }
                if (cfg.piece_cutoff && child_power < abs_cutoff) || depth + 1 > cfg.max_depth {
                    out.cutoff += child_power;
                    out.beams_culled += 1;
                    continue;
                }
                let out_dir = surface.frame.to_global_direction(branch.direction).normalize();
                let child_dir_class =
                    in_dir_class.after_branch(&self.normals, id, hit.region_index, eff_kind, in_med, out_med);
                let outgoing_side = branch.direction.z > 0.0;
                let child_sig_exps = in_sig_exps.map(|exps| {
                    Rc::new(insert_exponent(
                        exps,
                        SignatureEvent::scalar(event, &ctx, branch.weight),
                    ))
                });
                let key = MergeKey {
                    surface: id,
                    outgoing_side,
                    direction_class: child_dir_class,
                    signature_exponents: child_sig_exps,
                    slope: slope_bins(slope),
                };
                let is_tir = branch.kind == BranchKind::TotalInternalReflection;
                if let Some(arr_piece) = ArrPiece::new(
                    hit.local_poly.clone(),
                    slope,
                    child_power * inv_hit_area,
                    None,
                    piece_area_factor * inv_hit_area,
                ) {
                    worklist.deposit(key, out_dir, arr_piece, depth + 1, tir_count + u32::from(is_tir), out);
                } else {
                    out.cutoff += child_power;
                }
            }

            let removed = (piece_power - carried).max(0.0);
            if removed > 0.0 {
                match scene_surface.role {
                    SurfaceRole::Detector => {
                        let signature = PathSignature::from_queries(in_sig_exps, piece_area_factor);
                        out.delivered += removed;
                        out.detector_beams.push(DetectorBeam {
                            surface: id,
                            polygon: hit.local_poly.outer,
                            holes: hit.local_poly.holes,
                            power: removed,
                            slope,
                            field: None,
                            stokes: None,
                            signature,
                            depth,
                            tir_count,
                        });
                    }
                    SurfaceRole::Optical => out.absorbed += removed,
                    SurfaceRole::Edge => out.edge += removed,
                }
            }
        }

        Ok(())
    }
}

/// Extends a sorted query exponent vector for a child beam.
fn insert_exponent(exps: &[(SignatureEvent, u32)], event: SignatureEvent) -> Vec<(SignatureEvent, u32)> {
    let mut next = Vec::with_capacity(exps.len() + 1);
    next.extend_from_slice(exps);
    increment_exponent(&mut next, event, SignatureEvent::cmp_key, 1);
    next
}

fn increment_exponent<K>(exps: &mut Vec<(K, u32)>, event: K, cmp: impl Fn(&K, &K) -> Ordering, count: u32) {
    match exps.binary_search_by(|(key, _)| cmp(key, &event)) {
        Ok(idx) => exps[idx].1 += count,
        Err(idx) => exps.insert(idx, (event, count)),
    }
}

/// Returns the [`Diffractive`] interaction active at `(surface, region_index)`,
/// if any.
fn diffractive_at(surface: &Surface, region_index: Option<usize>) -> Option<&Diffractive> {
    match region_index {
        Some(idx) => surface.interaction.regions().get(idx)?.1.diffractive(),
        None => surface.interaction.diffractive(),
    }
}

/// Recovers the true diffraction order of a [`BranchKind::TotalInternalReflection`]
/// branch emitted by a [`Diffractive`] grating (such as a 2-D fold grating whose
/// non-zero order is evanescent in air and reflects into the slab).
fn effective_branch_kind(
    surface: &Surface,
    region_index: Option<usize>,
    branch_idx: usize,
    branch: &Branch,
    ctx: &Context<'_>,
) -> BranchKind {
    if branch.kind != BranchKind::TotalInternalReflection {
        return branch.kind;
    }
    let Some(diff) = diffractive_at(surface, region_index) else {
        return branch.kind;
    };
    if diff.guided_order0 && branch_idx == 0 {
        return BranchKind::TotalInternalReflection;
    }
    let n = ctx.hit.normal;
    let specular = ctx.direction - n * (2.0 * ctx.direction.dot(&n));
    if (branch.direction - specular).norm() <= 1e-12 {
        return BranchKind::TotalInternalReflection;
    }
    let p = ctx.hit.point;
    let base_grad = diff.phase.phase_gradient(p.x, p.y, ctx.wavelength_nm);
    let mut best_order = None;
    let mut best_err = f64::INFINITY;
    for order in core::iter::once(diff.design_order).chain(diff.orders.iter().copied()) {
        if order == 0 {
            continue;
        }
        let grad = base_grad * f64::from(order);
        if let Some(dir) = taffeta_core::snell::diffract(
            &ctx.direction,
            &ctx.hit.normal,
            ctx.n1.re,
            ctx.n1.re,
            ctx.wavelength_nm,
            &grad,
            Side::Reflect,
        ) {
            let err = (dir - branch.direction).norm();
            if err < best_err {
                best_err = err;
                best_order = Some(order);
            }
        }
    }
    if let Some(order) = best_order
        && best_err <= 1e-9
    {
        BranchKind::Diffracted {
            order,
            side: Side::Reflect,
        }
    } else {
        BranchKind::TotalInternalReflection
    }
}

#[derive(Debug)]
struct PendingEntry {
    key: MergeKey,
    direction: Vec3,
    arrangement: Arrangement,
    min_depth: u32,
    min_tir_count: u32,
    generation: u64,
}

#[derive(Debug, Clone, Copy)]
struct HeapItem {
    power: f64,
    key_id: usize,
    generation: u64,
}

impl PartialEq for HeapItem {
    fn eq(&self, other: &Self) -> bool {
        self.power.to_bits() == other.power.to_bits()
            && self.key_id == other.key_id
            && self.generation == other.generation
    }
}

impl Eq for HeapItem {}

impl PartialOrd for HeapItem {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for HeapItem {
    fn cmp(&self, other: &Self) -> Ordering {
        self.power
            .total_cmp(&other.power)
            .then_with(|| other.key_id.cmp(&self.key_id))
            .then_with(|| self.generation.cmp(&other.generation))
    }
}

const WORKLIST_HASH_THRESHOLD: usize = 16;

#[derive(Debug, Default)]
struct MergeWorklist {
    is_auto: bool,
    /// Lazily populated once `entries.len() >= WORKLIST_HASH_THRESHOLD` so small
    /// scenes avoid `HashMap` allocation and hashing overhead.
    index: HashMap<MergeKey, usize>,
    entries: Vec<PendingEntry>,
    heap: BinaryHeap<HeapItem>,
}

impl MergeWorklist {
    fn new(is_auto: bool) -> Self {
        Self {
            is_auto,
            ..Self::default()
        }
    }

    fn deposit(
        &mut self,
        key: MergeKey,
        direction: Vec3,
        piece: ArrPiece,
        depth: u32,
        tir_count: u32,
        out: &mut BeamResult,
    ) {
        let existing = if self.index.is_empty() {
            self.entries.iter().position(|e| e.key == key)
        } else {
            self.index.get(&key).copied()
        };

        let key_id = if let Some(id) = existing {
            let entry = &mut self.entries[id];
            let mismatch = (entry.direction - direction).norm();
            if mismatch > 1e-12 {
                // At an edge that two faces share, rounding can leave a sliver on
                // the wrong side. It then crosses a face twice, and the discrete
                // key, which only knows the media, cannot tell. Such a sliver must
                // not lend its direction to a real beam, nor take one.
                if piece.is_rounding_sliver() {
                    out.cutoff += piece.power();
                    return;
                }
                let only_slivers = entry.arrangement.pieces.iter().all(ArrPiece::is_rounding_sliver);
                debug_assert!(
                    only_slivers,
                    "beams with equal discrete MergeKey disagree in direction: {:?} vs {direction:?} (diff {mismatch:.3e})",
                    entry.direction,
                );
                if only_slivers {
                    out.cutoff += entry.arrangement.take().1;
                    entry.direction = direction;
                }
            }
            id
        } else {
            let id = self.entries.len();
            if !self.index.is_empty() {
                self.index.insert(key.clone(), id);
            }
            self.entries.push(PendingEntry {
                key,
                direction,
                arrangement: Arrangement::default(),
                min_depth: depth,
                min_tir_count: tir_count,
                generation: 0,
            });
            if self.index.is_empty() && self.entries.len() >= WORKLIST_HASH_THRESHOLD {
                self.index.reserve(self.entries.len() * 2);
                for (i, e) in self.entries.iter().enumerate() {
                    self.index.insert(e.key.clone(), i);
                }
            }
            id
        };

        let entry = &mut self.entries[key_id];
        if entry.arrangement.is_empty() {
            entry.min_depth = depth;
            entry.min_tir_count = tir_count;
        } else {
            entry.min_depth = entry.min_depth.min(depth);
            entry.min_tir_count = entry.min_tir_count.min(tir_count);
        }

        let dropped = if self.is_auto {
            entry.arrangement.deposit_raw(piece)
        } else {
            let t_ov = std::time::Instant::now();
            let d = entry.arrangement.deposit(piece);
            #[allow(clippy::cast_possible_truncation)]
            {
                out.overlay_ns += t_ov.elapsed().as_nanos() as u64;
            }
            d
        };
        if dropped > 0.0 {
            out.cutoff += dropped;
        }
        out.peak_pending_arrangement = out.peak_pending_arrangement.max(entry.arrangement.len());
        entry.generation += 1;
        if !entry.arrangement.is_empty() {
            self.heap.push(HeapItem {
                power: entry.arrangement.total_power,
                key_id,
                generation: entry.generation,
            });
        }
    }

    fn pop_largest_valid(&mut self) -> Option<usize> {
        while let Some(item) = self.heap.pop() {
            let entry = &self.entries[item.key_id];
            if entry.generation == item.generation && !entry.arrangement.is_empty() {
                return Some(item.key_id);
            }
        }
        None
    }

    fn drain_remaining(&mut self, out: &mut BeamResult) {
        self.heap.clear();
        for entry in &mut self.entries {
            if !entry.arrangement.is_empty() {
                let (_, p) = entry.arrangement.take();
                out.cutoff += p;
                out.beams_culled += 1;
            }
        }
    }
}

/// `|E|²` of a complex 3-vector field.
#[inline]
fn field_power(field: &ComplexField) -> f64 {
    field.iter().map(|z| z.norm_sqr()).sum()
}

/// Checks that both complex refractive indices are finite.
fn check_indices(n1: Index, n2: Index) -> Result<()> {
    for (name, index) in [("n1", n1), ("n2", n2)] {
        if !(index.re.is_finite() && index.im.is_finite()) {
            return Err(taffeta_core::Error::InvalidParameter(format!(
                "{name} is not a finite index: {index}; the material has no value here"
            ))
            .into());
        }
    }
    Ok(())
}

/// Recovers the `(x0, x1, y0, y1)` spatial extent of a [`PupilGrid`](crate::PupilGrid).
///
/// For a regular cell-centre grid produced by
/// [`PupilGrid::square`](crate::PupilGrid::square) with `nx >= 2` and
/// `ny >= 2`, adds half a cell spacing on each side so the extent matches the
/// exact rectangular aperture `[-half_w, half_w] × [-half_h, half_h]`.
fn pupil_extent(points: &[taffeta_core::Vec2]) -> Result<(f64, f64, f64, f64)> {
    if points.len() < 2 {
        return Err(Error::InvalidParameter(
            "pupil grid must span a non-zero area to build a beam launch".into(),
        ));
    }
    let mut xs: Vec<f64> = points.iter().map(|p| p.x).collect();
    let mut ys: Vec<f64> = points.iter().map(|p| p.y).collect();
    xs.sort_by(f64::total_cmp);
    ys.sort_by(f64::total_cmp);
    let min_x = xs[0];
    let max_x = xs[xs.len() - 1];
    let min_y = ys[0];
    let max_y = ys[ys.len() - 1];
    if !(max_x > min_x && max_y > min_y) {
        return Err(Error::InvalidParameter(
            "pupil grid must have positive extent in both x and y".into(),
        ));
    }
    xs.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);
    ys.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);
    if xs.len() >= 2 && ys.len() >= 2 && xs.len() * ys.len() == points.len() {
        let uniform = |vals: &[f64]| -> Option<f64> {
            #[allow(clippy::cast_precision_loss)]
            let step = (vals[vals.len() - 1] - vals[0]) / (vals.len() - 1) as f64;
            let ok = vals
                .windows(2)
                .all(|w| ((w[1] - w[0]) - step).abs() <= 1e-9 * step.max(1.0));
            ok.then_some(step)
        };
        if let (Some(dx), Some(dy)) = (uniform(&xs), uniform(&ys)) {
            return Ok((min_x - 0.5 * dx, max_x + 0.5 * dx, min_y - 0.5 * dy, max_y + 0.5 * dy));
        }
    }
    Ok((min_x, max_x, min_y, max_y))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;
    use taffeta_core::geometry::Conic;
    use taffeta_core::interaction::{Absorbing, Refractive};
    use taffeta_core::material::Constant;
    use taffeta_core::{Aperture, Frame, Material, Surface};

    use crate::beam::aperture::aperture_to_poly;
    use crate::beam::eyebox::{cell_map, pupil_power, pupil_sweep};
    use crate::grating::{GuidedGrating, Regional};
    use crate::scene::SceneSurface;
    use taffeta_core::phase::LinearGrating;

    fn air() -> Arc<dyn Material> {
        Arc::new(Constant::real("air", 1.0))
    }

    #[test]
    fn a_rounding_sliver_neither_gives_nor_takes_a_direction() -> Result<()> {
        // Seen on Linux and macOS: a 3.6e-14 mm sliver beyond the edge of an entry
        // face refracted into it a second time and met the real beam's key.
        let real_dir = Vec3::new(0.8, 0.0, 0.6);
        let sliver_dir = Vec3::new(0.812_574_643_353_093_6, 0.0, 0.582_857_142_857_143_7);
        let key = || MergeKey {
            surface: 10,
            outgoing_side: true,
            direction_class: DirectionClass::launch(),
            signature_exponents: None,
            slope: [0; 2],
        };
        let piece = |width: f64, power: f64| {
            let poly = aperture_to_poly(&Aperture::rectangular(width / 2.0, 1.0))
                .ok_or_else(|| Error::InvalidParameter("rectangle".into()))?;
            let density = power / poly.area();
            ArrPiece::new(poly, [0.0; 2], density, None, 0.0)
                .ok_or_else(|| Error::InvalidParameter("empty piece".into()))
        };
        let (width, tiny) = (3.6e-14, 1e-28);

        for is_auto in [true, false] {
            for sliver_first in [true, false] {
                let mut worklist = MergeWorklist::new(is_auto);
                let mut out = BeamResult::default();
                let mut order = [(real_dir, piece(0.5, 0.25)?), (sliver_dir, piece(width, tiny)?)];
                if sliver_first {
                    order.reverse();
                }
                for (direction, p) in order {
                    worklist.deposit(key(), direction, p, 1, 0, &mut out);
                }
                let id = worklist
                    .pop_largest_valid()
                    .ok_or_else(|| Error::InvalidParameter("nothing pending".into()))?;
                let entry = &worklist.entries[id];
                assert_eq!(entry.direction, real_dir, "auto {is_auto}, sliver first {sliver_first}");
                assert_eq!(entry.arrangement.len(), 1);
                assert!((entry.arrangement.total_power - 0.25).abs() < 1e-15);
                assert!((out.cutoff - tiny).abs() < 1e-12 * tiny, "the sliver's power is booked");
                assert!(worklist.pop_largest_valid().is_none_or(|next| next == id));
            }
        }
        Ok(())
    }

    fn rect_detector_beam(x0: f64, x1: f64, y0: f64, y1: f64, power: f64) -> DetectorBeam {
        DetectorBeam {
            surface: 0,
            polygon: vec![[x0, y0], [x1, y0], [x1, y1], [x0, y1]],
            holes: Vec::new(),
            power,
            slope: [0.0; 2],
            field: None,
            stokes: None,
            signature: PathSignature::new(),
            depth: 1,
            tir_count: 0,
        }
    }

    #[test]
    fn rejects_curved_surface_by_name() -> Result<()> {
        let mut scene = Scene::new();
        let flat = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 1.0))?);
        scene.push(SceneSurface::new(flat, air(), air()).named("flat_face"));
        let curved = Surface::new(Arc::new(Conic::sphere(25.0)?), Arc::new(Refractive::default()))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 5.0))?);
        scene.push(SceneSurface::new(curved, air(), air()).named("curved_lens"));

        let cfg = BeamConfig::default();
        let Err(err) = BeamTracer::new(&scene, &cfg) else {
            return Err(Error::InvalidParameter("curved surface must be rejected".into()));
        };
        let msg = err.to_string();
        assert!(msg.contains("curved_lens"), "error should name curved surface: {msg}");
        Ok(())
    }

    #[test]
    fn circle_polygon_intersection_matches_analytic_cases() {
        let r = 2.0_f64;
        // 1. Square fully inside disc: [-1, 1] x [-1, 1] inside r = 2 -> area = 4.
        let inside = rect_detector_beam(-1.0, 1.0, -1.0, 1.0, 1.0);
        assert!((pupil_power(&[inside], (0.0, 0.0), r) - 1.0).abs() < 1e-12);

        // 2. Square fully outside disc: [5, 7] x [5, 7] -> power = 0.
        let outside = rect_detector_beam(5.0, 7.0, 5.0, 7.0, 1.0);
        assert!(pupil_power(&[outside], (0.0, 0.0), r).abs() < 1e-12);

        // 3. Disc fully inside square [-10, 10] x [-10, 10] -> fraction = pi r^2 / 400.
        let big = rect_detector_beam(-10.0, 10.0, -10.0, 10.0, 400.0);
        let expected = core::f64::consts::PI * r * r;
        assert!((pupil_power(&[big], (0.0, 0.0), r) - expected).abs() < 1e-12);

        // 4. Half-plane cut through disc centre: [0, 10] x [-10, 10] -> half disc area.
        let half = rect_detector_beam(0.0, 10.0, -10.0, 10.0, 200.0);
        let expected_half = 0.5 * core::f64::consts::PI * r * r;
        assert!((pupil_power(&[half], (0.0, 0.0), r) - expected_half).abs() < 1e-12);

        // 5. Inscribed regular n-gon inside circle of radius r -> exact n-gon area.
        let n = 7_usize;
        let verts: Vec<[f64; 2]> = (0..n)
            .map(|k| {
                #[allow(clippy::cast_precision_loss)]
                let a = core::f64::consts::TAU * k as f64 / n as f64;
                [r * a.cos(), r * a.sin()]
            })
            .collect();
        #[allow(clippy::cast_precision_loss)]
        let ngon_area = 0.5 * n as f64 * r * r * (core::f64::consts::TAU / n as f64).sin();
        let ngon = DetectorBeam {
            surface: 0,
            polygon: verts,
            holes: Vec::new(),
            power: ngon_area,
            slope: [0.0; 2],
            field: None,
            stokes: None,
            signature: PathSignature::new(),
            depth: 1,
            tir_count: 0,
        };
        assert!((pupil_power(&[ngon], (0.0, 0.0), r) - ngon_area).abs() < 1e-12);

        // 6. Parallel pupil_sweep matches pupil_power.
        let beam = rect_detector_beam(-2.0, 2.0, -2.0, 2.0, 16.0);
        let positions = vec![(0.0, 0.0), (2.0, 0.0), (10.0, 10.0)];
        let swept = pupil_sweep(std::slice::from_ref(&beam), &positions, 1.0);
        for (got, &pos) in swept.iter().zip(&positions) {
            assert!((got - pupil_power(std::slice::from_ref(&beam), pos, 1.0)).abs() < 1e-14);
        }
    }

    #[test]
    fn curved_apertures_have_area_error_below_1e_9() -> Result<()> {
        let circ = Aperture::circular(10.0);
        let poly = aperture_to_poly(&circ).ok_or_else(|| Error::InvalidParameter("circular polygon".into()))?;
        let exact = core::f64::consts::PI * 100.0;
        assert!(((poly.area() - exact) / exact).abs() < 1e-9);

        let ell = Aperture::elliptical(8.0, 5.0).decentered(2.0, -1.0);
        let epoly = aperture_to_poly(&ell).ok_or_else(|| Error::InvalidParameter("elliptical polygon".into()))?;
        let eexact = core::f64::consts::PI * 40.0;
        assert!(((epoly.area() - eexact) / eexact).abs() < 1e-9);

        let ann = Aperture::annular(3.0, 7.0);
        let apoly = aperture_to_poly(&ann).ok_or_else(|| Error::InvalidParameter("annular polygon".into()))?;
        let aexact = core::f64::consts::PI * (49.0 - 9.0);
        assert!(((apoly.area() - aexact) / aexact).abs() < 1e-9);
        Ok(())
    }

    #[test]
    fn partial_occlusion_splits_beam_exactly() -> Result<()> {
        let mut scene = Scene::new();
        let a = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 2.0))?)
            .with_aperture(Aperture::rectangular(0.5, 2.0).decentered(-0.5, 0.0));
        scene.push(SceneSurface::new(a, air(), air()).named("blocker"));
        let b = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 5.0))?)
            .with_aperture(Aperture::rectangular(2.0, 2.0));
        let det = scene.push(SceneSurface::new(b, air(), air()).detector().named("det"));

        let cfg = BeamConfig::default().with_eyebox(det);
        let tracer = BeamTracer::new(&scene, &cfg)?;
        let launch = BeamLaunch::new(
            vec![
                Vec3::new(-1.0, -1.0, 0.0),
                Vec3::new(1.0, -1.0, 0.0),
                Vec3::new(1.0, 1.0, 0.0),
                Vec3::new(-1.0, 1.0, 0.0),
            ],
            Vec3::z(),
            532.0,
            1.0,
        )?;
        let res = tracer.trace_field(&launch)?;
        assert!(res.closes(1e-12), "ledger: {res:?}");
        assert!((res.absorbed - 0.5).abs() < 1e-12, "absorbed {}", res.absorbed);
        assert!((res.delivered - 0.5).abs() < 1e-12, "delivered {}", res.delivered);
        assert!(res.escaped.abs() < 1e-12);
        assert_eq!(res.detector_beams.len(), 1);
        assert!((res.detector_beams[0].area() - 2.0).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn grazing_edge_and_full_escape() -> Result<()> {
        let mut scene = Scene::new();
        let det = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 5.0))?)
            .with_aperture(Aperture::rectangular(1.0, 1.0).decentered(2.0, 0.0));
        let det_id = scene.push(SceneSurface::new(det, air(), air()).detector());

        let cfg = BeamConfig::default().with_eyebox(det_id);
        let tracer = BeamTracer::new(&scene, &cfg)?;
        let launch = BeamLaunch::new(
            vec![
                Vec3::new(-1.0, -1.0, 0.0),
                Vec3::new(1.0, -1.0, 0.0),
                Vec3::new(1.0, 1.0, 0.0),
                Vec3::new(-1.0, 1.0, 0.0),
            ],
            Vec3::z(),
            532.0,
            1.0,
        )?;
        let res = tracer.trace_field(&launch)?;
        assert!(res.closes(1e-12));
        assert!(res.delivered.abs() < 1e-12);
        assert!((res.escaped - 1.0).abs() < 1e-12);
        assert!(res.detector_beams.is_empty());
        Ok(())
    }

    #[test]
    fn obscuration_subtracts_interior_hole() -> Result<()> {
        let mut scene = Scene::new();
        let mask = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 2.0))?)
            .with_aperture(Aperture::rectangular(0.5, 0.5).obscuration());
        scene.push(SceneSurface::new(mask, air(), air()).named("mask"));
        let det = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 5.0))?)
            .with_aperture(Aperture::rectangular(5.0, 5.0));
        let det_id = scene.push(SceneSurface::new(det, air(), air()).detector());

        let cfg = BeamConfig::default().with_eyebox(det_id);
        let tracer = BeamTracer::new(&scene, &cfg)?;
        let launch = BeamLaunch::new(
            vec![
                Vec3::new(-1.0, -1.0, 0.0),
                Vec3::new(1.0, -1.0, 0.0),
                Vec3::new(1.0, 1.0, 0.0),
                Vec3::new(-1.0, 1.0, 0.0),
            ],
            Vec3::z(),
            532.0,
            1.0,
        )?;
        let res = tracer.trace_field(&launch)?;
        assert!(res.closes(1e-12), "ledger: {res:?}");
        assert!((res.absorbed - 0.75).abs() < 1e-12, "absorbed {}", res.absorbed);
        assert!((res.delivered - 0.25).abs() < 1e-12, "delivered {}", res.delivered);
        Ok(())
    }

    #[test]
    fn regional_two_region_splitting() -> Result<()> {
        let mut scene = Scene::new();
        let pass = Arc::new(GuidedGrating::with_table(
            Arc::new(LinearGrating::along_x(500e-6)),
            vec![],
        ));
        let regional = Regional::new(Arc::new(Absorbing))
            .region(
                Aperture::rectangular(1.0, 2.0).decentered(-1.0, 0.0),
                Arc::new(Absorbing),
            )
            .region(Aperture::rectangular(1.0, 2.0).decentered(1.0, 0.0), pass);
        let face = Surface::new(Arc::new(Conic::plane()), Arc::new(regional))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 2.0))?)
            .with_aperture(Aperture::rectangular(4.0, 4.0));
        scene.push(SceneSurface::new(face, air(), air()));
        let det = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 5.0))?)
            .with_aperture(Aperture::rectangular(4.0, 4.0));
        let det_id = scene.push(SceneSurface::new(det, air(), air()).detector());

        let cfg = BeamConfig::default().with_eyebox(det_id);
        let tracer = BeamTracer::new(&scene, &cfg)?;
        let launch = BeamLaunch::new(
            vec![
                Vec3::new(-1.0, -1.0, 0.0),
                Vec3::new(1.0, -1.0, 0.0),
                Vec3::new(1.0, 1.0, 0.0),
                Vec3::new(-1.0, 1.0, 0.0),
            ],
            Vec3::z(),
            532.0,
            1.0,
        )?;
        let res = tracer.trace_field(&launch)?;
        assert!(res.closes(1e-12), "ledger: {res:?}");
        assert!((res.absorbed - 0.5).abs() < 1e-12, "absorbed {}", res.absorbed);
        assert!((res.delivered - 0.5).abs() < 1e-12, "delivered {}", res.delivered);
        let map = cell_map(&res.detector_beams, (-1.0, 1.0), (-1.0, 1.0), 2, 1);
        assert!((map[0] - 0.0).abs() < 1e-12);
        assert!((map[1] - 0.5).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn arrangement_overlay_and_equal_density_union_conserve_power() -> Result<()> {
        let mut arr = Arrangement::default();
        let r1 = Poly2::rect(0.0, 2.0, 0.0, 1.0).ok_or_else(|| Error::InvalidParameter("r1".into()))?;
        let r2 = Poly2::rect(1.0, 3.0, 0.0, 1.0).ok_or_else(|| Error::InvalidParameter("r2".into()))?;
        assert_eq!(
            arr.deposit(
                ArrPiece::new(r1, [0.0; 2], 2.0, None, 0.5).ok_or_else(|| Error::InvalidParameter("p1".into()))?
            ),
            0.0
        );
        assert_eq!(
            arr.deposit(
                ArrPiece::new(r2, [0.0; 2], 3.0, None, 0.5).ok_or_else(|| Error::InvalidParameter("p2".into()))?
            ),
            0.0
        );
        // Total power = 2.0 * 2.0 + 3.0 * 2.0 = 10.0 across 3 disjoint strips:
        // [0,1] density 2, [1,2] density 5, [2,3] density 3.
        assert_eq!(arr.len(), 3);
        assert!((arr.total_power - 10.0).abs() < 1e-14);
        let sum_p: f64 = arr.pieces.iter().map(ArrPiece::power).sum();
        assert!((sum_p - 10.0).abs() < 1e-14);

        // Two touching rectangles with equal density union into 1 piece.
        let mut arr2 = Arrangement::default();
        let a = Poly2::rect(0.0, 1.0, 0.0, 2.0).ok_or_else(|| Error::InvalidParameter("a".into()))?;
        let b = Poly2::rect(1.0, 2.0, 0.0, 2.0).ok_or_else(|| Error::InvalidParameter("b".into()))?;
        arr2.deposit(ArrPiece::new(a, [0.0; 2], 1.5, None, 0.25).ok_or_else(|| Error::InvalidParameter("pa".into()))?);
        arr2.deposit(ArrPiece::new(b, [0.0; 2], 1.5, None, 0.25).ok_or_else(|| Error::InvalidParameter("pb".into()))?);
        assert_eq!(arr2.len(), 2);
        let saved = arr2.union_equal_density(true);
        assert_eq!(saved, 1);
        assert_eq!(arr2.len(), 1);
        assert!((arr2.pieces[0].power() - 6.0).abs() < 1e-14);
        Ok(())
    }

    #[test]
    fn stokes_coherency_transport_matches_jones_prt_to_1e_14() {
        let in_dir = Vec3::new(0.6, 0.0, 0.8).normalize();
        let normal = Vec3::new(0.0, 0.0, -1.0);
        let out_dir = Vec3::new(0.6, 0.0, -0.8).normalize();
        let basis_in = taffeta_core::polarization::sp_basis_of_unit(&in_dir, &normal);
        let in_canon = cross_section_basis(&in_dir);
        let out_canon = cross_section_basis(&out_dir);
        let amp_s = Index::new(0.5, 0.3);
        let amp_p = Index::new(-0.4, 0.6);
        let p_leave = taffeta_core::polarization::p_out_of_unit(&basis_in.0, &out_dir, Side::Reflect);

        let jones_in = JonesVector::circular_right();
        let e_in = jones_in.to_field(&basis_in.0, &basis_in.1);
        let prt = taffeta_core::polarization::JonesMatrix::from_amplitudes(amp_s, amp_p).prt_diagonal_with(
            &basis_in.0,
            &basis_in.1,
            &p_leave,
        );
        let e_out = prt * e_in;
        let expected = Stokes::from_field(&e_out, &out_canon.0, &out_canon.1);

        let s_in_canon = Stokes::from_field(&e_in, &in_canon.0, &in_canon.1);
        let j = branch_jones_2x2(in_canon, basis_in, p_leave, amp_s, amp_p, out_canon);
        let got = transform_stokes(j, s_in_canon);
        assert!((got.s0 - expected.s0).abs() < 1e-14);
        assert!((got.s1 - expected.s1).abs() < 1e-14);
        assert!((got.s2 - expected.s2).abs() < 1e-14);
        assert!((got.s3 - expected.s3).abs() < 1e-14);
    }

    #[test]
    fn geometry_merged_signature_refuses_evaluate_power() {
        let sig = PathSignature::untracked();
        assert!(sig.exponents.is_empty());
        assert!(!sig.is_reweightable());
        assert!(sig.evaluate_power(1.0, |_| 0.5).is_none());
    }

    #[test]
    fn auto_merge_exact_coincidence_and_reject_fragmentation() -> Result<()> {
        // 1. Exact coincidence with cyclically rotated vertices within 1e-12.
        let mut arr = Arrangement::default();
        let p1 = Poly2::from_outer(vec![[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0]])
            .ok_or_else(|| Error::InvalidParameter("p1".into()))?;
        let p2 = Poly2::from_outer(vec![[2.0, 1.0], [0.0, 1.0], [0.0, 0.0], [2.0 + 1e-13, 0.0]])
            .ok_or_else(|| Error::InvalidParameter("p2".into()))?;
        arr.deposit_raw(
            ArrPiece::new(p1, [0.0; 2], 2.0, None, 0.5).ok_or_else(|| Error::InvalidParameter("a1".into()))?,
        );
        arr.deposit_raw(
            ArrPiece::new(p2, [0.0; 2], 3.0, None, 0.25).ok_or_else(|| Error::InvalidParameter("a2".into()))?,
        );
        let stats = arr.auto_merge(true, true);
        assert_eq!(stats.exact_coincidence_merges, 1);
        assert_eq!(stats.overlays_accepted, 0);
        assert_eq!(stats.overlays_rejected, 0);
        assert_eq!(arr.len(), 1);
        assert!((arr.total_power - 10.0).abs() < 1e-12);

        // 2. Partial overlap with different densities (2 inputs -> 3 pieces) is rejected.
        let mut arr2 = Arrangement::default();
        let r1 = Poly2::rect(0.0, 2.0, 0.0, 1.0).ok_or_else(|| Error::InvalidParameter("r1".into()))?;
        let r2 = Poly2::rect(1.0, 3.0, 0.0, 1.0).ok_or_else(|| Error::InvalidParameter("r2".into()))?;
        arr2.deposit_raw(
            ArrPiece::new(r1, [0.0; 2], 2.0, None, 0.5).ok_or_else(|| Error::InvalidParameter("b1".into()))?,
        );
        arr2.deposit_raw(
            ArrPiece::new(r2, [0.0; 2], 5.0, None, 0.5).ok_or_else(|| Error::InvalidParameter("b2".into()))?,
        );
        let stats2 = arr2.auto_merge(false, true);
        assert_eq!(stats2.exact_coincidence_merges, 0);
        assert_eq!(stats2.overlays_accepted, 0);
        assert_eq!(stats2.overlays_rejected, 1);
        assert_eq!(arr2.len(), 2);
        assert!((arr2.total_power - 14.0).abs() < 1e-12);

        // 3. Touching equal-density rectangles (2 inputs -> 1 piece) is accepted.
        let mut arr3 = Arrangement::default();
        let t1 = Poly2::rect(0.0, 1.0, 0.0, 2.0).ok_or_else(|| Error::InvalidParameter("t1".into()))?;
        let t2 = Poly2::rect(1.0, 2.0, 0.0, 2.0).ok_or_else(|| Error::InvalidParameter("t2".into()))?;
        arr3.deposit_raw(
            ArrPiece::new(t1, [0.0; 2], 1.5, None, 0.25).ok_or_else(|| Error::InvalidParameter("c1".into()))?,
        );
        arr3.deposit_raw(
            ArrPiece::new(t2, [0.0; 2], 1.5, None, 0.25).ok_or_else(|| Error::InvalidParameter("c2".into()))?,
        );
        let stats3 = arr3.auto_merge(true, true);
        assert_eq!(stats3.overlays_accepted, 1);
        assert_eq!(stats3.overlays_rejected, 0);
        assert_eq!(arr3.len(), 1);
        assert!((arr3.total_power - 6.0).abs() < 1e-12);
        Ok(())
    }
}
