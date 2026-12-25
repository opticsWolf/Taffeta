//! M1c: trace once, re-weight without retracing — scalar monomials and
//! polarized prefix-tree Jones products.
//!
//! # Overview
//!
//! When optimising per-region coupler efficiencies or thin-film coatings on a
//! fixed planar waveguide geometry, tracing the polygon beam geometry on every
//! iteration is redundant. This module provides two trace-once handles:
//!
//! - [`ScalarReweightTable`]: merges surviving detector beams with identical
//!   [`PathSignature`](crate::beam::PathSignature) query exponents
//!   and precomputes their exact sparse cell-overlap weights on an eyebox grid.
//!   Evaluating a new [`ScalarDesign`] costs one monomial product per unique
//!   signature and a sparse scatter into the eyebox map.
//! - [`PolarizedReweightTable`]: records the exact ordered interaction sequence
//!   `(surface, region, branch_kind, cos θ_i, basis rotation R_k)` as a
//!   prefix-deduplicated tree (trie) with deduplicated coating queries
//!   `(surface, region, cos θ_i, front_face)`. Evaluating a new
//!   [`CoatingDesign`] solves each unique coating query once at the requested
//!   wavelength, propagates 2×2 complex Jones matrices in one topological pass
//!   over the tree (one `diag(a_s, a_p) · R_k · J_parent` multiply per tree
//!   edge), and transforms any [`SourcePolarization`] (pure [`JonesVector`],
//!   unpolarized, or arbitrary partially polarized [`Stokes`]) via the 2×2
//!   coherency matrix `C' = J C J†` into per-cell Stokes, power, and degree of
//!   polarization maps.
//! - [`SpectralPolarizedReweightTable`]: evaluates a [`CoatingDesign`] over a
//!   discrete `(wavelength_nm, weight)` quadrature set (such as
//!   [`SpectralSource::discrete_samples`](taffeta_core::sampling::SpectralSource::discrete_samples)
//!   with `EqualPower`), tracing geometry once when the scene is non-dispersive
//!   and once per wavelength when any medium or grating is dispersive. Returns
//!   CIE XYZ, [`ColourMap`], `Δu′v′`, and chroma-only `ΔE₀₀` uniformity.

use std::cell::RefCell;
use std::collections::HashMap;
use std::collections::hash_map::Entry;
use std::sync::Arc;

use rayon::prelude::*;
use taffeta_color::{Observer, XyzMap, cmf, delta_e2000_xyz};
use taffeta_core::fresnel::{self, Index};
use taffeta_core::interaction::{Branch, BranchKind, Context, InteractionKind};
use taffeta_core::irradiance::MapGrid;
use taffeta_core::polarization::{
    JonesVector, Stokes, branch_amplitudes, p_out_of_unit, sp_basis_of_unit, turning_pair,
};
use taffeta_core::snell::Side;
use taffeta_core::{Coating, Hit, Vec3};

use crate::beam::decay::{Arrival, Decay};
use crate::beam::merge::{scale_stokes, transform_stokes};
use crate::beam::poly::{MIN_AREA, Poly2};
use crate::beam::visibility::propagate_beam;
use crate::beam::{BeamConfig, BeamLaunch, BeamResult, BeamTracer, EventKey, MergePolicy, ScalarQuery, check_indices};
use crate::colour::{ColourMap, ColourReportConfig};
use crate::error::{Error, Result};
use crate::eyebox::Uniformity;
use crate::scene::{Scene, SurfaceRole};

/// Quantization scale for deduplicating `cos θ_i` and 2×2 frame rotations in
/// the polarized prefix tree (`1e-13` resolution, keeping accumulated errors
/// well below `1e-12`).
const QUANT_SCALE: f64 = 1e13;

/// Identifies one optical region `(surface, region)` in a scene.
///
/// `region = None` addresses the whole surface (or the default region outside
/// any [`Regional`](crate::Regional) footprint); `region = Some(r)` addresses
/// region `r` of a regional surface.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct RegionKey {
    /// Surface id in the [`Scene`].
    pub surface: usize,
    /// Optional region index inside a [`Regional`](crate::Regional) surface.
    pub region: Option<usize>,
}

impl RegionKey {
    /// Constructs a key for a whole surface (or default region).
    #[must_use]
    pub const fn surface(surface: usize) -> Self {
        Self { surface, region: None }
    }

    /// Constructs a key for a specific `(surface, region)` pair.
    #[must_use]
    pub const fn region(surface: usize, region: usize) -> Self {
        Self {
            surface,
            region: Some(region),
        }
    }
}

/// Scalar design-variable assignment: overrides the scalar branch efficiency
/// of selected [`EventKey`]s `(surface, region, branch_kind)`. An override is
/// an absolute weight for every angle and side of that event.
///
/// Events not listed in the design retain the branch weight observed during the
/// initial trace.
#[derive(Debug, Clone, Default)]
pub struct ScalarDesign {
    weights: HashMap<EventKey, f64>,
}

impl ScalarDesign {
    /// Empty design (keeps all observed base weights).
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the scalar branch efficiency for `event` (builder style).
    #[must_use]
    pub fn with_weight(mut self, event: EventKey, weight: f64) -> Self {
        self.weights.insert(event, weight);
        self
    }

    /// Sets the scalar branch efficiency for `(surface, region, kind)`.
    pub fn set(&mut self, surface: usize, region: Option<usize>, kind: BranchKind, weight: f64) {
        self.weights.insert(EventKey { surface, region, kind }, weight);
    }

    /// Looks up the overridden weight for `event`, if any.
    #[must_use]
    pub fn get(&self, event: &EventKey) -> Option<f64> {
        self.weights.get(event).copied()
    }

    /// Number of overridden event weights.
    #[must_use]
    pub fn len(&self) -> usize {
        self.weights.len()
    }

    /// Whether no overrides are set.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.weights.is_empty()
    }

    /// Iterator over overridden `(EventKey, weight)` pairs.
    pub fn iter(&self) -> impl Iterator<Item = (&EventKey, &f64)> {
        self.weights.iter()
    }
}

/// Full coating design-variable assignment: assigns a [`Coating`] (complex
/// `r_s, r_p, t_s, t_p` as a function of `cos θ` and `λ`, e.g. a
/// `NavetteCoating` or `CoatingLut`) to selected `(surface, region)` entries.
///
/// Regions not listed retain their original coating (or bare Fresnel
/// interface) from the traced scene.
#[derive(Debug, Clone, Default)]
pub struct CoatingDesign {
    coatings: HashMap<RegionKey, Arc<dyn Coating>>,
}

impl CoatingDesign {
    /// Empty design (keeps every surface/region's original coating).
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Assigns `coating` to `(surface, region)` (builder style).
    #[must_use]
    pub fn with_coating(mut self, surface: usize, region: Option<usize>, coating: Arc<dyn Coating>) -> Self {
        self.coatings.insert(RegionKey { surface, region }, coating);
        self
    }

    /// Assigns `coating` to `(surface, region)`.
    pub fn set(&mut self, surface: usize, region: Option<usize>, coating: Arc<dyn Coating>) {
        self.coatings.insert(RegionKey { surface, region }, coating);
    }

    /// Looks up the overridden coating for `(surface, region)`, if any.
    #[must_use]
    pub fn get(&self, surface: usize, region: Option<usize>) -> Option<&dyn Coating> {
        self.coatings.get(&RegionKey { surface, region }).map(Arc::as_ref)
    }

    /// Number of overridden `(surface, region)` coatings.
    #[must_use]
    pub fn len(&self) -> usize {
        self.coatings.len()
    }

    /// Whether no coating overrides are set.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.coatings.is_empty()
    }

    /// Iterator over overridden `(RegionKey, &Arc<dyn Coating>)` entries.
    pub fn iter(&self) -> impl Iterator<Item = (&RegionKey, &Arc<dyn Coating>)> {
        self.coatings.iter()
    }

    /// Extracts a [`CoatingDesign`] by comparing `modified` against `base` at
    /// `wavelength_nm`, refusing any change to geometry, media indices, or
    /// direction-changing interactions (such as turning a `Transmitted` region
    /// into a `Diffractive` grating or `ThinLens`).
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `base` and `modified` differ in surface
    /// count, roles, frames, apertures, refractive indices, region counts, or
    /// interaction kinds.
    pub fn from_scene_diff(base: &Scene, modified: &Scene, wavelength_nm: f64) -> Result<Self> {
        if base.len() != modified.len() {
            return Err(Error::InvalidParameter(format!(
                "design changes geometry: scene has {} surfaces, expected {}",
                modified.len(),
                base.len()
            )));
        }
        let mut design = Self::new();
        for (id, (b, m)) in base.surfaces().iter().zip(modified.surfaces()).enumerate() {
            if b.role != m.role {
                return Err(Error::InvalidParameter(format!(
                    "design changes geometry: surface {id} role changed from {:?} to {:?}",
                    b.role, m.role
                )));
            }
            if (b.surface.frame.origin() - m.surface.frame.origin()).norm() > 1e-12 {
                return Err(Error::InvalidParameter(format!(
                    "design changes geometry: surface {id} origin moved"
                )));
            }
            let rot_diff = (b.surface.frame.rotation_matrix() - m.surface.frame.rotation_matrix()).norm();
            if rot_diff > 1e-12 {
                return Err(Error::InvalidParameter(format!(
                    "design changes geometry: surface {id} orientation changed"
                )));
            }
            let (bn1, bn2) = b.media(true, wavelength_nm);
            let (mn1, mn2) = m.media(true, wavelength_nm);
            if (bn1 - mn1).norm() > 1e-12 || (bn2 - mn2).norm() > 1e-12 {
                return Err(Error::InvalidParameter(format!(
                    "design changes geometry: surface {id} media indices changed at {wavelength_nm} nm"
                )));
            }
            if b.surface.interaction.thin_lens_focal_length_mm() != m.surface.interaction.thin_lens_focal_length_mm() {
                return Err(Error::InvalidParameter(format!(
                    "design changes geometry: surface {id} thin-lens focal length changed"
                )));
            }
            let b_regs = b.surface.interaction.regions();
            let m_regs = m.surface.interaction.regions();
            if b_regs.len() != m_regs.len() {
                return Err(Error::InvalidParameter(format!(
                    "design changes geometry: surface {id} region count changed ({} -> {})",
                    b_regs.len(),
                    m_regs.len()
                )));
            }
            if b.surface.interaction.kind() != m.surface.interaction.kind() {
                return Err(Error::InvalidParameter(format!(
                    "design changes geometry: surface {id} interaction kind changed from {:?} to {:?}",
                    b.surface.interaction.kind(),
                    m.surface.interaction.kind()
                )));
            }
            if b.surface.interaction.diffractive().is_some() != m.surface.interaction.diffractive().is_some() {
                return Err(Error::InvalidParameter(format!(
                    "design changes geometry: surface {id} diffractive interaction changed"
                )));
            }
            if let Some(c) = m
                .surface
                .interaction
                .coating_arc()
                .or_else(|| m.surface.coating.clone())
            {
                design.set(id, None, c);
            }
            for (r_idx, ((_, br), (_, mr))) in b_regs.iter().zip(m_regs).enumerate() {
                if br.kind() != mr.kind()
                    || br.thin_lens_focal_length_mm() != mr.thin_lens_focal_length_mm()
                    || br.diffractive().is_some() != mr.diffractive().is_some()
                {
                    return Err(Error::InvalidParameter(format!(
                        "design changes geometry: surface {id} region {r_idx} interaction changed ({:?} -> {:?})",
                        br.kind(),
                        mr.kind()
                    )));
                }
                if let Some(c) = mr.coating_arc() {
                    design.set(id, Some(r_idx), c);
                }
            }
        }
        Ok(design)
    }
}

/// Source polarization state for polarized re-weighting.
///
/// Defined in the first hit surface's `(ŝ, p̂_in)` plane-of-incidence basis,
/// matching [`BeamLaunch::with_jones`](crate::BeamLaunch::with_jones) and
/// [`Tracer::trace_one_polarized`](crate::Tracer::trace_one_polarized).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SourcePolarization {
    /// Fully polarized pure [`JonesVector`] (normalized so `|E|² = 1`; scaled
    /// by the traced launch power).
    Jones(JonesVector),
    /// General (fully, partially, or unpolarized) [`Stokes`] vector (scaled by
    /// the traced launch power; unit power has `s0 = 1`).
    Stokes(Stokes),
    /// Unpolarized input (`Stokes { s0: 1, s1: 0, s2: 0, s3: 0 }`, evaluated
    /// via the fast `0.5 · J J†` coherency formula).
    Unpolarized,
}

impl SourcePolarization {
    /// Unit linear s-polarization (`JonesVector::linear_horizontal()`).
    #[must_use]
    pub fn linear_s() -> Self {
        Self::Jones(JonesVector::linear_horizontal())
    }

    /// Unit linear p-polarization (`JonesVector::linear_vertical()`).
    #[must_use]
    pub fn linear_p() -> Self {
        Self::Jones(JonesVector::linear_vertical())
    }

    /// Unit linear +45° polarization.
    #[must_use]
    pub fn linear_45() -> Self {
        Self::Jones(JonesVector::linear_45())
    }

    /// Unit linear −45° (135°) polarization.
    #[must_use]
    pub fn linear_135() -> Self {
        Self::Jones(JonesVector::linear_135())
    }

    /// Unit right-handed circular polarization.
    #[must_use]
    pub fn circular_right() -> Self {
        Self::Jones(JonesVector::circular_right())
    }

    /// Unit left-handed circular polarization.
    #[must_use]
    pub fn circular_left() -> Self {
        Self::Jones(JonesVector::circular_left())
    }

    /// Unpolarized unit-power input.
    #[must_use]
    pub const fn unpolarized() -> Self {
        Self::Unpolarized
    }

    /// Partially polarized unit-power input with degree of polarization
    /// `dop ∈ [0, 1]` along the pure state `jones`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `dop` is outside `[0, 1]` or non-finite.
    pub fn partially_polarized(dop: f64, jones: JonesVector) -> Result<Self> {
        if !(dop.is_finite() && (0.0..=1.0).contains(&dop)) {
            return Err(Error::InvalidParameter(format!(
                "degree of polarization must be in [0, 1], got {dop}"
            )));
        }
        let pure = jones.normalized().stokes();
        Ok(Self::Stokes(Stokes {
            s0: 1.0,
            s1: dop * pure.s1,
            s2: dop * pure.s2,
            s3: dop * pure.s3,
        }))
    }

    /// Validates that the polarization state is finite and physically realizable.
    fn validate(&self) -> Result<()> {
        match *self {
            Self::Jones(jv) => {
                if !(jv.ex.re.is_finite() && jv.ex.im.is_finite() && jv.ey.re.is_finite() && jv.ey.im.is_finite()) {
                    return Err(Error::InvalidParameter("source JonesVector must be finite".into()));
                }
                Ok(())
            }
            Self::Stokes(s) => {
                if !(s.s0.is_finite() && s.s1.is_finite() && s.s2.is_finite() && s.s3.is_finite()) {
                    return Err(Error::InvalidParameter("source Stokes vector must be finite".into()));
                }
                if s.s0 < 0.0 {
                    return Err(Error::InvalidParameter(format!(
                        "source Stokes s0 must be non-negative, got {}",
                        s.s0
                    )));
                }
                let p_norm = (s.s1 * s.s1 + s.s2 * s.s2 + s.s3 * s.s3).sqrt();
                if p_norm > s.s0 * (1.0 + 1e-12) + 1e-15 {
                    return Err(Error::InvalidParameter(format!(
                        "unphysical source Stokes vector: sqrt(s1²+s2²+s3²) = {p_norm} > s0 = {}",
                        s.s0
                    )));
                }
                Ok(())
            }
            Self::Unpolarized => Ok(()),
        }
    }
}

// ============================================================================
// Scalar Re-weighting (M1c monomial table)
// ============================================================================

/// Diagnostic counts for a [`ScalarReweightTable`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ScalarReweightStats {
    /// Number of raw detector beams before signature merging.
    pub raw_detector_beams: usize,
    /// Number of unique sparse exponent vectors in the merged table.
    pub unique_monomials: usize,
    /// Number of distinct [`EventKey`] variables referenced.
    pub unique_events: usize,
    /// Total non-zero `(monomial, cell)` overlap entries.
    pub total_cell_entries: usize,
}

/// Result of evaluating a [`ScalarDesign`] on a [`ScalarReweightTable`].
#[derive(Debug, Clone, PartialEq)]
pub struct ScalarReweightResult {
    /// Exact binned eyebox power map (`nx * ny`, row-major `[iy * nx + ix]`).
    pub cell_map: Vec<f64>,
    /// Total optical power delivered to the detector.
    pub delivered: f64,
    /// Eyebox efficiency `delivered / input_power`.
    pub efficiency: f64,
    /// Eyebox uniformity metrics over `cell_map`.
    pub uniformity: Uniformity,
    /// Number of cells along x.
    pub nx: usize,
    /// Number of cells along y.
    pub ny: usize,
}

/// Trace-once merged monomial table for fast scalar re-weighting.
///
/// Built from a signature-preserving [`BeamResult`] (e.g. traced with
/// [`MergePolicy::Signature`] or via [`BeamTracer::trace_scalar_reweight`]).
#[derive(Debug, Clone)]
pub struct ScalarReweightTable {
    input_power: f64,
    nx: usize,
    ny: usize,
    /// Dense list of unique [`EventKey`]s referenced by the table.
    events: Vec<EventKey>,
    /// Maps public events to their default weight index.
    event_indices: HashMap<EventKey, usize>,
    /// Representative branch weight for each public event.
    default_weights: Vec<f64>,
    /// Defaults that differ from their public event's representative weight.
    /// Each entry stores the public event index and follows all public events
    /// in the dense weight vector.
    extra_weights: Vec<(usize, f64)>,
    /// Number of surfaces in the traced scene (optional, for validity checks).
    num_surfaces: Option<usize>,
    /// Number of regions per surface (optional, for validity checks).
    surface_regions: Option<Vec<usize>>,
    /// CSR offsets into `term_event` / `term_exp` (length `unique_monomials + 1`).
    term_offsets: Vec<usize>,
    term_event: Vec<u32>,
    term_exp: Vec<u32>,
    /// Total geometric `area_factor` per unique monomial (for total delivered power).
    total_area_factor: Vec<f64>,
    /// CSR offsets into `cell_idx` / `cell_weight` (length `unique_monomials + 1`).
    cell_offsets: Vec<usize>,
    cell_idx: Vec<u32>,
    cell_weight: Vec<f64>,
    stats: ScalarReweightStats,
}

impl ScalarReweightTable {
    /// Builds a merged scalar monomial table from a signature-preserving
    /// [`BeamResult`] and eyebox grid.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the grid dimensions or extents are
    /// invalid, or if any detector beam lacks a complete and consistent
    /// scalar signature (e.g. traced under [`MergePolicy::Geometry`], conflicting
    /// weights for one incidence query, or partial removal by a detector).
    pub fn from_beam_result(
        result: &BeamResult,
        extent_x: (f64, f64),
        extent_y: (f64, f64),
        nx: usize,
        ny: usize,
    ) -> Result<Self> {
        validate_grid(extent_x, extent_y, nx, ny)?;

        #[allow(clippy::cast_precision_loss)]
        let dx = (extent_x.1 - extent_x.0) / nx as f64;
        #[allow(clippy::cast_precision_loss)]
        let dy = (extent_y.1 - extent_y.0) / ny as f64;
        let inv_dx = 1.0 / dx;
        let inv_dy = 1.0 / dy;

        let mut query_to_idx: HashMap<ScalarQuery, u32> = HashMap::new();
        let mut queries: Vec<(usize, f64)> = Vec::new();
        let mut event_indices = HashMap::new();
        let mut events: Vec<EventKey> = Vec::new();
        let mut default_weights: Vec<f64> = Vec::new();

        // Group detector beams by canonical sorted exponent vector.
        let mut mono_to_idx: HashMap<Vec<(u32, u32)>, usize> = HashMap::new();
        let mut mono_terms: Vec<Vec<(u32, u32)>> = Vec::new();
        let mut mono_area_factor: Vec<f64> = Vec::new();
        let mut mono_cells: Vec<HashMap<u32, f64>> = Vec::new();

        for beam in &result.detector_beams {
            if !beam.signature.is_reweightable() {
                return Err(Error::InvalidParameter(
                    "ScalarReweightTable requires a signature-preserving BeamResult (MergePolicy::Signature, Auto { preserve_signature: true }, or None)".into(),
                ));
            }
            let af = beam.signature.area_factor;
            if af <= 0.0 {
                continue;
            }
            let mut key: Vec<(u32, u32)> = Vec::with_capacity(beam.signature.query_exponents.len());
            let mut reconstructed = result.input * af;
            for &(term, exp) in &beam.signature.query_exponents {
                let Some(observation) = term.scalar else {
                    return Err(Error::InvalidParameter(format!(
                        "missing scalar query for delivered event {:?}",
                        term.event
                    )));
                };
                let query = ScalarQuery {
                    event: term.event,
                    cosine_bits: observation.cosine_bits,
                    front_face: observation.front_face,
                };
                let weight = f64::from_bits(observation.weight_bits);
                let idx = match query_to_idx.entry(query) {
                    Entry::Occupied(entry) => {
                        let existing = *entry.get();
                        let (_, previous) = queries[existing as usize];
                        if (previous - weight).abs() > 32.0 * f64::EPSILON * previous.abs().max(weight.abs()) {
                            return Err(Error::InvalidParameter(format!(
                                "conflicting scalar weights {previous} and {weight} for delivered event {:?} at cos_i={} (front_face={})",
                                term.event,
                                f64::from_bits(query.cosine_bits),
                                query.front_face
                            )));
                        }
                        existing
                    }
                    Entry::Vacant(entry) => {
                        #[allow(clippy::cast_possible_truncation)]
                        let next = queries.len() as u32;
                        entry.insert(next);
                        let event_idx = *event_indices.entry(term.event).or_insert_with(|| {
                            let event_idx = events.len();
                            events.push(term.event);
                            default_weights.push(weight);
                            event_idx
                        });
                        queries.push((event_idx, weight));
                        next
                    }
                };
                reconstructed *= fast_powu(queries[idx as usize].1, exp);
                key.push((idx, exp));
            }
            if beam.stokes.is_some()
                || !reconstructed.is_finite()
                || (reconstructed - beam.power).abs() > 1e-12 * reconstructed.abs().max(beam.power.abs())
            {
                return Err(Error::InvalidParameter(format!(
                    "scalar signature cannot reconstruct delivered power at detector surface {} (events {:?}, reconstructed {reconstructed}, traced {})",
                    beam.surface, beam.signature.exponents, beam.power
                )));
            }

            let m_idx = if let Some(&idx) = mono_to_idx.get(&key) {
                idx
            } else {
                let idx = mono_terms.len();
                mono_to_idx.insert(key.clone(), idx);
                mono_terms.push(key);
                mono_area_factor.push(0.0);
                mono_cells.push(HashMap::new());
                idx
            };
            mono_area_factor[m_idx] += af;

            // Exact polygon–cell overlaps for this detector beam.
            if let Some(poly) = Poly2::with_holes(beam.polygon.clone(), beam.holes.clone()) {
                let area = poly.area();
                if area > MIN_AREA {
                    let [bx0, bx1, by0, by1] = poly.bbox();
                    if bx1 > extent_x.0 && bx0 < extent_x.1 && by1 > extent_y.0 && by0 < extent_y.1 {
                        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                        let ix_start = (((bx0 - extent_x.0) * inv_dx).floor().max(0.0) as usize).min(nx);
                        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                        let ix_end = (((bx1 - extent_x.0) * inv_dx).ceil().max(0.0) as usize).min(nx);
                        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                        let iy_start = (((by0 - extent_y.0) * inv_dy).floor().max(0.0) as usize).min(ny);
                        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                        let iy_end = (((by1 - extent_y.0) * inv_dy).ceil().max(0.0) as usize).min(ny);

                        let decay = Decay::on(&poly, beam.slope);
                        let factor_per_area = af / decay.measure(&poly);
                        let cell_map = &mut mono_cells[m_idx];
                        for iy in iy_start..iy_end {
                            #[allow(clippy::cast_precision_loss)]
                            let cy0 = extent_y.0 + iy as f64 * dy;
                            let cy1 = cy0 + dy;
                            let row = iy * nx;
                            for ix in ix_start..ix_end {
                                #[allow(clippy::cast_precision_loss)]
                                let cx0 = extent_x.0 + ix as f64 * dx;
                                let cx1 = cx0 + dx;
                                let overlap = decay.rect_measure(&poly, cx0, cx1, cy0, cy1);
                                if overlap > 0.0 {
                                    #[allow(clippy::cast_possible_truncation)]
                                    let cid = (row + ix) as u32;
                                    *cell_map.entry(cid).or_insert(0.0) += factor_per_area * overlap;
                                }
                            }
                        }
                    }
                }
            }
        }

        // Keep incidence queries distinct until after conflict checks and
        // monomial grouping. Equal defaults under the same override can
        // share a slot without changing the order of the products.
        let mut extra_weights = Vec::new();
        let weight_indices: Vec<_> = queries
            .into_iter()
            .map(|(event, weight)| {
                let index = if weight.to_bits() == default_weights[event].to_bits() {
                    event
                } else {
                    let index = events.len() + extra_weights.len();
                    extra_weights.push((event, weight));
                    index
                };
                #[allow(clippy::cast_possible_truncation)]
                let index = index as u32;
                index
            })
            .collect();

        // Pack into flat CSR arrays for cache-friendly evaluation.
        let unique_monomials = mono_terms.len();
        let mut term_offsets = Vec::with_capacity(unique_monomials + 1);
        let mut term_event = Vec::new();
        let mut term_exp = Vec::new();
        term_offsets.push(0);
        for terms in &mono_terms {
            for &(ev, exp) in terms {
                term_event.push(weight_indices[ev as usize]);
                term_exp.push(exp);
            }
            term_offsets.push(term_event.len());
        }

        let mut cell_offsets = Vec::with_capacity(unique_monomials + 1);
        let mut cell_idx = Vec::new();
        let mut cell_weight = Vec::new();
        cell_offsets.push(0);
        for cmap in mono_cells {
            let mut entries: Vec<(u32, f64)> = cmap.into_iter().collect();
            entries.sort_unstable_by_key(|&(c, _)| c);
            for (c, w) in entries {
                cell_idx.push(c);
                cell_weight.push(w);
            }
            cell_offsets.push(cell_idx.len());
        }

        let stats = ScalarReweightStats {
            raw_detector_beams: result.detector_beams.len(),
            unique_monomials,
            unique_events: events.len(),
            total_cell_entries: cell_idx.len(),
        };

        Ok(Self {
            input_power: result.input,
            nx,
            ny,
            events,
            event_indices,
            default_weights,
            extra_weights,
            num_surfaces: None,
            surface_regions: None,
            term_offsets,
            term_event,
            term_exp,
            total_area_factor: mono_area_factor,
            cell_offsets,
            cell_idx,
            cell_weight,
            stats,
        })
    }

    /// Attaches scene topology metadata for validating [`ScalarDesign`] keys.
    fn with_scene_meta(mut self, scene: &Scene) -> Self {
        self.num_surfaces = Some(scene.len());
        self.surface_regions = Some(
            scene
                .surfaces()
                .iter()
                .map(|s| s.surface.interaction.regions().len())
                .collect(),
        );
        self
    }

    /// Diagnostic counts for this table.
    #[must_use]
    pub const fn stats(&self) -> ScalarReweightStats {
        self.stats
    }

    /// Unique [`EventKey`]s referenced by this table.
    #[must_use]
    pub fn events(&self) -> &[EventKey] {
        &self.events
    }

    /// First delivered branch weight for each entry of [`Self::events`].
    /// An event can have several defaults. Evaluation uses the weight of
    /// each incidence query unless the design overrides the event.
    #[must_use]
    pub fn default_weights(&self) -> &[f64] {
        &self.default_weights
    }

    /// Evaluates `design` without retracing any geometry.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if any design weight is negative or
    /// non-finite, or targets a surface/region outside the traced scene.
    pub fn evaluate(&self, design: &ScalarDesign) -> Result<ScalarReweightResult> {
        let mut weights = Vec::with_capacity(self.default_weights.len() + self.extra_weights.len());
        weights.extend_from_slice(&self.default_weights);
        for (ev, &w) in design.iter() {
            if !(w.is_finite() && w >= 0.0) {
                return Err(Error::InvalidParameter(format!(
                    "scalar design weight for {ev:?} must be finite and non-negative, got {w}"
                )));
            }
            if let Some(n_surf) = self.num_surfaces {
                if ev.surface >= n_surf {
                    return Err(Error::InvalidParameter(format!(
                        "scalar design references surface {} outside scene of {n_surf} surfaces",
                        ev.surface
                    )));
                }
                if let (Some(r), Some(regs)) = (ev.region, &self.surface_regions)
                    && r >= regs[ev.surface]
                {
                    return Err(Error::InvalidParameter(format!(
                        "scalar design references region {r} on surface {} (has {} regions)",
                        ev.surface, regs[ev.surface]
                    )));
                }
            }
            if let Some(&index) = self.event_indices.get(ev) {
                weights[index] = w;
            } else if w > 0.0 {
                return Err(Error::InvalidParameter(format!(
                    "scalar design assigns non-zero weight {w} to untraced event {ev:?} absent from the table; branch topology changed"
                )));
            }
        }

        weights.extend(
            self.extra_weights
                .iter()
                .map(|&(event, default)| design.get(&self.events[event]).unwrap_or(default)),
        );

        let mut cell_map = vec![0.0_f64; self.nx * self.ny];
        let mut delivered = 0.0_f64;
        let num_monomials = self.total_area_factor.len();

        for m in 0..num_monomials {
            let mut factor = self.input_power;
            let t0 = self.term_offsets[m];
            let t1 = self.term_offsets[m + 1];
            for idx in t0..t1 {
                let w = weights[self.term_event[idx] as usize];
                let exp = self.term_exp[idx];
                factor *= fast_powu(w, exp);
            }
            if factor == 0.0 {
                continue;
            }
            delivered += factor * self.total_area_factor[m];
            let c0 = self.cell_offsets[m];
            let c1 = self.cell_offsets[m + 1];
            for idx in c0..c1 {
                cell_map[self.cell_idx[idx] as usize] += factor * self.cell_weight[idx];
            }
        }

        let efficiency = if self.input_power > 0.0 {
            delivered / self.input_power
        } else {
            0.0
        };
        let uniformity = Uniformity::of(&cell_map, self.nx, self.ny);

        Ok(ScalarReweightResult {
            cell_map,
            delivered,
            efficiency,
            uniformity,
            nx: self.nx,
            ny: self.ny,
        })
    }

    /// Evaluates a slice of [`ScalarDesign`]s in parallel using `rayon`,
    /// preserving input order (bit-identical across thread counts).
    ///
    /// # Errors
    /// Propagates the first validation error from [`Self::evaluate`].
    pub fn evaluate_batch(&self, designs: &[ScalarDesign]) -> Result<Vec<ScalarReweightResult>> {
        designs.par_iter().map(|d| self.evaluate(d)).collect()
    }
}

// ============================================================================
// Polarized Re-weighting (prefix-tree Jones products + coherency matrix)
// ============================================================================

/// Diagnostic counts for a [`PolarizedReweightTable`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PolarizedReweightStats {
    /// Raw detector beams before leaf merging.
    pub raw_detector_beams: usize,
    /// Sum of path lengths across all raw detector beams (naive per-path cost).
    pub total_path_events: usize,
    /// Number of prefix-deduplicated tree edges/nodes (excluding root).
    pub tree_nodes: usize,
    /// Number of deduplicated detector leaves.
    pub unique_leaves: usize,
    /// Number of deduplicated culled-tail terminal nodes (`energy_cutoff`,
    /// `max_depth`, or `max_interactions`).
    pub cut_leaves: usize,
    /// Number of unique `(surface, region, cos θ_i, front_face)` coating queries.
    pub unique_queries: usize,
    /// Total non-zero `(leaf, cell)` overlap entries.
    pub total_cell_entries: usize,
}

/// Result of evaluating a [`CoatingDesign`] on a [`PolarizedReweightTable`].
#[derive(Debug, Clone, PartialEq)]
pub struct PolarizedReweightResult {
    /// Per-cell [`Stokes`] vector (`nx * ny`, row-major `[iy * nx + ix]`).
    pub stokes_map: Vec<Stokes>,
    /// Per-cell optical power (`s0` of `stokes_map`).
    pub power_map: Vec<f64>,
    /// Per-cell degree of polarization `sqrt(s1² + s2² + s3²) / s0` (`0.0` on
    /// dark cells).
    pub dop_map: Vec<f64>,
    /// Sum of [`Stokes`] across all detector footprints.
    pub total_stokes: Stokes,
    /// Total optical power delivered (`total_stokes.s0`).
    pub delivered: f64,
    /// Eyebox efficiency `delivered / input_power`.
    pub efficiency: f64,
    /// Exact upper bound on optical power (Stokes `S0`) arriving at all
    /// cut-point terminal nodes (`energy_cutoff`, `max_depth`, or
    /// `max_interactions`) under this design. Bounds `|reweighted - retrace|`
    /// delivered power against a zero-cutoff retrace of the same geometry.
    pub culled_power_bound: f64,
    /// Eyebox uniformity metrics over `power_map`.
    pub uniformity: Uniformity,
    /// Number of cells along x.
    pub nx: usize,
    /// Number of cells along y.
    pub ny: usize,
}

/// Result of spectral polarized re-weighting across a discrete wavelength set.
#[derive(Debug, Clone)]
pub struct SpectralReweightResult {
    /// Per-cell CIE XYZ map integrated over the wavelength quadrature set.
    pub xyz_map: XyzMap,
    /// Full eyebox colour report (`Δu′v′`, `ΔE₀₀`, CCT, luminance uniformity).
    pub colour_map: ColourMap,
    /// Per-cell wavelength-weighted radiant power map.
    pub power_map: Vec<f64>,
    /// Total CIE XYZ delivered across the detector.
    pub total_xyz: [f64; 3],
    /// Total wavelength-weighted radiant power delivered.
    pub delivered: f64,
    /// Radiant efficiency `delivered / input_power`.
    pub efficiency: f64,
    /// Wavelength-weighted upper bound on optical power arriving at all
    /// cut-point terminal nodes under this design.
    pub culled_power_bound: f64,
    /// Radiant power uniformity metrics.
    pub uniformity: Uniformity,
    /// Chroma-only CIEDE2000 per cell (`None` on excluded dark cells),
    /// evaluated after normalising each lit cell's luminance `Y` to the
    /// reference white's `Y`.
    pub chroma_delta_e2000: Vec<Option<f64>>,
    /// Maximum chroma-only `ΔE₀₀` across lit cells.
    pub max_chroma_delta_e2000: f64,
    /// Mean chroma-only `ΔE₀₀` across lit cells.
    pub mean_chroma_delta_e2000: f64,
    /// Maximum `Δu′v′` across lit cells.
    pub max_delta_uv_prime: f64,
    /// Mean `Δu′v′` across lit cells.
    pub mean_delta_uv_prime: f64,
    /// Whether the underlying geometry had to be traced once per wavelength
    /// (`true` for dispersive scenes, `false` when traced once).
    pub traced_per_wavelength: bool,
}

/// Deduplicated interface coating query `(surface, region, cos θ_i, front_face)`.
#[derive(Debug, Clone)]
struct CoatingQuery {
    surface: usize,
    region: Option<usize>,
    cos_i: f64,
    front_face: bool,
    n1: Index,
    n2: Index,
    base_coating: Option<Arc<dyn Coating>>,
    interaction_kind: InteractionKind,
    /// The branch weight the trace gave at this interface, which is the whole
    /// answer for an uncoated ideal reflector (see
    /// [`PolarizedReweightTable::eval_queries_into`]). Every branch that
    /// coalesces onto one query meets the same media at the same incidence, so
    /// a deterministic interaction answers the same weight for all of them.
    weight: f64,
    has_tir: bool,
    has_reflected: bool,
    has_transmitted: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct CoatingQueryKey {
    surface: usize,
    region: Option<usize>,
    cos_i_q: i64,
    front_face: bool,
    n1_re_bits: u64,
    n1_im_bits: u64,
    n2_re_bits: u64,
    n2_im_bits: u64,
}

#[derive(Debug, Clone, Copy)]
struct QueryAmplitudes {
    reflect: (Index, Index),
    transmit: (Index, Index),
}

impl QueryAmplitudes {
    #[inline]
    fn for_side(self, side: Side) -> (Index, Index) {
        match side {
            Side::Reflect => self.reflect,
            Side::Transmit => self.transmit,
        }
    }
}

#[derive(Debug, Clone, Copy)]
enum TreeEdgeKind {
    Interface { query_id: u32, side: Side },
    ScalarFixed { amp: f64 },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
enum TreeEdgeKeyKind {
    Interface { query_id: u32, side: u8 },
    ScalarFixed { amp_bits: u64 },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct TreeEdgeKey {
    parent: u32,
    rot_q: [i64; 4],
    kind: TreeEdgeKeyKind,
}

#[derive(Debug, Clone, Copy)]
struct TreeNode {
    parent: u32,
    rot: [[f64; 2]; 2],
    rot_is_identity: bool,
    kind: TreeEdgeKind,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct LeafKey {
    node_id: u32,
    rot_det_q: [i64; 4],
}

#[derive(Debug, Clone, Copy)]
struct DetectorLeaf {
    node_id: u32,
    rot_det: [[f64; 2]; 2],
    rot_det_is_identity: bool,
    total_area_factor: f64,
}

#[derive(Debug, Clone, Copy)]
struct CutLeaf {
    node_id: u32,
    total_area_factor: f64,
}

/// Reusable scratch workspace for [`PolarizedReweightTable::evaluate_with_workspace`]
/// so repeated design evaluations incur zero per-call heap allocations for the
/// prefix-tree Jones matrices and coating query table.
#[derive(Debug, Default, Clone)]
pub struct PolarizedReweightWorkspace {
    query_amps: Vec<QueryAmplitudes>,
    j_mats: Vec<[[Index; 2]; 2]>,
    m_mats: Vec<[[f64; 4]; 4]>,
}

impl PolarizedReweightWorkspace {
    /// Creates an empty reusable workspace (grows on demand).
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }
}

thread_local! {
    static THREAD_WS: RefCell<PolarizedReweightWorkspace> = RefCell::new(PolarizedReweightWorkspace::new());
}

/// Trace-once polarized prefix-tree handle for fast exact Jones/Stokes
/// re-weighting under arbitrary [`CoatingDesign`]s and [`SourcePolarization`]s.
#[derive(Debug, Clone)]
pub struct PolarizedReweightTable {
    input_power: f64,
    base_wavelength_nm: f64,
    is_dispersive: bool,
    nx: usize,
    ny: usize,
    extent_x: (f64, f64),
    extent_y: (f64, f64),
    /// Per-surface design-target metadata (`target_default[s]` for the whole
    /// surface, `target_regions[s][r]` for region `r`): whether a
    /// [`CoatingDesign`] may replace the coating there, and if not, why.
    target_default: Vec<DesignTarget>,
    target_regions: Vec<Vec<DesignTarget>>,
    queries: Vec<CoatingQuery>,
    /// Topological prefix tree (`nodes[0]` is virtual root with identity Jones).
    nodes: Vec<TreeNode>,
    /// Deduplicated detector leaves.
    leaves: Vec<DetectorLeaf>,
    /// Deduplicated cut-point terminal nodes (`energy_cutoff`, `max_depth`, or
    /// `max_interactions`) for exact per-design culled-tail bounding.
    cut_leaves: Vec<CutLeaf>,
    /// CSR cell overlaps per leaf.
    cell_offsets: Vec<usize>,
    cell_idx: Vec<u32>,
    cell_weight: Vec<f64>,
    stats: PolarizedReweightStats,
}

impl PolarizedReweightTable {
    /// Diagnostic counts (raw path events vs prefix-deduplicated tree nodes,
    /// unique queries, leaves, and cell entries).
    #[must_use]
    pub const fn stats(&self) -> PolarizedReweightStats {
        self.stats
    }

    /// Wavelength (nm) at which the base geometry was traced.
    #[must_use]
    pub const fn base_wavelength_nm(&self) -> f64 {
        self.base_wavelength_nm
    }

    /// Whether the traced scene has wavelength-dependent refractive indices or
    /// diffractive gratings.
    #[must_use]
    pub const fn is_dispersive(&self) -> bool {
        self.is_dispersive
    }

    /// Eyebox grid dimensions `(nx, ny)`.
    #[must_use]
    pub const fn grid_dims(&self) -> (usize, usize) {
        (self.nx, self.ny)
    }

    /// Eyebox `(extent_x, extent_y)` in detector local mm.
    #[must_use]
    pub const fn grid_extents(&self) -> ((f64, f64), (f64, f64)) {
        (self.extent_x, self.extent_y)
    }

    /// Validates `design` against the traced scene topology (surface/region
    /// bounds and interface coatability).
    fn validate_design(&self, design: &CoatingDesign) -> Result<()> {
        let n_surf = self.target_default.len();
        for (&rk, _) in design.iter() {
            if rk.surface >= n_surf {
                return Err(Error::InvalidParameter(format!(
                    "coating design references surface {} outside scene of {n_surf} surfaces",
                    rk.surface
                )));
            }
            match rk.region {
                None => match self.target_default[rk.surface] {
                    DesignTarget::Coating => {}
                    DesignTarget::IdealMirror => return Err(refuse_ideal_mirror(rk.surface, None)),
                    DesignTarget::NotAnInterface => {
                        return Err(Error::InvalidParameter(format!(
                            "coating design targets non-interface surface {} (would change geometry or non-coating interaction)",
                            rk.surface
                        )));
                    }
                },
                Some(r) => {
                    let regs = &self.target_regions[rk.surface];
                    if r >= regs.len() {
                        return Err(Error::InvalidParameter(format!(
                            "coating design references region {r} on surface {} (has {} regions)",
                            rk.surface,
                            regs.len()
                        )));
                    }
                    match regs[r] {
                        DesignTarget::Coating => {}
                        DesignTarget::IdealMirror => return Err(refuse_ideal_mirror(rk.surface, Some(r))),
                        DesignTarget::NotAnInterface => {
                            return Err(Error::InvalidParameter(format!(
                                "coating design targets non-interface region ({}, {r}) (e.g. diffractive, absorbing, or pass-through)",
                                rk.surface
                            )));
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Evaluates every unique [`CoatingQuery`] at `wavelength_nm` under
    /// `design` into `out`, checking for symmetric topology-breaking changes
    /// (TIR → transmission, opaque → transmission, AR/zero-R → reflection).
    fn eval_queries_into(
        &self,
        design: &CoatingDesign,
        wavelength_nm: f64,
        out: &mut Vec<QueryAmplitudes>,
    ) -> Result<()> {
        if !(wavelength_nm.is_finite() && wavelength_nm > 0.0) {
            return Err(Error::InvalidParameter(format!(
                "wavelength_nm must be positive and finite, got {wavelength_nm}"
            )));
        }
        out.clear();
        if out.capacity() < self.queries.len() {
            out.reserve(self.queries.len() - out.capacity());
        }
        for q in &self.queries {
            let override_coating = design.get(q.surface, q.region);
            let active_coating = override_coating.or(q.base_coating.as_deref());

            // An uncoated ideal reflector answers with its own branch weight and
            // no interface's phase — the same rule a polarized trace follows in
            // `taffeta_core::polarization::branch_amplitudes`. `Reflective` has
            // no media to ask, so the bare interface's `r_s`, `r_p` at this hit
            // are a *window's*, and a mirror between glass and air is not a
            // window: reading Fresnel there delivers the reflection of a glass
            // face (2 % of the power at 22.5°), not the mirror's own `√weight`.
            // The equal-index case this used to be narrowed to is only the one
            // where Fresnel happens to say `r = 0`. A mirror that *has* a
            // coating still takes the coating's amplitudes below, which is
            // where a partial mirror's reflectivity comes from; `validate_design`
            // refuses a coating design on an uncoated ideal mirror, so no
            // override can reach this arm.
            if active_coating.is_none() && q.interaction_kind == InteractionKind::Reflect {
                let amp = Index::new(q.weight.max(0.0).sqrt(), 0.0);
                out.push(QueryAmplitudes {
                    reflect: (amp, amp),
                    transmit: (amp, amp),
                });
                continue;
            }

            let (reflect, transmit) = if let Some(coating) = active_coating {
                let mut given = None;
                let power = coating.answer(q.cos_i, wavelength_nm, q.n1, q.n2, q.front_face, &mut given);
                if !(power.rs.is_finite() && power.rp.is_finite() && power.ts.is_finite() && power.tp.is_finite()) {
                    return Err(Error::InvalidParameter(format!(
                        "coating on surface {} region {:?} returned non-finite power at cos_i={:.6}, λ={wavelength_nm} nm",
                        q.surface, q.region, q.cos_i
                    )));
                }
                // Symmetric topology check: refuse any coating override that
                // introduces a branch kind (reflection or transmission) that
                // was never traced at this stored query.
                if override_coating.is_some() {
                    let t_max = power.ts.max(power.tp);
                    let r_max = power.rs.max(power.rp);
                    if q.has_tir && t_max > 1e-12 {
                        return Err(Error::InvalidParameter(format!(
                            "coating on surface {} region {:?} turns TIR (cos_i={:.6}, λ={wavelength_nm} nm) into partial transmission (Ts={:.3e}, Tp={:.3e}); branch topology changed",
                            q.surface, q.region, q.cos_i, power.ts, power.tp
                        )));
                    }
                    if !q.has_transmitted && t_max > 1e-12 {
                        return Err(Error::InvalidParameter(format!(
                            "coating on surface {} region {:?} introduces transmission (Ts={:.3e}, Tp={:.3e}) where no transmitted branch was traced; branch topology changed",
                            q.surface, q.region, power.ts, power.tp
                        )));
                    }
                    if !q.has_reflected && r_max > 1e-12 {
                        return Err(Error::InvalidParameter(format!(
                            "coating on surface {} region {:?} introduces reflection (Rs={:.3e}, Rp={:.3e}) where no reflected branch was traced; branch topology changed",
                            q.surface, q.region, power.rs, power.rp
                        )));
                    }
                }
                if let Some(amps) = given {
                    let r_pair =
                        normalize_channel_pair(amps.rs, amps.rp, power.rs, power.rp, q.interaction_kind, Side::Reflect);
                    let t_pair = normalize_channel_pair(
                        amps.ts,
                        amps.tp,
                        power.ts,
                        power.tp,
                        q.interaction_kind,
                        Side::Transmit,
                    );
                    (r_pair, t_pair)
                } else {
                    // Coating with no complex amplitudes (e.g. IdealCoating):
                    // scalar sqrt(weight) on both s and p channels, matching
                    // `branch_amplitudes`. Total reflection has the weight one
                    // whatever power split the coating states.
                    let r = if q.has_tir { 1.0 } else { power.r().max(0.0) };
                    let r_amp = Index::new(r.sqrt(), 0.0);
                    let t_amp = Index::new(power.t().max(0.0).sqrt(), 0.0);
                    ((r_amp, r_amp), (t_amp, t_amp))
                }
            } else {
                // Bare Fresnel interface.
                let (amps, power) = fresnel::amplitudes_and_power(q.n1, q.n2, q.cos_i);
                let r_pair =
                    normalize_channel_pair(amps.rs, amps.rp, power.rs, power.rp, q.interaction_kind, Side::Reflect);
                let t_pair =
                    normalize_channel_pair(amps.ts, amps.tp, power.ts, power.tp, q.interaction_kind, Side::Transmit);
                (r_pair, t_pair)
            };

            out.push(QueryAmplitudes { reflect, transmit });
        }
        Ok(())
    }

    /// Evaluates `design` for `source` polarization at `wavelength_nm` without
    /// retracing any geometry, reusing a thread-local scratch workspace so
    /// repeated evaluations incur zero per-call prefix-buffer allocations.
    ///
    /// Uses the prefix-deduplicated tree (one 2×2 diagonal-times-rotation
    /// multiply per tree edge) and 2×2 coherency-matrix transport `C' = J C J†`
    /// at the detector leaves.
    ///
    /// `wavelength_nm` is that of the coatings. Directions, and the absorption of
    /// the media if the trace had it, stay those of
    /// [`Self::base_wavelength_nm`]; where they differ between wavelengths,
    /// [`Self::is_dispersive`] is set and [`SpectralPolarizedReweightTable`] is
    /// the one to use.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `source` is invalid, `wavelength_nm` is
    /// not positive, `design` targets an invalid/non-interface region or an
    /// uncoated ideal mirror (there is no coating there to vary), or a coating
    /// introduces a branch kind that was not traced.
    pub fn evaluate(
        &self,
        design: &CoatingDesign,
        source: SourcePolarization,
        wavelength_nm: f64,
    ) -> Result<PolarizedReweightResult> {
        THREAD_WS.with(|cell| {
            let mut ws = cell.borrow_mut();
            self.evaluate_with_workspace(design, source, wavelength_nm, &mut ws)
        })
    }

    /// Evaluates `design` using an explicit reusable [`PolarizedReweightWorkspace`]
    /// so repeated calls avoid all prefix-tree scratch allocations.
    ///
    /// # Errors
    /// Same validation errors as [`Self::evaluate`].
    pub fn evaluate_with_workspace(
        &self,
        design: &CoatingDesign,
        source: SourcePolarization,
        wavelength_nm: f64,
        ws: &mut PolarizedReweightWorkspace,
    ) -> Result<PolarizedReweightResult> {
        source.validate()?;
        self.validate_design(design)?;
        self.eval_queries_into(design, wavelength_nm, &mut ws.query_amps)?;

        // 1. Propagate 2×2 Jones matrices in topological order over the prefix tree.
        let n_nodes = self.nodes.len();
        if ws.j_mats.len() < n_nodes {
            ws.j_mats.resize(n_nodes, IDENTITY_2X2);
        }
        ws.j_mats[0] = IDENTITY_2X2;
        let query_amps = &ws.query_amps;
        let j_mats = &mut ws.j_mats;
        for i in 1..n_nodes {
            let node = &self.nodes[i];
            let jp = j_mats[node.parent as usize];
            let t = if node.rot_is_identity {
                jp
            } else {
                mul_real_complex_2x2(node.rot, jp)
            };
            let (amp_s, amp_p) = match node.kind {
                TreeEdgeKind::Interface { query_id, side } => query_amps[query_id as usize].for_side(side),
                TreeEdgeKind::ScalarFixed { amp } => (Index::new(amp, 0.0), Index::new(amp, 0.0)),
            };
            j_mats[i] = scale_rows_2x2(amp_s, amp_p, t);
        }

        // 2. Apply leaf detector rotations, source polarization, scatter to cells,
        //    and sum the exact culled-tail power bound across all cut points.
        Ok(self.accumulate_leaves(&j_mats[..n_nodes], source))
    }

    /// Reference/benchmark evaluator using 4×4 real Mueller matrices along the
    /// prefix tree instead of 2×2 complex Jones + coherency matrix, reusing
    /// thread-local scratch so the comparison against [`Self::evaluate`] is fair.
    ///
    /// # Errors
    /// Same validation errors as [`Self::evaluate`].
    pub fn evaluate_mueller(
        &self,
        design: &CoatingDesign,
        source: SourcePolarization,
        wavelength_nm: f64,
    ) -> Result<PolarizedReweightResult> {
        source.validate()?;
        self.validate_design(design)?;

        let s_in = match source {
            SourcePolarization::Jones(jv) => scale_stokes(jv.stokes(), self.input_power),
            SourcePolarization::Stokes(s) => scale_stokes(s, self.input_power),
            SourcePolarization::Unpolarized => Stokes {
                s0: self.input_power,
                s1: 0.0,
                s2: 0.0,
                s3: 0.0,
            },
        };

        THREAD_WS.with(|cell| {
            let mut ws_guard = cell.borrow_mut();
            let ws = &mut *ws_guard;
            self.eval_queries_into(design, wavelength_nm, &mut ws.query_amps)?;

            let n_nodes = self.nodes.len();
            if ws.m_mats.len() < n_nodes {
                ws.m_mats.resize(n_nodes, IDENTITY_4X4);
            }
            ws.m_mats[0] = IDENTITY_4X4;
            let query_amps = &ws.query_amps;
            let m_mats = &mut ws.m_mats;
            for i in 1..n_nodes {
                let node = &self.nodes[i];
                let mp = m_mats[node.parent as usize];
                let (amp_s, amp_p) = match node.kind {
                    TreeEdgeKind::Interface { query_id, side } => query_amps[query_id as usize].for_side(side),
                    TreeEdgeKind::ScalarFixed { amp } => (Index::new(amp, 0.0), Index::new(amp, 0.0)),
                };
                let j_step = if node.rot_is_identity {
                    [[amp_s, Index::new(0.0, 0.0)], [Index::new(0.0, 0.0), amp_p]]
                } else {
                    [
                        [amp_s * node.rot[0][0], amp_s * node.rot[0][1]],
                        [amp_p * node.rot[1][0], amp_p * node.rot[1][1]],
                    ]
                };
                let m_step = jones_to_mueller(j_step);
                m_mats[i] = mul_4x4(m_step, mp);
            }

            let n_cells = self.nx * self.ny;
            let mut stokes_map = vec![Stokes::default(); n_cells];
            let mut total_stokes = Stokes::default();

            for (l_idx, leaf) in self.leaves.iter().enumerate() {
                let m_leaf = if leaf.rot_det_is_identity {
                    m_mats[leaf.node_id as usize]
                } else {
                    let m_rot = jones_to_mueller([
                        [Index::new(leaf.rot_det[0][0], 0.0), Index::new(leaf.rot_det[0][1], 0.0)],
                        [Index::new(leaf.rot_det[1][0], 0.0), Index::new(leaf.rot_det[1][1], 0.0)],
                    ]);
                    mul_4x4(m_rot, m_mats[leaf.node_id as usize])
                };
                let st = apply_mueller(m_leaf, s_in);
                total_stokes.add(&scale_stokes(st, leaf.total_area_factor));
                let c0 = self.cell_offsets[l_idx];
                let c1 = self.cell_offsets[l_idx + 1];
                for idx in c0..c1 {
                    stokes_map[self.cell_idx[idx] as usize].add(&scale_stokes(st, self.cell_weight[idx]));
                }
            }

            let mut culled_power_bound = 0.0_f64;
            for cut in &self.cut_leaves {
                let st = apply_mueller(m_mats[cut.node_id as usize], s_in);
                culled_power_bound += st.s0 * cut.total_area_factor;
            }

            Ok(finish_polarized_result(
                stokes_map,
                total_stokes,
                self.input_power,
                culled_power_bound,
                self.nx,
                self.ny,
            ))
        })
    }

    /// Reference/benchmark evaluator that walks every leaf's (and cut-point's)
    /// full path from root without reusing cached prefix products, to measure
    /// the speedup of prefix-tree deduplication.
    ///
    /// # Errors
    /// Same validation errors as [`Self::evaluate`].
    pub fn evaluate_without_prefix_cache(
        &self,
        design: &CoatingDesign,
        source: SourcePolarization,
        wavelength_nm: f64,
    ) -> Result<PolarizedReweightResult> {
        source.validate()?;
        self.validate_design(design)?;
        let mut query_amps = Vec::new();
        self.eval_queries_into(design, wavelength_nm, &mut query_amps)?;

        let n_cells = self.nx * self.ny;
        let mut stokes_map = vec![Stokes::default(); n_cells];
        let mut total_stokes = Stokes::default();
        let mut path_buf: Vec<u32> = Vec::with_capacity(64);

        let eval_node_uncached = |node_id: u32, buf: &mut Vec<u32>| -> [[Index; 2]; 2] {
            buf.clear();
            let mut cur = node_id;
            while cur != 0 {
                buf.push(cur);
                cur = self.nodes[cur as usize].parent;
            }
            let mut j = IDENTITY_2X2;
            for &nid in buf.iter().rev() {
                let node = &self.nodes[nid as usize];
                let t = if node.rot_is_identity {
                    j
                } else {
                    mul_real_complex_2x2(node.rot, j)
                };
                let (amp_s, amp_p) = match node.kind {
                    TreeEdgeKind::Interface { query_id, side } => query_amps[query_id as usize].for_side(side),
                    TreeEdgeKind::ScalarFixed { amp } => (Index::new(amp, 0.0), Index::new(amp, 0.0)),
                };
                j = scale_rows_2x2(amp_s, amp_p, t);
            }
            j
        };

        for (l_idx, leaf) in self.leaves.iter().enumerate() {
            let mut j = eval_node_uncached(leaf.node_id, &mut path_buf);
            if !leaf.rot_det_is_identity {
                j = mul_real_complex_2x2(leaf.rot_det, j);
            }
            let st = apply_source_jones(j, source, self.input_power);
            total_stokes.add(&scale_stokes(st, leaf.total_area_factor));
            let c0 = self.cell_offsets[l_idx];
            let c1 = self.cell_offsets[l_idx + 1];
            for idx in c0..c1 {
                stokes_map[self.cell_idx[idx] as usize].add(&scale_stokes(st, self.cell_weight[idx]));
            }
        }

        let mut culled_power_bound = 0.0_f64;
        for cut in &self.cut_leaves {
            let j = eval_node_uncached(cut.node_id, &mut path_buf);
            culled_power_bound += apply_source_jones_power(j, source, self.input_power) * cut.total_area_factor;
        }

        Ok(finish_polarized_result(
            stokes_map,
            total_stokes,
            self.input_power,
            culled_power_bound,
            self.nx,
            self.ny,
        ))
    }

    fn accumulate_leaves(&self, j_mats: &[[[Index; 2]; 2]], source: SourcePolarization) -> PolarizedReweightResult {
        let n_cells = self.nx * self.ny;
        let mut stokes_map = vec![Stokes::default(); n_cells];
        let mut total_stokes = Stokes::default();

        for (l_idx, leaf) in self.leaves.iter().enumerate() {
            let j_node = j_mats[leaf.node_id as usize];
            let j = if leaf.rot_det_is_identity {
                j_node
            } else {
                mul_real_complex_2x2(leaf.rot_det, j_node)
            };
            let st = apply_source_jones(j, source, self.input_power);
            total_stokes.add(&scale_stokes(st, leaf.total_area_factor));
            let c0 = self.cell_offsets[l_idx];
            let c1 = self.cell_offsets[l_idx + 1];
            for idx in c0..c1 {
                stokes_map[self.cell_idx[idx] as usize].add(&scale_stokes(st, self.cell_weight[idx]));
            }
        }

        let mut culled_power_bound = 0.0_f64;
        for cut in &self.cut_leaves {
            culled_power_bound += apply_source_jones_power(j_mats[cut.node_id as usize], source, self.input_power)
                * cut.total_area_factor;
        }

        finish_polarized_result(
            stokes_map,
            total_stokes,
            self.input_power,
            culled_power_bound,
            self.nx,
            self.ny,
        )
    }

    /// Evaluates `design` across a discrete `(wavelength_nm, weight)` set in
    /// parallel using `rayon`, reducing in deterministic sample order so
    /// results are bit-identical across 1 / 4 / 8 threads.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `samples` is empty, if the table was
    /// traced on a dispersive scene (use [`SpectralPolarizedReweightTable`]
    /// instead), or if [`Self::evaluate`] fails at any wavelength.
    pub fn evaluate_spectral(
        &self,
        design: &CoatingDesign,
        source: SourcePolarization,
        samples: &[(f64, f64)],
        observer: Observer,
        colour_config: &ColourReportConfig,
    ) -> Result<SpectralReweightResult> {
        if samples.is_empty() {
            return Err(Error::InvalidParameter(
                "spectral evaluation requires at least one (wavelength_nm, weight) sample".into(),
            ));
        }
        if self.is_dispersive {
            return Err(Error::InvalidParameter(
                "single-wavelength PolarizedReweightTable cannot evaluate a spectrum on a dispersive scene; use SpectralPolarizedReweightTable".into(),
            ));
        }
        let per_wl: Vec<(f64, f64, PolarizedReweightResult)> = samples
            .par_iter()
            .map(|&(wl, w)| {
                let res = self.evaluate(design, source, wl)?;
                Ok((wl, w, res))
            })
            .collect::<Result<Vec<_>>>()?;

        assemble_spectral_result(
            &per_wl,
            self.input_power,
            self.nx,
            self.ny,
            self.extent_x,
            self.extent_y,
            observer,
            colour_config,
            false,
        )
    }
}

/// Spectral polarized re-weighting handle over a discrete `(wavelength_nm, weight)`
/// quadrature set.
///
/// For non-dispersive scenes, traces geometry **once** and shares one
/// [`PolarizedReweightTable`] across all wavelengths. For dispersive scenes
/// (wavelength-dependent glass or gratings), traces once per wavelength in
/// parallel and sets [`Self::traced_per_wavelength`] to `true`.
#[derive(Debug, Clone)]
pub struct SpectralPolarizedReweightTable {
    samples: Vec<(f64, f64)>,
    inner: SpectralReweightInner,
}

#[derive(Debug, Clone)]
enum SpectralReweightInner {
    NonDispersive(Box<PolarizedReweightTable>),
    Dispersive(Vec<PolarizedReweightTable>),
}

impl SpectralPolarizedReweightTable {
    /// Whether geometry was traced once per wavelength (`true` for dispersive
    /// scenes, `false` when one trace was shared across all wavelengths).
    #[must_use]
    pub const fn traced_per_wavelength(&self) -> bool {
        matches!(self.inner, SpectralReweightInner::Dispersive(_))
    }

    /// Discrete `(wavelength_nm, weight)` quadrature samples stored in this
    /// table.
    #[must_use]
    pub fn samples(&self) -> &[(f64, f64)] {
        &self.samples
    }

    /// Evaluates `design` across the stored wavelength set in parallel using
    /// `rayon`, reducing deterministically in sample order (bit-identical across
    /// 1 / 4 / 8 threads).
    ///
    /// # Errors
    /// Propagates validation or evaluation errors from
    /// [`PolarizedReweightTable::evaluate`].
    pub fn evaluate(
        &self,
        design: &CoatingDesign,
        source: SourcePolarization,
        observer: Observer,
        colour_config: &ColourReportConfig,
    ) -> Result<SpectralReweightResult> {
        match &self.inner {
            SpectralReweightInner::NonDispersive(table) => {
                table.evaluate_spectral(design, source, &self.samples, observer, colour_config)
            }
            SpectralReweightInner::Dispersive(tables) => {
                let per_wl: Vec<(f64, f64, PolarizedReweightResult)> = self
                    .samples
                    .par_iter()
                    .zip(tables.par_iter())
                    .map(|(&(wl, w), table)| {
                        let res = table.evaluate(design, source, wl)?;
                        Ok((wl, w, res))
                    })
                    .collect::<Result<Vec<_>>>()?;

                let first = &tables[0];
                assemble_spectral_result(
                    &per_wl,
                    first.input_power,
                    first.nx,
                    first.ny,
                    first.extent_x,
                    first.extent_y,
                    observer,
                    colour_config,
                    true,
                )
            }
        }
    }
}

// ============================================================================
// BeamTracer entry points for M1c
// ============================================================================

impl BeamTracer<'_> {
    /// Traces `launch` once with signature preservation (using
    /// [`MergePolicy::Signature`] if the tracer's current policy does not
    /// preserve signatures) and builds a merged [`ScalarReweightTable`] over
    /// the eyebox grid.
    ///
    /// # Errors
    /// Propagates [`BeamTracer::trace_field`] and
    /// [`ScalarReweightTable::from_beam_result`] errors.
    pub fn trace_scalar_reweight(
        &self,
        launch: &BeamLaunch,
        extent_x: (f64, f64),
        extent_y: (f64, f64),
        nx: usize,
        ny: usize,
    ) -> Result<ScalarReweightTable> {
        validate_grid(extent_x, extent_y, nx, ny)?;
        let res = if self.config.merge.tracks_signature() && !self.config.polarized {
            self.trace_field(launch)?
        } else {
            let mut cfg: BeamConfig = self.config.clone();
            cfg.polarized = false;
            if !cfg.merge.tracks_signature() {
                cfg.merge = MergePolicy::Signature;
            }
            let tracer = BeamTracer::new(self.scene, &cfg)?;
            tracer.trace_field(launch)?
        };
        Ok(ScalarReweightTable::from_beam_result(&res, extent_x, extent_y, nx, ny)?.with_scene_meta(self.scene))
    }

    /// Traces `launch` once through the planar scene and builds a
    /// prefix-deduplicated [`PolarizedReweightTable`] over the eyebox grid.
    ///
    /// Branch survival during the trace-once pass uses unpolarized branch
    /// weights so both `s` and `p` polarization channels are retained
    /// symmetrically, even near Brewster's angle.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if grid dimensions/extents are invalid or a
    /// material returns a non-finite refractive index.
    pub fn trace_polarized_reweight(
        &self,
        launch: &BeamLaunch,
        extent_x: (f64, f64),
        extent_y: (f64, f64),
        nx: usize,
        ny: usize,
    ) -> Result<PolarizedReweightTable> {
        validate_grid(extent_x, extent_y, nx, ny)?;
        let cfg = self.config;
        let abs_cutoff = cfg.energy_cutoff * launch.power;

        let loss = self.bulk_loss(launch.wavelength_nm)?;
        // The loss is part of the table and belongs to one wavelength.
        let is_dispersive = loss.is_some() || scene_is_dispersive(self.scene, &[launch.wavelength_nm, 450.0, 650.0]);
        let (target_default, target_regions) = scene_coatability(self.scene);

        #[allow(clippy::cast_precision_loss)]
        let dx = (extent_x.1 - extent_x.0) / nx as f64;
        #[allow(clippy::cast_precision_loss)]
        let dy = (extent_y.1 - extent_y.0) / ny as f64;
        let inv_dx = 1.0 / dx;
        let inv_dy = 1.0 / dy;

        struct ReweightBeam {
            polygon: Vec<Vec3>,
            holes: Vec<Vec<Vec3>>,
            direction: Vec3,
            wavelength_nm: f64,
            power: f64,
            slope: [f64; 2],
            area_factor: f64,
            depth: u32,
            from: Option<usize>,
            node_id: u32,
            /// Outgoing transverse basis `(s_hat, p_hat)` of the parent step,
            /// or `None` at launch (resolved in the first hit's `(s, p_in)`).
            out_basis: Option<(Vec3, Vec3)>,
        }

        let mut query_map: HashMap<CoatingQueryKey, u32> = HashMap::new();
        let mut queries: Vec<CoatingQuery> = Vec::new();

        let mut node_map: HashMap<TreeEdgeKey, u32> = HashMap::new();
        let mut nodes: Vec<TreeNode> = vec![TreeNode {
            parent: 0,
            rot: [[1.0, 0.0], [0.0, 1.0]],
            rot_is_identity: true,
            kind: TreeEdgeKind::ScalarFixed { amp: 1.0 },
        }];

        let mut leaf_map: HashMap<LeafKey, usize> = HashMap::new();
        let mut leaves: Vec<DetectorLeaf> = Vec::new();
        let mut leaf_cells: Vec<HashMap<u32, f64>> = Vec::new();

        let mut cut_map: HashMap<u32, usize> = HashMap::new();
        let mut cut_leaves: Vec<CutLeaf> = Vec::new();
        let mut record_cut = |node_id: u32, area_factor: f64| {
            if area_factor <= 0.0 {
                return;
            }
            if let Some(&idx) = cut_map.get(&node_id) {
                cut_leaves[idx].total_area_factor += area_factor;
            } else {
                let idx = cut_leaves.len();
                cut_map.insert(node_id, idx);
                cut_leaves.push(CutLeaf {
                    node_id,
                    total_area_factor: area_factor,
                });
            }
        };

        let mut raw_detector_beams = 0_usize;
        let mut total_path_events = 0_usize;
        let mut interactions = 0_usize;
        let mut branches: Vec<Branch> = Vec::with_capacity(8);

        let mut stack: Vec<ReweightBeam> = vec![ReweightBeam {
            polygon: launch.polygon.clone(),
            holes: launch.holes.clone(),
            direction: launch.direction,
            wavelength_nm: launch.wavelength_nm,
            power: launch.power,
            slope: [0.0; 2],
            area_factor: 1.0,
            depth: 0,
            from: None,
            node_id: 0,
            out_basis: None,
        }];

        while let Some(beam) = stack.pop() {
            if beam.power < abs_cutoff || beam.depth > cfg.max_depth || interactions >= cfg.max_interactions {
                record_cut(beam.node_id, beam.area_factor);
                continue;
            }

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

            for piece in prop.pieces {
                let arrival = run
                    .as_ref()
                    .map_or(Arrival::CLEAR, |run| run.arrive(self.scene, &piece));
                let piece_share = piece.area_fraction * arrival.kept;
                let piece_power = beam.power * piece_share;
                if piece_power <= 0.0 {
                    continue;
                }
                let piece_af = beam.area_factor * piece_share;
                if interactions >= cfg.max_interactions {
                    record_cut(beam.node_id, piece_af);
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

                let coating_ref = surface.interaction.coating().or(surface.coating.as_deref());
                let ctx =
                    Context::new(local_dir, &local_hit, n1, n2, beam.wavelength_nm, coating_ref).with_amplitudes();

                branches.clear();
                surface.interaction.interact(&ctx, &mut branches);
                interactions += 1;

                let global_normal = surface.frame.to_global_direction(local_normal).normalize();
                let basis_in = sp_basis_of_unit(&beam.direction, &global_normal);
                let in_basis = beam.out_basis.unwrap_or(basis_in);
                let kind = surface.interaction.kind_at(&local_hit.point);

                let cos_i = ctx.cos_i();
                let has_tir = branches
                    .iter()
                    .any(|b| b.kind == BranchKind::TotalInternalReflection && b.weight > 0.0);
                let has_reflected = branches.iter().any(|b| {
                    matches!(b.kind, BranchKind::Reflected | BranchKind::TotalInternalReflection) && b.weight > 0.0
                });
                let has_transmitted = branches
                    .iter()
                    .any(|b| matches!(b.kind, BranchKind::Refracted | BranchKind::Transmitted) && b.weight > 0.0);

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

                let mut carried = 0.0_f64;
                for branch in &branches {
                    let child_power = piece_power * branch.weight;
                    carried += child_power;
                    if child_power <= 0.0 {
                        continue;
                    }
                    let is_cut = child_power < abs_cutoff || beam.depth + 1 > cfg.max_depth;

                    let out_dir = surface.frame.to_global_direction(branch.direction).normalize();
                    let amplitudes = branch_amplitudes(&ctx, branch, kind);
                    let pair_in = turning_pair(&basis_in, &out_dir);
                    let p_leave = p_out_of_unit(&pair_in.0, &out_dir, amplitudes.side);
                    let rot = real_basis_rotation_2x2(in_basis, pair_in);
                    let rot_q = quantize_rot(rot);

                    let is_iface = !matches!(kind, InteractionKind::Diffract | InteractionKind::Absorb)
                        && matches!(
                            branch.kind,
                            BranchKind::Refracted | BranchKind::Reflected | BranchKind::TotalInternalReflection
                        );

                    let (edge_kind, edge_key_kind) = if is_iface {
                        let qk = CoatingQueryKey {
                            surface: id,
                            region: piece.region_index,
                            cos_i_q: quantize_f64(cos_i),
                            front_face,
                            n1_re_bits: norm_zero_bits(n1.re),
                            n1_im_bits: norm_zero_bits(n1.im),
                            n2_re_bits: norm_zero_bits(n2.re),
                            n2_im_bits: norm_zero_bits(n2.im),
                        };
                        let q_id = if let Some(&existing) = query_map.get(&qk) {
                            let q = &mut queries[existing as usize];
                            q.has_tir |= has_tir;
                            q.has_reflected |= has_reflected;
                            q.has_transmitted |= has_transmitted;
                            existing
                        } else {
                            let base_coating = resolve_base_coating(surface, piece.region_index);
                            #[allow(clippy::cast_possible_truncation)]
                            let next = queries.len() as u32;
                            query_map.insert(qk, next);
                            queries.push(CoatingQuery {
                                surface: id,
                                region: piece.region_index,
                                cos_i,
                                front_face,
                                n1,
                                n2,
                                base_coating,
                                interaction_kind: kind,
                                weight: branch.weight,
                                has_tir,
                                has_reflected,
                                has_transmitted,
                            });
                            next
                        };
                        let side_u8 = u8::from(amplitudes.side == Side::Reflect);
                        (
                            TreeEdgeKind::Interface {
                                query_id: q_id,
                                side: amplitudes.side,
                            },
                            TreeEdgeKeyKind::Interface {
                                query_id: q_id,
                                side: side_u8,
                            },
                        )
                    } else {
                        let amp = branch.weight.max(0.0).sqrt();
                        (
                            TreeEdgeKind::ScalarFixed { amp },
                            TreeEdgeKeyKind::ScalarFixed {
                                amp_bits: norm_zero_bits(amp),
                            },
                        )
                    };

                    let tk = TreeEdgeKey {
                        parent: beam.node_id,
                        rot_q,
                        kind: edge_key_kind,
                    };
                    let child_node_id = if let Some(&existing) = node_map.get(&tk) {
                        existing
                    } else {
                        #[allow(clippy::cast_possible_truncation)]
                        let next = nodes.len() as u32;
                        node_map.insert(tk, next);
                        nodes.push(TreeNode {
                            parent: beam.node_id,
                            rot,
                            rot_is_identity: is_identity_rot(rot),
                            kind: edge_kind,
                        });
                        next
                    };

                    if is_cut {
                        record_cut(child_node_id, piece_af);
                    } else {
                        stack.push(ReweightBeam {
                            polygon: world_outer.clone(),
                            holes: world_holes.clone(),
                            direction: out_dir,
                            wavelength_nm: beam.wavelength_nm,
                            power: child_power,
                            slope: arrival.slope,
                            area_factor: piece_af,
                            depth: beam.depth + 1,
                            from: Some(id),
                            node_id: child_node_id,
                            out_basis: Some((pair_in.0, p_leave)),
                        });
                    }
                }

                let removed = (piece_power - carried).max(0.0);
                if removed > 0.0 && scene_surface.role == SurfaceRole::Detector {
                    let removed_frac = if piece_power > 0.0 {
                        (removed / piece_power).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    let eff_af = piece_af * removed_frac;
                    raw_detector_beams += 1;
                    total_path_events += beam.depth as usize;

                    let rot_det = real_basis_rotation_2x2(in_basis, basis_in);
                    let lk = LeafKey {
                        node_id: beam.node_id,
                        rot_det_q: quantize_rot(rot_det),
                    };
                    let l_idx = if let Some(&existing) = leaf_map.get(&lk) {
                        existing
                    } else {
                        let next = leaves.len();
                        leaf_map.insert(lk, next);
                        leaves.push(DetectorLeaf {
                            node_id: beam.node_id,
                            rot_det,
                            rot_det_is_identity: is_identity_rot(rot_det),
                            total_area_factor: 0.0,
                        });
                        leaf_cells.push(HashMap::new());
                        next
                    };
                    leaves[l_idx].total_area_factor += eff_af;

                    let poly = piece.local_poly;
                    let area = poly.area();
                    if area > MIN_AREA {
                        let [bx0, bx1, by0, by1] = poly.bbox();
                        if bx1 > extent_x.0 && bx0 < extent_x.1 && by1 > extent_y.0 && by0 < extent_y.1 {
                            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                            let ix_start = (((bx0 - extent_x.0) * inv_dx).floor().max(0.0) as usize).min(nx);
                            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                            let ix_end = (((bx1 - extent_x.0) * inv_dx).ceil().max(0.0) as usize).min(nx);
                            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                            let iy_start = (((by0 - extent_y.0) * inv_dy).floor().max(0.0) as usize).min(ny);
                            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                            let iy_end = (((by1 - extent_y.0) * inv_dy).ceil().max(0.0) as usize).min(ny);

                            let decay = Decay::on(&poly, arrival.slope);
                            let factor_per_area = eff_af / decay.measure(&poly);
                            let cmap = &mut leaf_cells[l_idx];
                            for iy in iy_start..iy_end {
                                #[allow(clippy::cast_precision_loss)]
                                let cy0 = extent_y.0 + iy as f64 * dy;
                                let cy1 = cy0 + dy;
                                let row = iy * nx;
                                for ix in ix_start..ix_end {
                                    #[allow(clippy::cast_precision_loss)]
                                    let cx0 = extent_x.0 + ix as f64 * dx;
                                    let cx1 = cx0 + dx;
                                    let overlap = decay.rect_measure(&poly, cx0, cx1, cy0, cy1);
                                    if overlap > 0.0 {
                                        #[allow(clippy::cast_possible_truncation)]
                                        let cid = (row + ix) as u32;
                                        *cmap.entry(cid).or_insert(0.0) += factor_per_area * overlap;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        // Prune dead-end tree nodes that do not lead to any detector leaf or
        // cut-point terminal node, preserving topological order (`parent < child`).
        let mut alive = vec![false; nodes.len()];
        alive[0] = true;
        for leaf in &leaves {
            alive[leaf.node_id as usize] = true;
        }
        for cut in &cut_leaves {
            alive[cut.node_id as usize] = true;
        }
        for i in (1..nodes.len()).rev() {
            if alive[i] {
                alive[nodes[i].parent as usize] = true;
            }
        }
        let mut old_to_new = vec![0_u32; nodes.len()];
        let mut pruned_nodes: Vec<TreeNode> = Vec::with_capacity(nodes.len());
        for (old_idx, mut node) in nodes.into_iter().enumerate() {
            if alive[old_idx] {
                #[allow(clippy::cast_possible_truncation)]
                let new_idx = pruned_nodes.len() as u32;
                old_to_new[old_idx] = new_idx;
                if old_idx > 0 {
                    node.parent = old_to_new[node.parent as usize];
                }
                pruned_nodes.push(node);
            }
        }
        for leaf in &mut leaves {
            leaf.node_id = old_to_new[leaf.node_id as usize];
        }
        for cut in &mut cut_leaves {
            cut.node_id = old_to_new[cut.node_id as usize];
        }
        let nodes = pruned_nodes;

        // Pack per-leaf cell overlaps into flat CSR arrays.
        let mut cell_offsets = Vec::with_capacity(leaves.len() + 1);
        let mut cell_idx = Vec::new();
        let mut cell_weight = Vec::new();
        cell_offsets.push(0);
        for cmap in leaf_cells {
            let mut entries: Vec<(u32, f64)> = cmap.into_iter().collect();
            entries.sort_unstable_by_key(|&(c, _)| c);
            for (c, w) in entries {
                cell_idx.push(c);
                cell_weight.push(w);
            }
            cell_offsets.push(cell_idx.len());
        }

        let stats = PolarizedReweightStats {
            raw_detector_beams,
            total_path_events,
            tree_nodes: nodes.len().saturating_sub(1),
            unique_leaves: leaves.len(),
            cut_leaves: cut_leaves.len(),
            unique_queries: queries.len(),
            total_cell_entries: cell_idx.len(),
        };

        Ok(PolarizedReweightTable {
            input_power: launch.power,
            base_wavelength_nm: launch.wavelength_nm,
            is_dispersive,
            nx,
            ny,
            extent_x,
            extent_y,
            target_default,
            target_regions,
            queries,
            nodes,
            leaves,
            cut_leaves,
            cell_offsets,
            cell_idx,
            cell_weight,
            stats,
        })
    }

    /// Traces `launch` for spectral polarized re-weighting across `samples`
    /// (`(wavelength_nm, weight)` pairs, e.g. from
    /// [`SpectralSource::discrete_samples`](taffeta_core::sampling::SpectralSource::discrete_samples)).
    ///
    /// If the scene is non-dispersive across `samples`, geometry is traced
    /// **once** and shared across all wavelengths. If any medium or grating is
    /// dispersive, geometry is traced once per wavelength in parallel.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `samples` is empty or invalid, or
    /// propagates [`Self::trace_polarized_reweight`] errors.
    pub fn trace_polarized_reweight_spectral(
        &self,
        launch: &BeamLaunch,
        samples: &[(f64, f64)],
        extent_x: (f64, f64),
        extent_y: (f64, f64),
        nx: usize,
        ny: usize,
    ) -> Result<SpectralPolarizedReweightTable> {
        if samples.is_empty() {
            return Err(Error::InvalidParameter(
                "spectral re-weight table requires at least one (wavelength_nm, weight) sample".into(),
            ));
        }
        validate_grid(extent_x, extent_y, nx, ny)?;
        let wls: Vec<f64> = samples.iter().map(|&(wl, _)| wl).collect();
        // Absorption differs between wavelengths even where the indices do not.
        let mut dispersive = scene_is_dispersive(self.scene, &wls);
        for &wl in &wls {
            dispersive |= self.bulk_loss(wl)?.is_some();
        }

        let inner = if dispersive {
            let tables: Vec<PolarizedReweightTable> = samples
                .par_iter()
                .map(|&(wl, _)| {
                    let mut l = launch.clone();
                    l.wavelength_nm = wl;
                    self.trace_polarized_reweight(&l, extent_x, extent_y, nx, ny)
                })
                .collect::<Result<Vec<_>>>()?;
            SpectralReweightInner::Dispersive(tables)
        } else {
            let mut l = launch.clone();
            l.wavelength_nm = samples[0].0;
            let mut table = self.trace_polarized_reweight(&l, extent_x, extent_y, nx, ny)?;
            table.is_dispersive = false;
            SpectralReweightInner::NonDispersive(Box::new(table))
        };

        Ok(SpectralPolarizedReweightTable {
            samples: samples.to_vec(),
            inner,
        })
    }
}

// ============================================================================
// Internal math & helper functions
// ============================================================================

const IDENTITY_2X2: [[Index; 2]; 2] = [
    [Index::new(1.0, 0.0), Index::new(0.0, 0.0)],
    [Index::new(0.0, 0.0), Index::new(1.0, 0.0)],
];

const IDENTITY_4X4: [[f64; 4]; 4] = [
    [1.0, 0.0, 0.0, 0.0],
    [0.0, 1.0, 0.0, 0.0],
    [0.0, 0.0, 1.0, 0.0],
    [0.0, 0.0, 0.0, 1.0],
];

fn validate_grid(extent_x: (f64, f64), extent_y: (f64, f64), nx: usize, ny: usize) -> Result<()> {
    if nx == 0
        || ny == 0
        || !(extent_x.0.is_finite()
            && extent_x.1.is_finite()
            && extent_y.0.is_finite()
            && extent_y.1.is_finite()
            && extent_x.1 > extent_x.0
            && extent_y.1 > extent_y.0)
    {
        return Err(Error::InvalidParameter(format!(
            "invalid eyebox grid: nx={nx}, ny={ny}, extent_x={extent_x:?}, extent_y={extent_y:?}"
        )));
    }
    Ok(())
}

#[inline]
fn fast_powu(w: f64, exp: u32) -> f64 {
    match exp {
        0 => 1.0,
        1 => w,
        2 => w * w,
        3 => w * w * w,
        _ => {
            #[allow(clippy::cast_possible_wrap)]
            let e = exp as i32;
            w.powi(e)
        }
    }
}

#[inline]
fn quantize_f64(v: f64) -> i64 {
    #[allow(clippy::cast_possible_truncation)]
    let q = (v * QUANT_SCALE).round() as i64;
    q
}

#[inline]
fn quantize_rot(r: [[f64; 2]; 2]) -> [i64; 4] {
    [
        quantize_f64(r[0][0]),
        quantize_f64(r[0][1]),
        quantize_f64(r[1][0]),
        quantize_f64(r[1][1]),
    ]
}

#[inline]
fn norm_zero_bits(v: f64) -> u64 {
    if v == 0.0 { 0.0_f64.to_bits() } else { v.to_bits() }
}

#[inline]
fn real_basis_rotation_2x2(from: (Vec3, Vec3), to: (Vec3, Vec3)) -> [[f64; 2]; 2] {
    [
        [to.0.dot(&from.0), to.0.dot(&from.1)],
        [to.1.dot(&from.0), to.1.dot(&from.1)],
    ]
}

#[inline]
fn is_identity_rot(r: [[f64; 2]; 2]) -> bool {
    (r[0][0] - 1.0).abs() <= 1e-15 && r[0][1].abs() <= 1e-15 && r[1][0].abs() <= 1e-15 && (r[1][1] - 1.0).abs() <= 1e-15
}

#[inline]
fn mul_real_complex_2x2(r: [[f64; 2]; 2], j: [[Index; 2]; 2]) -> [[Index; 2]; 2] {
    [
        [
            j[0][0] * r[0][0] + j[1][0] * r[0][1],
            j[0][1] * r[0][0] + j[1][1] * r[0][1],
        ],
        [
            j[0][0] * r[1][0] + j[1][0] * r[1][1],
            j[0][1] * r[1][0] + j[1][1] * r[1][1],
        ],
    ]
}

#[inline]
fn scale_rows_2x2(amp_s: Index, amp_p: Index, t: [[Index; 2]; 2]) -> [[Index; 2]; 2] {
    [[amp_s * t[0][0], amp_s * t[0][1]], [amp_p * t[1][0], amp_p * t[1][1]]]
}

#[inline]
fn normalize_amp(amplitude: Index, power: f64) -> Index {
    let modulus = amplitude.re.hypot(amplitude.im);
    if !modulus.is_finite() {
        return Index::new(0.0, 0.0);
    }
    let target = if power.is_finite() { power.max(0.0).sqrt() } else { 0.0 };
    if modulus <= f64::MIN_POSITIVE || target == 0.0 {
        Index::new(target, 0.0)
    } else {
        amplitude * (target / modulus)
    }
}

#[inline]
fn normalize_channel_pair(
    raw_s: Index,
    raw_p: Index,
    p_s: f64,
    p_p: f64,
    kind: InteractionKind,
    side: Side,
) -> (Index, Index) {
    // An uncoated ideal `Reflect` mirror never reaches this normalisation: the
    // query loop answers it from the branch's own weight, which is the wider
    // rule `branch_amplitudes` now follows, so Fresnel's pair here is always a
    // real interface's (or a coating's). What is left is a *coated* reflector
    // whose coating reports no reflection at all while the trace carried a
    // reflected branch: its own weight is the answer, as before.
    if kind == InteractionKind::Reflect && side == Side::Reflect && p_s.max(p_p) <= 1e-12 {
        let one = Index::new(1.0, 0.0);
        return (one, one);
    }
    (normalize_amp(raw_s, p_s), normalize_amp(raw_p, p_p))
}

#[inline]
fn apply_source_jones(j: [[Index; 2]; 2], source: SourcePolarization, input_power: f64) -> Stokes {
    match source {
        SourcePolarization::Jones(jv) => {
            let es = j[0][0] * jv.ex + j[0][1] * jv.ey;
            let ep = j[1][0] * jv.ex + j[1][1] * jv.ey;
            scale_stokes(Stokes::from_sp(es, ep), input_power)
        }
        SourcePolarization::Unpolarized => {
            // Fast coherency formula for C_in = (input_power / 2) * I:
            // C_out = (input_power / 2) * J J†.
            let half = 0.5 * input_power;
            let p00 = half * (j[0][0].norm_sqr() + j[0][1].norm_sqr());
            let p11 = half * (j[1][0].norm_sqr() + j[1][1].norm_sqr());
            let p01 = (j[0][0] * j[1][0].conj() + j[0][1] * j[1][1].conj()) * half;
            Stokes {
                s0: (p00 + p11).max(0.0),
                s1: p00 - p11,
                s2: 2.0 * p01.re,
                s3: -2.0 * p01.im,
            }
        }
        SourcePolarization::Stokes(s_in) => transform_stokes(j, scale_stokes(s_in, input_power)),
    }
}

/// Fast scalar power (`Stokes::s0`) transmitted by `j` for `source`, used for
/// culled-tail bounding without computing `s1..s3`.
#[inline]
fn apply_source_jones_power(j: [[Index; 2]; 2], source: SourcePolarization, input_power: f64) -> f64 {
    match source {
        SourcePolarization::Jones(jv) => {
            let es = j[0][0] * jv.ex + j[0][1] * jv.ey;
            let ep = j[1][0] * jv.ex + j[1][1] * jv.ey;
            (es.norm_sqr() + ep.norm_sqr()) * input_power
        }
        SourcePolarization::Unpolarized => {
            0.5 * input_power * (j[0][0].norm_sqr() + j[0][1].norm_sqr() + j[1][0].norm_sqr() + j[1][1].norm_sqr())
        }
        SourcePolarization::Stokes(s_in) => transform_stokes(j, scale_stokes(s_in, input_power)).s0,
    }
}

fn finish_polarized_result(
    stokes_map: Vec<Stokes>,
    total_stokes: Stokes,
    input_power: f64,
    culled_power_bound: f64,
    nx: usize,
    ny: usize,
) -> PolarizedReweightResult {
    let power_map: Vec<f64> = stokes_map.iter().map(|s| s.s0).collect();
    let dop_map: Vec<f64> = stokes_map
        .iter()
        .map(|s| if s.s0 > 0.0 { s.degree_of_polarization() } else { 0.0 })
        .collect();
    let delivered = total_stokes.s0;
    let efficiency = if input_power > 0.0 {
        delivered / input_power
    } else {
        0.0
    };
    let uniformity = Uniformity::of(&power_map, nx, ny);
    PolarizedReweightResult {
        stokes_map,
        power_map,
        dop_map,
        total_stokes,
        delivered,
        efficiency,
        culled_power_bound,
        uniformity,
        nx,
        ny,
    }
}

/// Converts a 2×2 complex Jones matrix into its 4×4 real Mueller matrix via
/// the standard coherency transformation `M_{ab} = 1/2 Tr(σ_a J σ_b J†)`.
fn jones_to_mueller(j: [[Index; 2]; 2]) -> [[f64; 4]; 4] {
    let basis = [
        Stokes {
            s0: 1.0,
            s1: 0.0,
            s2: 0.0,
            s3: 0.0,
        },
        Stokes {
            s0: 0.0,
            s1: 1.0,
            s2: 0.0,
            s3: 0.0,
        },
        Stokes {
            s0: 0.0,
            s1: 0.0,
            s2: 1.0,
            s3: 0.0,
        },
        Stokes {
            s0: 0.0,
            s1: 0.0,
            s2: 0.0,
            s3: 1.0,
        },
    ];
    let mut m = [[0.0_f64; 4]; 4];
    for (col, &b) in basis.iter().enumerate() {
        let out = transform_stokes_raw(j, b);
        m[0][col] = out.s0;
        m[1][col] = out.s1;
        m[2][col] = out.s2;
        m[3][col] = out.s3;
    }
    m
}

/// Same as `transform_stokes` without clamping `s0 >= 0` (needed for Mueller
/// basis columns with `s0 = 0`).
#[inline]
fn transform_stokes_raw(j: [[Index; 2]; 2], s: Stokes) -> Stokes {
    let c00 = Index::new(0.5 * (s.s0 + s.s1), 0.0);
    let c11 = Index::new(0.5 * (s.s0 - s.s1), 0.0);
    let c01 = Index::new(0.5 * s.s2, -0.5 * s.s3);
    let c10 = c01.conj();

    let t00 = j[0][0] * c00 + j[0][1] * c10;
    let t01 = j[0][0] * c01 + j[0][1] * c11;
    let t10 = j[1][0] * c00 + j[1][1] * c10;
    let t11 = j[1][0] * c01 + j[1][1] * c11;

    let p00 = (t00 * j[0][0].conj() + t01 * j[0][1].conj()).re;
    let p11 = (t10 * j[1][0].conj() + t11 * j[1][1].conj()).re;
    let p01 = t00 * j[1][0].conj() + t01 * j[1][1].conj();

    Stokes {
        s0: p00 + p11,
        s1: p00 - p11,
        s2: 2.0 * p01.re,
        s3: -2.0 * p01.im,
    }
}

#[inline]
fn mul_4x4(a: [[f64; 4]; 4], b: [[f64; 4]; 4]) -> [[f64; 4]; 4] {
    let mut out = [[0.0_f64; 4]; 4];
    for i in 0..4 {
        for k in 0..4 {
            let aik = a[i][k];
            for j in 0..4 {
                out[i][j] += aik * b[k][j];
            }
        }
    }
    out
}

#[inline]
fn apply_mueller(m: [[f64; 4]; 4], s: Stokes) -> Stokes {
    let v = [s.s0, s.s1, s.s2, s.s3];
    let mut r = [0.0_f64; 4];
    for i in 0..4 {
        r[i] = m[i][0] * v[0] + m[i][1] * v[1] + m[i][2] * v[2] + m[i][3] * v[3];
    }
    Stokes {
        s0: r[0].max(0.0),
        s1: r[1],
        s2: r[2],
        s3: r[3],
    }
}

fn resolve_base_coating(surface: &taffeta_core::Surface, region: Option<usize>) -> Option<Arc<dyn Coating>> {
    if let Some(r_idx) = region
        && let Some((_, inter)) = surface.interaction.regions().get(r_idx)
        && let Some(c) = inter.coating_arc()
    {
        return Some(c);
    }
    surface.interaction.coating_arc().or_else(|| surface.coating.clone())
}

fn scene_is_dispersive(scene: &Scene, wavelengths_nm: &[f64]) -> bool {
    if wavelengths_nm.len() < 2 {
        return false;
    }
    let wl0 = wavelengths_nm[0];
    for s in scene.surfaces() {
        // Any diffractive grating is geometrically dispersive with λ.
        if s.surface.interaction.diffractive().is_some()
            || s.surface
                .interaction
                .regions()
                .iter()
                .any(|(_, inter)| inter.diffractive().is_some())
        {
            return true;
        }
        let (n1_0, n2_0) = s.media(true, wl0);
        for &wl in &wavelengths_nm[1..] {
            let (n1, n2) = s.media(true, wl);
            if (n1 - n1_0).norm() > 1e-12 || (n2 - n2_0).norm() > 1e-12 {
                return true;
            }
        }
    }
    false
}

/// Whether a [`CoatingDesign`] may replace the coating at a `(surface, region)`,
/// and if not, why.
///
/// A design is a statement about *a stack this face has*: every other kind of
/// design target is the scene's own coating, replaced and retraced, so the
/// table's answer is reachable by a scene. An uncoated ideal reflector is not
/// one of those.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum DesignTarget {
    /// A coating slot: the design variable is a stack this face carries.
    Coating,
    /// An uncoated ideal reflector — a mirror wall, or a bare `Reflective`
    /// interaction — whose reflection is its own `R = 1` and not a stack's, so
    /// there is no coating on the face for a design to replace.
    IdealMirror,
    /// Not an interface at all: a detector, a grating, an absorber, a
    /// pass-through, a thin lens.
    NotAnInterface,
}

/// The refusal a design gets for targeting an uncoated ideal mirror.
fn refuse_ideal_mirror(surface: usize, region: Option<usize>) -> Error {
    let what = region.map_or_else(|| format!("surface {surface}"), |r| format!("region ({surface}, {r})"));
    Error::InvalidParameter(format!(
        "coating design targets {what}, an uncoated ideal mirror: an ideal reflector has no coating to vary \
         (its R is 1 whatever the media, and Fresnel's pair at the hit is a window's, not the mirror's), so \
         give the face a stack first — use `WallBehaviour::CoatedMirror` or a `Coated(Reflective)` interaction"
    ))
}

fn scene_coatability(scene: &Scene) -> (Vec<DesignTarget>, Vec<Vec<DesignTarget>>) {
    // An ideal reflector with no coating anywhere is the one interface a design
    // cannot address: `Reflective` asks no medium and reads no stack, so its
    // branch answers `1` and a stack invented for it would not be the scene's —
    // there would be nothing to retrace the table's answer against. A *coated*
    // reflector is an ordinary coating slot.
    let is_ideal_mirror = |inter: &dyn taffeta_core::Interaction| {
        inter.kind() == InteractionKind::Reflect && inter.coating_arc().is_none()
    };
    let mut target_default = Vec::with_capacity(scene.len());
    let mut target_regions = Vec::with_capacity(scene.len());
    for s in scene.surfaces() {
        let is_coatable_kind = |k: InteractionKind| !matches!(k, InteractionKind::Absorb | InteractionKind::Diffract);
        let regs = s.surface.interaction.regions();
        if regs.is_empty() {
            let target = if s.role == SurfaceRole::Detector
                || s.surface.interaction.thin_lens_focal_length_mm().is_some()
                || !is_coatable_kind(s.surface.interaction.kind())
            {
                DesignTarget::NotAnInterface
            } else if is_ideal_mirror(&*s.surface.interaction) && s.surface.coating.is_none() {
                DesignTarget::IdealMirror
            } else {
                DesignTarget::Coating
            };
            target_default.push(target);
            target_regions.push(Vec::new());
        } else {
            target_default.push(if s.role == SurfaceRole::Detector {
                DesignTarget::NotAnInterface
            } else {
                DesignTarget::Coating
            });
            target_regions.push(
                regs.iter()
                    .map(|(_, inter)| {
                        if inter.thin_lens_focal_length_mm().is_some() || !is_coatable_kind(inter.kind()) {
                            DesignTarget::NotAnInterface
                        } else if is_ideal_mirror(&**inter) {
                            DesignTarget::IdealMirror
                        } else {
                            DesignTarget::Coating
                        }
                    })
                    .collect(),
            );
        }
    }
    (target_default, target_regions)
}

#[allow(clippy::too_many_arguments)]
fn assemble_spectral_result(
    per_wl: &[(f64, f64, PolarizedReweightResult)],
    input_power: f64,
    nx: usize,
    ny: usize,
    extent_x: (f64, f64),
    extent_y: (f64, f64),
    observer: Observer,
    colour_config: &ColourReportConfig,
    traced_per_wavelength: bool,
) -> Result<SpectralReweightResult> {
    let n_cells = nx * ny;
    let mut xyz = vec![[0.0_f64; 3]; n_cells];
    let mut power_map = vec![0.0_f64; n_cells];
    let mut total_xyz = [0.0_f64; 3];
    let mut delivered = 0.0_f64;
    let mut culled_power_bound = 0.0_f64;

    // Deterministic sequential sum over wavelengths (bit-identical across thread counts).
    for (wl, w, res) in per_wl {
        let c = cmf(observer, *wl);
        let ew_total = res.delivered * (*w);
        delivered += ew_total;
        culled_power_bound += res.culled_power_bound * (*w);
        total_xyz[0] += ew_total * c[0];
        total_xyz[1] += ew_total * c[1];
        total_xyz[2] += ew_total * c[2];

        for ((acc_xyz, acc_p), &cell_p) in xyz.iter_mut().zip(power_map.iter_mut()).zip(&res.power_map) {
            let ew = cell_p * (*w);
            *acc_p += ew;
            acc_xyz[0] += ew * c[0];
            acc_xyz[1] += ew * c[1];
            acc_xyz[2] += ew * c[2];
        }
    }

    let xyz_map = XyzMap::from_xyz(nx, ny, xyz).map_err(|e| Error::InvalidParameter(e.to_string()))?;
    let grid = MapGrid::new(extent_x, extent_y, nx, ny).map_err(|e| Error::InvalidParameter(e.to_string()))?;
    let in_grid_xyz = xyz_map.xyz.iter().fold([0.0_f64; 3], |mut acc, c| {
        acc[0] += c[0];
        acc[1] += c[1];
        acc[2] += c[2];
        acc
    });
    let outside_xyz = [
        (total_xyz[0] - in_grid_xyz[0]).max(0.0),
        (total_xyz[1] - in_grid_xyz[1]).max(0.0),
        (total_xyz[2] - in_grid_xyz[2]).max(0.0),
    ];
    let in_grid_energy: f64 = power_map.iter().sum();
    let outside_energy = (delivered - in_grid_energy).max(0.0);
    let colour_map = ColourMap::from_xyz_map(
        grid,
        xyz_map.clone(),
        outside_xyz,
        in_grid_energy,
        outside_energy,
        colour_config,
    )?;

    // Chroma-only ΔE00: normalise each lit cell's luminance Y to the reference
    // white's Y so lightness differences do not contribute.
    let ref_white = colour_map.summary.reference_xyz;
    let mut chroma_delta_e2000 = Vec::with_capacity(n_cells);
    let mut max_chroma_de = 0.0_f64;
    let mut sum_chroma_de = 0.0_f64;
    let mut lit_count = 0_usize;

    for (i, &c) in xyz_map.xyz.iter().enumerate() {
        if colour_map.excluded[i] || c[1] <= 0.0 || ref_white[1] <= 0.0 {
            chroma_delta_e2000.push(None);
        } else {
            let scale = ref_white[1] / c[1];
            let norm_c = [c[0] * scale, ref_white[1], c[2] * scale];
            let de = delta_e2000_xyz(norm_c, ref_white, ref_white);
            chroma_delta_e2000.push(Some(de));
            max_chroma_de = max_chroma_de.max(de);
            sum_chroma_de += de;
            lit_count += 1;
        }
    }

    #[allow(clippy::cast_precision_loss)]
    let mean_chroma_de = if lit_count > 0 {
        sum_chroma_de / lit_count as f64
    } else {
        0.0
    };

    let efficiency = if input_power > 0.0 {
        delivered / input_power
    } else {
        0.0
    };
    let uniformity = Uniformity::of(&power_map, nx, ny);
    let max_delta_uv_prime = colour_map.summary.max_delta_uv_prime;
    let mean_delta_uv_prime = colour_map.summary.mean_delta_uv_prime;

    Ok(SpectralReweightResult {
        xyz_map,
        colour_map,
        power_map,
        total_xyz,
        delivered,
        efficiency,
        culled_power_bound,
        uniformity,
        chroma_delta_e2000,
        max_chroma_delta_e2000: max_chroma_de,
        mean_chroma_delta_e2000: mean_chroma_de,
        max_delta_uv_prime,
        mean_delta_uv_prime,
        traced_per_wavelength,
    })
}
