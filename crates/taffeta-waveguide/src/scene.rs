//! The scene: surfaces with a medium on each side, and the nearest-hit search.
//!
//! Unlike a sequential lens model the surfaces have no fixed order: a ray is
//! always sent to the nearest surface it can meet, whatever index that
//! surface has. Each [`SceneSurface`] carries the medium on its two sides, and
//! the medium a ray travels in follows from the side it arrives on, so a slab
//! needs no bookkeeping in the tracer — the same two faces serve the air above
//! and the glass inside.
//!
//! Following the collected `optics-nonseq/src/scene.rs` (an object list with a
//! nearest-hit loop), but with Taffeta's [`Surface`] and no per-object finish:
//! the physics lives in each surface's [`Interaction`](taffeta_core::Interaction).
//!
//! The search is behind the [`BroadPhase`] trait, which is what the tracer
//! talks to. [`LinearScan`] tests every surface and is the reference answer;
//! [`WideBvh`] is a bounding-volume hierarchy built once per scene
//! that tests the surfaces whose world box the ray meets and stops walking as
//! soon as nothing left can beat the hit in hand. Both return the same hit, bit
//! for bit, including the tie between two surfaces met at the same `t`.
//!
//! The search is automatic by default. A scene below
//! [`DEFAULT_MIN_SURFACES`] surfaces uses the
//! scan. A larger one builds the hierarchy at its first query, and builds it
//! again after a [`Scene::push`], so surfaces can be added in any order.
//! [`Scene::use_linear_scan`] pins the reference scan (for A/B comparisons, or
//! for a freeform finer than the hierarchy's sampled bounds), and
//! [`Scene::build_bvh`] builds the tree eagerly, outside a timed region.
//!
//! # Leaving the surface the ray just touched
//!
//! A search with no order has one thing to get right that a sequential trace
//! does not: the ray stands *on* the surface it has just left, and that surface
//! is the nearest thing to it at a parameter of zero. Until Phase I the guard was
//! a fixed [`TraceConfig::t_min`](crate::TraceConfig::t_min) of 1e-9 mm, which is
//! wrong at both ends — it skips a real hit across a gap thinner than 1e-9 mm (a
//! cemented interface, a film, a facet a tenth of a nanometre off a face) and it
//! fails to separate a genuine re-hit from rounding a metre out, where a
//! coordinate's own last digit is 2e-12 mm. The guard is now the surface's own
//! identity plus the ray's own coordinates:
//!
//! - a surface that cannot be met twice by a straight ray — a plane over its
//!   aperture, which is every face, mirror and facet of the builders in this
//!   crate — is left out of the search by id ([`Rehit::Never`], and
//!   [`Scene::nearest_avoiding`]); that is exact, and it is also the only way to
//!   leave a plane at all, because a plane answers `t = 0` to a ray standing on
//!   it;
//! - a surface that can be met again (a curved one, a freeform) stays in the
//!   search and is held off by [`Ray::origin_resolution`]: eight ulps of the hit
//!   point's largest coordinate, over the ray's direction. At 100 mm that is
//!   1.8e-13 mm, at 10 m it is 1.8e-11 mm, and it is a distance the scene's own
//!   coordinates can resolve at both. The tracer never uses less than 1e-8 mm
//!   there, because a hit near the scene's origin still carries the rounding of
//!   the hop that led to it.
//!
//! `docs/milestone-2-report.md` §18 has the measurements, and
//! `tests/self_intersection.rs` the two regressions the fixed epsilon had.

use std::sync::{Arc, OnceLock};

use taffeta_core::interaction::InteractionKind;
use taffeta_core::{Geometry, Material, Ray, Surface, SurfaceHit, fresnel::Index};

use crate::bvh::DEFAULT_MIN_SURFACES;
use crate::error::Result;
use crate::wide::WideBvh;

/// Whether a ray that has just left a surface can meet it again.
///
/// The non-sequential search has no order to rely on: it asks every surface for
/// its nearest hit at every hop, so the surface a ray has *just* left is a
/// candidate for the very next hit, at a parameter of zero. A search needs a
/// bound to reject that, and the bound is not a fixed number:
///
/// - a plane cannot be met twice by a straight ray at all — and a plane returns
///   its own vertex plane's root, `t = 0`, every time it is asked — so the
///   surface is left out of the search by identity ([`Rehit::Never`]);
/// - a curved surface can be re-hit, so a floor scaled to the ray's own
///   coordinates is used instead ([`Rehit::Possible`], and
///   [`Ray::origin_resolution`]).
///
/// The classification is made once, when the [`SceneSurface`] is built.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Rehit {
    /// A ray that has left this surface cannot meet it again: its shape is
    /// plane over the whole aperture. Leaving it out of the next search is then
    /// exact, not an approximation, and it is also the only way a plane can be
    /// left at all — a plane answers `t = 0` to the ray standing on it.
    Never,
    /// The ray may meet this surface again — a sphere it crosses, a concave
    /// surface it turned back into, a freeform — so the surface stays in the
    /// search and the bound is [`Ray::origin_resolution`]: a few ulps of the
    /// hit point's own magnitude, not a fixed distance.
    Possible,
}

impl Rehit {
    /// The classification of a surface, from its own shape.
    ///
    /// A surface is [`Rehit::Never`] when it is plane over its aperture, which
    /// this decides from two exact facts and a sample:
    ///
    /// 1. its vertex curvature is exactly zero — a conic, an asphere, a Forbes
    ///    surface with any curvature at all is caught here, exactly;
    /// 2. its sag and its sag gradient are exactly zero at each corner, each edge
    ///    midpoint and the centre of its aperture footprint — which catches every
    ///    shape that carries a term, exactly, for every shape whose sag depends
    ///    on the radius alone or is a low-order polynomial in `x` and `y`.
    ///
    /// A freeform engineered to vanish on those nine points would be classified
    /// as a plane and its re-hits skipped. That is a design nobody builds, and
    /// [`SceneSurface::with_rehit`] overrides the answer either way; when in
    /// doubt the classification can be made [`Rehit::Possible`], which is always
    /// safe (it only costs one intersection per hop).
    ///
    /// A surface with no aperture is sampled over a 2 mm footprint instead: a
    /// plane is plane everywhere, and any shape with curvature is caught by the
    /// first test.
    #[must_use]
    pub fn of(surface: &Surface) -> Self {
        if surface.geometry.paraxial_curvature() != 0.0 {
            return Self::Possible;
        }
        let [x0, x1, y0, y1] = surface
            .aperture
            .as_ref()
            .and_then(footprint)
            .unwrap_or([-1.0, 1.0, -1.0, 1.0]);
        let (mid_x, mid_y) = (0.5 * (x0 + x1), 0.5 * (y0 + y1));
        let geometry: &dyn Geometry = surface.geometry.as_ref();
        for (x, y) in [
            (x0, y0),
            (x1, y0),
            (x0, y1),
            (x1, y1),
            (mid_x, y0),
            (mid_x, y1),
            (x0, mid_y),
            (x1, mid_y),
            (mid_x, mid_y),
        ] {
            if geometry.sag(x, y) != Some(0.0) || geometry.sag_gradient(x, y) != Some((0.0, 0.0)) {
                return Self::Possible;
            }
        }
        Self::Never
    }
}

/// The aperture's local (x, y) footprint as `[x0, x1, y0, y1]`.
///
/// The rectangle the shape fits in, decentre included: an over-large footprint
/// only loosens a bound, never makes it wrong. `None` for an aperture whose
/// extent is not a finite number.
pub(crate) fn footprint(aperture: &taffeta_core::Aperture) -> Option<[f64; 4]> {
    use taffeta_core::aperture::ApertureShape;
    let (half_x, half_y) = match &aperture.shape {
        ApertureShape::Circular { radius_mm } => (*radius_mm, *radius_mm),
        ApertureShape::Rectangular {
            half_width_mm,
            half_height_mm,
        } => (*half_width_mm, *half_height_mm),
        ApertureShape::Elliptical {
            semi_axis_x_mm,
            semi_axis_y_mm,
        } => (*semi_axis_x_mm, *semi_axis_y_mm),
        ApertureShape::Annular { outer_radius_mm, .. } => (*outer_radius_mm, *outer_radius_mm),
        ApertureShape::Polygonal { vertices } => {
            let half_x = vertices.iter().map(|(x, _)| x.abs()).fold(0.0, f64::max);
            let half_y = vertices.iter().map(|(_, y)| y.abs()).fold(0.0, f64::max);
            (half_x, half_y)
        }
    };
    let rect = [
        aperture.decenter_x_mm - half_x,
        aperture.decenter_x_mm + half_x,
        aperture.decenter_y_mm - half_y,
        aperture.decenter_y_mm + half_y,
    ];
    rect.iter().all(|value| value.is_finite()).then_some(rect)
}

/// What a surface contributes to the energy ledger.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SurfaceRole {
    /// An optical surface: energy removed here is a loss.
    #[default]
    Optical,
    /// A detector: energy removed here is *delivered* light.
    Detector,
    /// A side wall of the plate: energy removed here left the slab through its
    /// edge, and is reported in its own bucket rather than mixed with the
    /// optical losses.
    Edge,
}

/// One surface of a scene, with the medium on each side.
///
/// `front` is the medium on the surface's front (local −z) side and `back` the
/// one on its back (local +z) side, the same convention as
/// [`taffeta_core::Hit::front_face`].
#[derive(Debug, Clone)]
pub struct SceneSurface {
    /// The optical surface.
    pub surface: Surface,
    /// Medium on the front (local −z) side.
    pub front: Arc<dyn Material>,
    /// Medium on the back (local +z) side.
    pub back: Arc<dyn Material>,
    /// Role in the energy ledger.
    pub role: SurfaceRole,
    /// Optional name, for reports.
    pub name: Option<String>,
    /// Whether a ray that has just left this surface can meet it again.
    ///
    /// Decided from the shape when the surface is built
    /// ([`Rehit::of`]), and overridable with [`SceneSurface::with_rehit`].
    pub rehit: Rehit,
    /// Cached surface-wide interaction kind (`InteractionKind::Composite` for
    /// regional faces) so the tracer skips per-hit region lookups on
    /// non-regional surfaces.
    pub(crate) interaction_kind: InteractionKind,
}

impl SceneSurface {
    /// A surface between two media.
    #[must_use]
    pub fn new(surface: Surface, front: Arc<dyn Material>, back: Arc<dyn Material>) -> Self {
        let rehit = Rehit::of(&surface);
        let interaction_kind = surface.interaction.kind();
        Self {
            surface,
            front,
            back,
            role: SurfaceRole::Optical,
            name: None,
            rehit,
            interaction_kind,
        }
    }

    /// Whether this surface's interaction is regional/composite (depends on
    /// local hit coordinates).
    #[must_use]
    #[inline]
    pub fn is_regional(&self) -> bool {
        self.interaction_kind == InteractionKind::Composite
    }

    /// Declares whether a ray that has left this surface can meet it again.
    ///
    /// The default is the shape's own answer ([`Rehit::of`]). A caller that knows
    /// better — a freeform whose shape is plane on the sample a classification
    /// can see, or a shape a model deliberately spreads — says so here, and the
    /// tracer follows the declaration.
    #[must_use]
    pub fn with_rehit(mut self, rehit: Rehit) -> Self {
        self.rehit = rehit;
        self
    }

    /// Whether a ray that has just left this surface can meet it again, in the
    /// short form the tracer reads on every hop.
    #[must_use]
    pub fn rejoinable(&self) -> bool {
        self.rehit == Rehit::Possible
    }

    /// Sets the role in the energy ledger.
    #[must_use]
    pub fn with_role(mut self, role: SurfaceRole) -> Self {
        self.role = role;
        self
    }

    /// Marks the surface as a detector.
    #[must_use]
    pub fn detector(self) -> Self {
        self.with_role(SurfaceRole::Detector)
    }

    /// Marks the surface as a side wall of the plate, so what it removes is
    /// booked as loss at the edge.
    #[must_use]
    pub fn edge(self) -> Self {
        self.with_role(SurfaceRole::Edge)
    }

    /// Names the surface.
    #[must_use]
    pub fn named(mut self, name: impl Into<String>) -> Self {
        self.name = Some(name.into());
        self
    }

    /// The extinction coefficient for the bulk of the arriving medium
    /// ([`Material::bulk_extinction`]), at a vacuum wavelength in nm.
    #[must_use]
    pub fn bulk_extinction(&self, front_face: bool, wavelength_nm: f64) -> f64 {
        let medium = if front_face { &self.front } else { &self.back };
        medium.bulk_extinction(wavelength_nm)
    }

    /// The complex indices (arriving medium, far medium) for a hit, at a
    /// vacuum wavelength in nm.
    #[must_use]
    pub fn media(&self, front_face: bool, wavelength_nm: f64) -> (Index, Index) {
        let n_front = self.front.nk(wavelength_nm);
        let n_back = self.back.nk(wavelength_nm);
        if front_face {
            (n_front, n_back)
        } else {
            (n_back, n_front)
        }
    }
}

/// Candidate selection for the nearest-hit search.
///
/// [`Scene::nearest`] asks the broad phase for the nearest hit, so an
/// implementation may skip a surface only when it can prove the ray does not
/// meet it — and must answer with the surface the linear scan would have
/// answered with, ties included. Two methods do that: [`BroadPhase::nearest`],
/// whose default body is "take the candidates, then intersect each of them and
/// keep the closest", and [`BroadPhase::candidates`], the plain candidate list
/// that body is written in terms of. An implementation with a tree overrides
/// [`BroadPhase::nearest_avoiding`] so it can also stop walking once nothing left
/// can win; one without a tree only has to say "everything".
///
/// [`BroadPhase::nearest_avoiding`] is the same query with one surface *left out*
/// — the one the ray has just come from, when it cannot be met again
/// ([`Rehit`]). Leaving a surface out must not change any other part of the
/// answer, so an implementation that cannot work around a skipped surface
/// cheaply may simply test it and ignore it; both paths answer with the
/// reference scan's hit.
pub trait BroadPhase: Send + Sync + core::fmt::Debug {
    /// What the search is called, for a report or a log line.
    fn name(&self) -> &'static str;

    /// Replaces `out` with the indices of the surfaces that may intersect
    /// `ray`. `surface_count` is the number of surfaces in the scene.
    ///
    /// A superset is allowed; a surface the ray really meets is not. The order
    /// is a hint — a tree lists the near candidates first — and has no effect
    /// on the answer.
    fn candidates(&self, surface_count: usize, ray: &Ray, out: &mut Vec<usize>);

    /// The nearest surface the ray meets at or beyond `t_min`, with its id.
    ///
    /// The default is [`BroadPhase::nearest_avoiding`] with nothing to avoid: the
    /// reference answer the tracer is calibrated against.
    ///
    /// # Errors
    /// Propagates frame conversion errors from
    /// [`Surface::intersect`](taffeta_core::Surface::intersect).
    fn nearest(
        &self,
        surfaces: &[SceneSurface],
        ray: &Ray,
        t_min: f64,
        scratch: &mut Vec<usize>,
    ) -> Result<Option<(usize, SurfaceHit)>> {
        self.nearest_avoiding(surfaces, ray, t_min, None, scratch)
    }

    /// The nearest surface the ray meets at or beyond `t_min`, with `skip` left
    /// out of the search entirely.
    ///
    /// `skip` is the surface the ray has just left, and the caller only passes one
    /// it has established cannot be met again ([`Rehit::Never`]); the answer is
    /// then the same hit the reference scan gives, with one surface removed from
    /// the candidates. The default intersects every candidate from
    /// [`BroadPhase::candidates`] except that one.
    ///
    /// # Errors
    /// As [`BroadPhase::nearest`].
    fn nearest_avoiding(
        &self,
        surfaces: &[SceneSurface],
        ray: &Ray,
        t_min: f64,
        skip: Option<usize>,
        scratch: &mut Vec<usize>,
    ) -> Result<Option<(usize, SurfaceHit)>> {
        self.candidates(surfaces.len(), ray, scratch);
        nearest_in(surfaces, scratch.iter().copied(), ray, t_min, skip)
    }
}

/// No acceleration: every surface is a candidate.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct LinearScan;

impl BroadPhase for LinearScan {
    fn name(&self) -> &'static str {
        "linear scan"
    }

    fn candidates(&self, surface_count: usize, _ray: &Ray, out: &mut Vec<usize>) {
        out.clear();
        out.extend(0..surface_count);
    }

    /// Every surface, in id order, with no candidate list in between: this is
    /// the search the tracer is calibrated against, so it is the one place worth
    /// keeping the vector of ids out of the loop.
    fn nearest_avoiding(
        &self,
        surfaces: &[SceneSurface],
        ray: &Ray,
        t_min: f64,
        skip: Option<usize>,
        _scratch: &mut Vec<usize>,
    ) -> Result<Option<(usize, SurfaceHit)>> {
        nearest_in(surfaces, 0..surfaces.len(), ray, t_min, skip)
    }
}

/// Intersects one surface and records it in `best` when it is nearer.
///
/// This is the whole of the per-surface work: the aperture and `t_min` filters
/// of [`Scene::nearest`], and the tie-break that makes the answer independent of
/// the order the candidates come in. Two hits at exactly the same `t` resolve to
/// the lower surface id, which is what a scan over ascending ids does with a
/// strict `<`.
///
/// `skip` is compared before anything else: a surface the ray has just left and
/// cannot meet again is not even intersected, which is the whole point of
/// carrying its id this far.
pub(crate) fn consider(
    surfaces: &[SceneSurface],
    id: usize,
    ray: &Ray,
    t_min: f64,
    skip: Option<usize>,
    best: &mut Option<(usize, SurfaceHit)>,
) -> Result<()> {
    if skip == Some(id) {
        return Ok(());
    }
    let Some(scene_surface) = surfaces.get(id) else {
        return Ok(());
    };
    // A vignetted hit is dropped just below, so the geometry may prove the
    // miss over the aperture alone and skip its solver.
    let Some(hit) = scene_surface.surface.intersect_in_aperture(ray, t_min)? else {
        return Ok(());
    };
    if hit.vignetted || hit.global.t < t_min {
        return Ok(());
    }
    let nearer = best.as_ref().is_none_or(|(best_id, best_hit)| {
        hit.global.t < best_hit.global.t || (hit.global.t == best_hit.global.t && id < *best_id)
    });
    if nearer {
        *best = Some((id, hit));
    }
    Ok(())
}

/// The nearest hit among the surface ids `ids`, the reference search the
/// broad-phase implementations are measured against.
pub(crate) fn nearest_in(
    surfaces: &[SceneSurface],
    ids: impl Iterator<Item = usize>,
    ray: &Ray,
    t_min: f64,
    skip: Option<usize>,
) -> Result<Option<(usize, SurfaceHit)>> {
    let mut best: Option<(usize, SurfaceHit)> = None;
    for id in ids {
        consider(surfaces, id, ray, t_min, skip, &mut best)?;
    }
    Ok(best)
}

/// The reference search, shared by every scene that uses it.
static LINEAR_SCAN: LinearScan = LinearScan;

/// How a scene chooses its candidate search.
#[derive(Debug)]
enum Search {
    /// The default: the linear scan below
    /// [`DEFAULT_MIN_SURFACES`] surfaces, a
    /// hierarchy built on first use above it. A [`Scene::push`] empties the cell,
    /// so the next query rebuilds over the grown scene.
    Auto(OnceLock<WideBvh>),
    /// The linear scan, chosen explicitly (the reference, and the A/B switch).
    Linear,
    /// A search installed by the caller. It indexes the surfaces it was given,
    /// so a [`Scene::push`] replaces it with [`Search::Auto`].
    Custom(Box<dyn BroadPhase>),
}

/// A set of surfaces with the media on each side, searched in any order.
#[derive(Debug)]
pub struct Scene {
    /// The surfaces, indexed by their id.
    surfaces: Vec<SceneSurface>,
    /// Candidate selection.
    search: Search,
}

impl Default for Scene {
    fn default() -> Self {
        Self::new()
    }
}

impl Scene {
    /// An empty scene with the automatic search: the linear scan while it is
    /// small, a bounding-volume hierarchy, built on first use, once it reaches
    /// [`DEFAULT_MIN_SURFACES`] surfaces.
    #[must_use]
    pub fn new() -> Self {
        Self {
            surfaces: Vec::new(),
            search: Search::Auto(OnceLock::new()),
        }
    }

    /// Adds a surface and returns its id.
    ///
    /// A hierarchy indexes the surfaces it was built over, so it cannot survive
    /// one added behind its back. The automatic search drops its tree and builds
    /// a new one at the next query. A search installed with
    /// [`Scene::set_broad_phase`] is replaced by the automatic one. An explicit
    /// [`Scene::use_linear_scan`] stays, because the scan indexes nothing.
    pub fn push(&mut self, surface: SceneSurface) -> usize {
        match &mut self.search {
            Search::Linear => {}
            Search::Auto(cell) => *cell = OnceLock::new(),
            Search::Custom(_) => self.search = Search::Auto(OnceLock::new()),
        }
        self.surfaces.push(surface);
        self.surfaces.len() - 1
    }

    /// Replaces the surface with `id`, returning the one that was there.
    ///
    /// The id is the surface's position, so a replacement keeps the number the
    /// scene handed out: whatever recorded it — a wall slot, a path record —
    /// goes on naming the same place in the scene, and the scene's length is
    /// unchanged. That is what lets a part be attached to a built waveguide by
    /// turning one of its surfaces into another rather than adding a second face
    /// coincident with the first.
    ///
    /// Like [`Scene::push`] it drops the automatic hierarchy (a tree indexes the
    /// surfaces it was built over) and replaces a search installed with
    /// [`Scene::set_broad_phase`]. An id that is not in the scene changes
    /// nothing and returns `None`.
    pub fn replace(&mut self, id: usize, surface: SceneSurface) -> Option<SceneSurface> {
        if id >= self.surfaces.len() {
            return None;
        }
        match &mut self.search {
            Search::Linear => {}
            Search::Auto(cell) => *cell = OnceLock::new(),
            Search::Custom(_) => self.search = Search::Auto(OnceLock::new()),
        }
        Some(core::mem::replace(&mut self.surfaces[id], surface))
    }

    /// Adds a surface through a builder, returning the surface for chaining.
    #[must_use]
    pub fn with(mut self, surface: SceneSurface) -> Self {
        self.push(surface);
        self
    }

    /// Replaces the candidate search. The scene keeps owning the surfaces, so
    /// an implementation indexes them by position and may hold its own tree.
    #[must_use]
    pub fn with_broad_phase(mut self, broad_phase: Box<dyn BroadPhase>) -> Self {
        self.search = Search::Custom(broad_phase);
        self
    }

    /// Replaces the candidate search in place, keeping the surfaces.
    pub fn set_broad_phase(&mut self, broad_phase: Box<dyn BroadPhase>) -> &mut Self {
        self.search = Search::Custom(broad_phase);
        self
    }

    /// Returns to the automatic search and builds its hierarchy now, rather
    /// than at the first query.
    ///
    /// The automatic search is the default, so this is only needed to take the
    /// build out of a timed region, or to undo [`Scene::use_linear_scan`].
    /// Below [`DEFAULT_MIN_SURFACES`] surfaces
    /// the hierarchy leaves the linear scan in place, because a tree costs more
    /// than it saves there; the measured crossover is in
    /// `docs/wide-bvh-report.md`. A later [`Scene::push`] rebuilds the
    /// tree at the next query.
    pub fn build_bvh(&mut self) -> &mut Self {
        let cell = OnceLock::new();
        let _ = cell.set(WideBvh::new(&self.surfaces));
        self.search = Search::Auto(cell);
        self
    }

    /// [`Scene::build_bvh`] in builder form.
    #[must_use]
    pub fn with_bvh(mut self) -> Self {
        self.build_bvh();
        self
    }

    /// Puts the reference linear scan back.
    ///
    /// The scan is the definition of the right answer, so this is how an A/B
    /// comparison is set up and how a scene under construction is searched
    /// while it grows.
    pub fn use_linear_scan(&mut self) -> &mut Self {
        self.search = Search::Linear;
        self
    }

    /// The current candidate search. Under the automatic search this builds
    /// the hierarchy if the scene is large enough and it has not been built yet.
    #[must_use]
    pub fn broad_phase(&self) -> &dyn BroadPhase {
        match &self.search {
            Search::Linear => &LINEAR_SCAN,
            Search::Custom(search) => search.as_ref(),
            Search::Auto(cell) => {
                if self.surfaces.len() < DEFAULT_MIN_SURFACES && cell.get().is_none() {
                    &LINEAR_SCAN
                } else {
                    cell.get_or_init(|| WideBvh::new(&self.surfaces))
                }
            }
        }
    }

    /// The surfaces, in id order.
    #[must_use]
    pub fn surfaces(&self) -> &[SceneSurface] {
        &self.surfaces
    }

    /// One surface by id.
    #[must_use]
    pub fn surface(&self, id: usize) -> Option<&SceneSurface> {
        self.surfaces.get(id)
    }

    /// Number of surfaces.
    #[must_use]
    pub fn len(&self) -> usize {
        self.surfaces.len()
    }

    /// Whether the scene has no surfaces.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.surfaces.is_empty()
    }

    /// The nearest surface the ray meets at or beyond `t_min`, with its id.
    ///
    /// Hits outside a surface's clear aperture are skipped, so a ray that
    /// misses every aperture leaves the scene instead of being blocked at a
    /// surface edge; `scratch` is reused between calls to keep the recovery
    /// allocation-free. The candidate search decides how many surfaces are
    /// intersected, but never which one wins: two surfaces met at the same `t`
    /// resolve to the lower id, whatever order they were tested in.
    ///
    /// # Errors
    /// Propagates frame conversion errors from [`Surface::intersect`].
    pub fn nearest(&self, ray: &Ray, t_min: f64, scratch: &mut Vec<usize>) -> Result<Option<(usize, SurfaceHit)>> {
        self.broad_phase().nearest(&self.surfaces, ray, t_min, scratch)
    }

    /// [`Scene::nearest`], with one surface left out of the search.
    ///
    /// `skip` is the surface the ray has just left, and the caller passes one only
    /// when it cannot be met again ([`Rehit::Never`]) — the tracer's own rule is
    /// in `trace::Forward`. Everything else is unchanged: the answer is the
    /// nearest hit among the remaining surfaces, ties to the lower id included.
    ///
    /// # Errors
    /// See [`Scene::nearest`].
    pub fn nearest_avoiding(
        &self,
        ray: &Ray,
        t_min: f64,
        skip: Option<usize>,
        scratch: &mut Vec<usize>,
    ) -> Result<Option<(usize, SurfaceHit)>> {
        self.broad_phase()
            .nearest_avoiding(&self.surfaces, ray, t_min, skip, scratch)
    }

    /// The nearest surface index the ray meets, without the hit.
    ///
    /// # Errors
    /// See [`Scene::nearest`].
    pub fn nearest_id(&self, ray: &Ray, t_min: f64, scratch: &mut Vec<usize>) -> Result<Option<usize>> {
        Ok(self.nearest(ray, t_min, scratch)?.map(|(id, _)| id))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;
    use taffeta_core::geometry::Conic;
    use taffeta_core::interaction::Refractive;
    use taffeta_core::material::Constant;
    use taffeta_core::{Frame, Vec3};

    fn air() -> Arc<dyn Material> {
        Arc::new(Constant::real("air", 1.0))
    }

    fn plane_at(z: f64) -> Result<Surface> {
        Ok(Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z))?))
    }

    #[test]
    fn nearest_picks_the_closest_surface_regardless_of_order() -> Result<()> {
        let mut scene = Scene::new();
        let far = scene.push(SceneSurface::new(plane_at(10.0)?, air(), air()).named("far"));
        let near = scene.push(SceneSurface::new(plane_at(2.0)?, air(), air()).named("near"));
        let ray = Ray::new(Vec3::zeros(), Vec3::z(), 550.0, 1.0)?;
        let mut scratch = Vec::new();
        let (id, hit) = scene
            .nearest(&ray, 1e-9, &mut scratch)?
            .ok_or(crate::error::Error::InvalidParameter("miss".into()))?;
        assert_eq!(id, near);
        assert_ne!(id, far);
        assert!((hit.global.point.z - 2.0).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn media_follow_the_side_the_ray_arrives_from() -> Result<()> {
        let glass = Arc::new(Constant::real("glass", 1.5));
        let face = SceneSurface::new(plane_at(0.0)?, air(), glass);
        let (n1, n2) = face.media(true, 550.0);
        assert!((n1.re - 1.0).abs() < 1e-12 && (n2.re - 1.5).abs() < 1e-12);
        let (n1, n2) = face.media(false, 550.0);
        assert!((n1.re - 1.5).abs() < 1e-12 && (n2.re - 1.0).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn a_ray_missing_every_aperture_escapes() -> Result<()> {
        use taffeta_core::Aperture;
        let mut scene = Scene::new();
        let surface = plane_at(1.0)?.with_aperture(Aperture::rectangular(1.0, 1.0));
        scene.push(SceneSurface::new(surface, air(), air()));
        let mut scratch = Vec::new();
        let inside = Ray::new(Vec3::new(0.5, 0.0, 0.0), Vec3::z(), 550.0, 1.0)?;
        assert!(scene.nearest(&inside, 1e-9, &mut scratch)?.is_some());
        let outside = Ray::new(Vec3::new(5.0, 0.0, 0.0), Vec3::z(), 550.0, 1.0)?;
        assert!(scene.nearest(&outside, 1e-9, &mut scratch)?.is_none());
        Ok(())
    }
}
