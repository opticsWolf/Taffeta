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
//! [`Bvh`](crate::bvh::Bvh) is a bounding-volume hierarchy built once per scene
//! that tests the surfaces whose world box the ray meets and stops walking as
//! soon as nothing left can beat the hit in hand. Both return the same hit, bit
//! for bit, including the tie between two surfaces met at the same `t`.
//!
//! The search is automatic by default. A scene below
//! [`DEFAULT_MIN_SURFACES`](crate::bvh::DEFAULT_MIN_SURFACES) surfaces uses the
//! scan. A larger one builds the hierarchy at its first query, and builds it
//! again after a [`Scene::push`], so surfaces can be added in any order.
//! [`Scene::use_linear_scan`] pins the reference scan (for A/B comparisons, or
//! for a freeform finer than the hierarchy's sampled bounds), and
//! [`Scene::build_bvh`] builds the tree eagerly, outside a timed region.

use std::sync::{Arc, OnceLock};

use taffeta_core::{fresnel::Index, Material, Ray, Surface, SurfaceHit};

use crate::bvh::{Bvh, DEFAULT_MIN_SURFACES};
use crate::error::Result;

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
}

impl SceneSurface {
    /// A surface between two media.
    #[must_use]
    pub fn new(surface: Surface, front: Arc<dyn Material>, back: Arc<dyn Material>) -> Self {
        Self { surface, front, back, role: SurfaceRole::Optical, name: None }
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

    /// The complex indices (arriving medium, far medium) for a hit, at a
    /// vacuum wavelength in nm.
    #[must_use]
    pub fn media(&self, front_face: bool, wavelength_nm: f64) -> (Index, Index) {
        let n_front = self.front.nk(wavelength_nm);
        let n_back = self.back.nk(wavelength_nm);
        if front_face { (n_front, n_back) } else { (n_back, n_front) }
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
/// [`BroadPhase::nearest`] so it can also stop walking once nothing left can
/// win; one without a tree only has to say "everything".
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
    /// The default intersects every candidate from [`BroadPhase::candidates`];
    /// this is the reference answer the tracer is calibrated against.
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
        self.candidates(surfaces.len(), ray, scratch);
        nearest_in(surfaces, scratch.iter().copied(), ray, t_min)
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
    fn nearest(
        &self,
        surfaces: &[SceneSurface],
        ray: &Ray,
        t_min: f64,
        _scratch: &mut Vec<usize>,
    ) -> Result<Option<(usize, SurfaceHit)>> {
        nearest_in(surfaces, 0..surfaces.len(), ray, t_min)
    }
}

/// Intersects one surface and records it in `best` when it is nearer.
///
/// This is the whole of the per-surface work: the aperture and `t_min` filters
/// of [`Scene::nearest`], and the tie-break that makes the answer independent of
/// the order the candidates come in. Two hits at exactly the same `t` resolve to
/// the lower surface id, which is what a scan over ascending ids does with a
/// strict `<`.
pub(crate) fn consider(
    surfaces: &[SceneSurface],
    id: usize,
    ray: &Ray,
    t_min: f64,
    best: &mut Option<(usize, SurfaceHit)>,
) -> Result<()> {
    let Some(scene_surface) = surfaces.get(id) else { return Ok(()) };
    let Some(hit) = scene_surface.surface.intersect(ray, t_min)? else { return Ok(()) };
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
) -> Result<Option<(usize, SurfaceHit)>> {
    let mut best: Option<(usize, SurfaceHit)> = None;
    for id in ids {
        consider(surfaces, id, ray, t_min, &mut best)?;
    }
    Ok(best)
}

/// The reference search, shared by every scene that uses it.
static LINEAR_SCAN: LinearScan = LinearScan;

/// How a scene chooses its candidate search.
#[derive(Debug)]
enum Search {
    /// The default: the linear scan below
    /// [`DEFAULT_MIN_SURFACES`](crate::bvh::DEFAULT_MIN_SURFACES) surfaces, a
    /// hierarchy built on first use above it. A [`Scene::push`] empties the cell,
    /// so the next query rebuilds over the grown scene.
    Auto(OnceLock<Bvh>),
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
    /// [`DEFAULT_MIN_SURFACES`](crate::bvh::DEFAULT_MIN_SURFACES) surfaces.
    #[must_use]
    pub fn new() -> Self {
        Self { surfaces: Vec::new(), search: Search::Auto(OnceLock::new()) }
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
    /// Below [`DEFAULT_MIN_SURFACES`](crate::bvh::DEFAULT_MIN_SURFACES) surfaces
    /// the hierarchy leaves the linear scan in place, because a tree costs more
    /// than it saves there; the measured crossover is in
    /// `docs/milestone-2-report.md` §7. A later [`Scene::push`] rebuilds the
    /// tree at the next query.
    pub fn build_bvh(&mut self) -> &mut Self {
        let cell = OnceLock::new();
        let _ = cell.set(Bvh::new(&self.surfaces));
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
                    cell.get_or_init(|| Bvh::new(&self.surfaces))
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
        let (id, hit) = scene.nearest(&ray, 1e-9, &mut scratch)?.ok_or(crate::error::Error::InvalidParameter("miss".into()))?;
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
