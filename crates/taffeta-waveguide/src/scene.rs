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
//! The search is a linear scan behind the [`BroadPhase`] trait, which is the
//! seam a bounding-volume hierarchy slots into later without touching the
//! tracer.

use std::sync::Arc;

use taffeta_core::{fresnel::Index, Material, Ray, Surface, SurfaceHit};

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
/// [`Scene::nearest`] asks for candidates, then intersects each of them and
/// keeps the closest eligible hit, so an implementation may return a superset
/// and must never omit a surface the ray really meets. A bounding-volume
/// hierarchy implements this trait; [`LinearScan`] returns everything.
pub trait BroadPhase: Send + Sync + core::fmt::Debug {
    /// Replaces `out` with the indices of the surfaces that may intersect
    /// `ray`. `surface_count` is the number of surfaces in the scene.
    fn candidates(&self, surface_count: usize, ray: &Ray, out: &mut Vec<usize>);
}

/// No acceleration: every surface is a candidate.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct LinearScan;

impl BroadPhase for LinearScan {
    fn candidates(&self, surface_count: usize, _ray: &Ray, out: &mut Vec<usize>) {
        out.clear();
        out.extend(0..surface_count);
    }
}

/// A set of surfaces with the media on each side, searched in any order.
#[derive(Debug)]
pub struct Scene {
    /// The surfaces, indexed by their id.
    surfaces: Vec<SceneSurface>,
    /// Candidate selection.
    broad_phase: Box<dyn BroadPhase>,
}

impl Default for Scene {
    fn default() -> Self {
        Self::new()
    }
}

impl Scene {
    /// An empty scene with a linear scan.
    #[must_use]
    pub fn new() -> Self {
        Self { surfaces: Vec::new(), broad_phase: Box::new(LinearScan) }
    }

    /// Adds a surface and returns its id.
    pub fn push(&mut self, surface: SceneSurface) -> usize {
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
        self.broad_phase = broad_phase;
        self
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
    /// allocation-free.
    ///
    /// # Errors
    /// Propagates frame conversion errors from [`Surface::intersect`].
    pub fn nearest(&self, ray: &Ray, t_min: f64, scratch: &mut Vec<usize>) -> Result<Option<(usize, SurfaceHit)>> {
        self.broad_phase.candidates(self.surfaces.len(), ray, scratch);
        let mut best: Option<(usize, SurfaceHit)> = None;
        for &id in scratch.iter() {
            let Some(scene_surface) = self.surfaces.get(id) else { continue };
            let Some(hit) = scene_surface.surface.intersect(ray, t_min)? else { continue };
            if hit.vignetted || hit.global.t < t_min {
                continue;
            }
            if best.as_ref().is_none_or(|(_, b)| hit.global.t < b.global.t) {
                best = Some((id, hit));
            }
        }
        Ok(best)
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
