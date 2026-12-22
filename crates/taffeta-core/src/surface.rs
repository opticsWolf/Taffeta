// Follows Optiland, optiland/surfaces/standard_surface.py (`Surface`,
// `_TracingCoordinator`): translated, not copied.
//! A surface: geometry + interaction + coating + aperture, placed by a frame.
//!
//! The pipeline per ray is Optiland's: localize → intersect → check the
//! aperture → interact → globalize. A "diffractive mirror with a tilt and an
//! annular aperture" is data, not a new type.
//!
//! The surface does not know materials. The caller passes the complex
//! indices on both sides at the ray's wavelength: `n1` where the ray comes
//! from, `n2` on the other side.

use std::cell::Cell;
use std::sync::Arc;

use crate::aperture::Aperture;
use crate::coating::Coating;
use crate::error::{Error, Result};
use crate::frame::Frame;
use crate::fresnel::Index;
use crate::geometry::Geometry;
use crate::interaction::{Branch, BranchKind, Context, Interaction};
use crate::types::{Hit, Ray};

thread_local! {
    /// One outgoing-branch buffer per thread, so a trace that visits seven
    /// surfaces does not allocate seven times.
    ///
    /// [`Surface::interact`] takes the buffer out of the slot and puts it back
    /// when it is done, so an interaction that reaches another surface — a
    /// nested trace, or a wrapper that delegates — gets a buffer of its own
    /// instead of aliasing this one. An error or a panic loses the buffer,
    /// which costs one allocation on the next call and nothing else.
    static BRANCH_BUFFER: Cell<Vec<Branch>> = const { Cell::new(Vec::new()) };
}

/// Rejects an index that a material could not define, before any geometry is
/// computed, so a NaN index cannot propagate into directions and hit points.
#[inline]
fn check_indices(n1: Index, n2: Index) -> Result<()> {
    for (name, index) in [("n1", n1), ("n2", n2)] {
        if !(index.re.is_finite() && index.im.is_finite()) {
            return Err(Error::InvalidParameter(format!(
                "{name} is not a finite index: {index}; the material has no value here"
            )));
        }
    }
    Ok(())
}

/// An optical surface.
#[derive(Debug, Clone)]
pub struct Surface {
    /// Shape in the local frame.
    pub geometry: Arc<dyn Geometry>,
    /// Physics at the surface.
    pub interaction: Arc<dyn Interaction>,
    /// Power split; `None` is an ideal surface.
    pub coating: Option<Arc<dyn Coating>>,
    /// Clear aperture in local (x, y); `None` is unbounded.
    pub aperture: Option<Aperture>,
    /// Placement of the local frame in global coordinates.
    pub frame: Frame,
}

/// Where a ray met a surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceHit {
    /// The hit in global coordinates.
    pub global: Hit,
    /// The hit in the surface's local frame.
    pub local: Hit,
    /// The incoming ray in the local frame.
    pub local_ray: Ray,
    /// Whether the hit lies outside the aperture.
    pub vignetted: bool,
}

/// One outgoing ray, in global coordinates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Outgoing {
    /// The new ray, starting at the hit, with its energy scaled by the branch weight.
    pub ray: Ray,
    /// How it was produced.
    pub kind: BranchKind,
}

impl Surface {
    /// A surface at the global origin with no coating or aperture.
    #[must_use]
    pub fn new(geometry: Arc<dyn Geometry>, interaction: Arc<dyn Interaction>) -> Self {
        Self {
            geometry,
            interaction,
            coating: None,
            aperture: None,
            frame: Frame::identity(),
        }
    }

    /// Sets the coating.
    #[must_use]
    pub fn with_coating(mut self, coating: Arc<dyn Coating>) -> Self {
        self.coating = Some(coating);
        self
    }

    /// Sets the aperture.
    #[must_use]
    pub fn with_aperture(mut self, aperture: Aperture) -> Self {
        self.aperture = Some(aperture);
        self
    }

    /// Sets the placement.
    #[must_use]
    pub fn with_frame(mut self, frame: Frame) -> Self {
        self.frame = frame;
        self
    }

    /// Intersects a global ray. See [`Geometry::intersect`] for how `t_min`
    /// and the aperture pick among roots; `hit.t` may be below `t_min` for a
    /// virtual surface.
    ///
    /// # Errors
    /// Propagates frame conversion errors (non-finite rays).
    #[inline]
    pub fn intersect(&self, ray: &Ray, t_min: f64) -> Result<Option<SurfaceHit>> {
        let local_ray = self.frame.to_local_ray(ray)?;
        let local = self.geometry.intersect(&local_ray, t_min, self.aperture.as_ref());
        Ok(self.finish_hit(local_ray, local))
    }

    /// [`Surface::intersect`] for a caller that discards every vignetted hit.
    ///
    /// The answer is `intersect`'s, except that a hit `intersect` would flag
    /// `vignetted` may come back as `None`: the geometry may then prove the
    /// miss over the aperture alone and skip its solver (see
    /// [`Geometry::intersect_in_aperture`]). A non-sequential scene search uses
    /// this; a sequential trace, which records a vignetted hit as an aperture
    /// block, uses [`Surface::intersect`].
    ///
    /// # Errors
    /// Propagates frame conversion errors (non-finite rays).
    #[inline]
    pub fn intersect_in_aperture(&self, ray: &Ray, t_min: f64) -> Result<Option<SurfaceHit>> {
        let local_ray = self.frame.to_local_ray(ray)?;
        let local = self
            .geometry
            .intersect_in_aperture(&local_ray, t_min, self.aperture.as_ref());
        Ok(self.finish_hit(local_ray, local))
    }

    /// The global hit and vignetting flag for a local answer.
    #[inline]
    fn finish_hit(&self, local_ray: Ray, local: Option<Hit>) -> Option<SurfaceHit> {
        let local = local?;
        let vignetted = self
            .aperture
            .as_ref()
            .is_some_and(|a| !a.contains(local.point.x, local.point.y));
        Some(SurfaceHit {
            global: self.frame.to_global_hit(&local),
            local,
            local_ray,
            vignetted,
        })
    }

    /// Applies the interaction at `hit` and appends the outgoing rays,
    /// primary first.
    ///
    /// The coating in the [`Context`] is the interaction's own when it has one
    /// and the surface's otherwise, so one face can carry regions with
    /// different coatings.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if either index is not finite, and ray
    /// construction errors (non-finite results).
    #[inline]
    pub fn interact(&self, hit: &SurfaceHit, n1: Index, n2: Index, out: &mut Vec<Outgoing>) -> Result<()> {
        check_indices(n1, n2)?;
        self.interact_checked(hit, n1, n2, out)
    }

    /// [`Surface::interact`] with the index check already done.
    ///
    /// The branch buffer is per thread rather than per call: a sequential trace
    /// hands this seven times per ray, and a `Vec` per hit was a heap
    /// allocation per surface per ray.
    #[inline]
    fn interact_checked(&self, hit: &SurfaceHit, n1: Index, n2: Index, out: &mut Vec<Outgoing>) -> Result<()> {
        let ray = &hit.local_ray;
        // The scalar door: it returns rays with energies, no field, so it asks
        // the interface for its powers only.
        let ctx = Context::new(
            ray.direction,
            &hit.local,
            n1,
            n2,
            ray.wavelength_nm,
            self.interaction.coating().or(self.coating.as_deref()),
        );
        let mut branches: Vec<Branch> = BRANCH_BUFFER.with(Cell::take);
        self.interaction.interact(&ctx, &mut branches);
        let mut outcome = Ok(());
        for b in &branches {
            let dir = self.frame.to_global_direction(b.direction);
            match Ray::new(hit.global.point, dir, ray.wavelength_nm, ray.energy * b.weight) {
                Ok(ray) => out.push(Outgoing { ray, kind: b.kind }),
                Err(error) => {
                    outcome = Err(error);
                    break;
                }
            }
        }
        branches.clear();
        BRANCH_BUFFER.with(|slot| slot.set(branches));
        outcome
    }

    /// Intersects and interacts in one call. Returns the hit (or `None` on a
    /// miss); vignetted rays are still interacted, and the caller decides
    /// whether to keep them.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if either index is not finite — the
    /// materials are asked before any geometry, so an undefined index cannot
    /// reach a fresnel or Snell evaluation as NaN; also
    /// [`Surface::intersect`] and [`Surface::interact`].
    #[inline]
    pub fn trace(
        &self,
        ray: &Ray,
        t_min: f64,
        n1: Index,
        n2: Index,
        out: &mut Vec<Outgoing>,
    ) -> Result<Option<SurfaceHit>> {
        check_indices(n1, n2)?;
        let Some(hit) = self.intersect(ray, t_min)? else {
            return Ok(None);
        };
        self.interact_checked(&hit, n1, n2, out)?;
        Ok(Some(hit))
    }

    /// Paraxial power in 1/mm for the given indices.
    #[must_use]
    pub fn paraxial_power(&self, n1: f64, n2: f64, wavelength_nm: f64) -> f64 {
        self.interaction
            .paraxial_power(self.geometry.paraxial_curvature(), n1, n2, wavelength_nm)
    }

    /// Paraxial powers in 1/mm along the local `x` and `y` meridians for the
    /// given indices, `(φ_x, φ_y)`.
    ///
    /// Equal for a rotationally symmetric shape; apart for a cylinder,
    /// biconic or toroid, where [`Surface::paraxial_power`] (the mean
    /// curvature) would be a silent average of two different powers.
    #[must_use]
    pub fn paraxial_powers(&self, n1: f64, n2: f64, wavelength_nm: f64) -> (f64, f64) {
        let (cx, cy) = self.geometry.paraxial_curvatures();
        (
            self.interaction.paraxial_power(cx, n1, n2, wavelength_nm),
            self.interaction.paraxial_power(cy, n1, n2, wavelength_nm),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coating::{FresnelCoating, IdealCoating};
    use crate::geometry::Conic;
    use crate::interaction::{Coated, Diffractive, Reflective, Refractive, TableEfficiency, ThinLens};
    use crate::phase::{LinearGrating, RadialPhase};
    use crate::snell::Side;
    use crate::types::Vec3;
    use nalgebra::Complex;

    type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

    fn re(n: f64) -> Index {
        Complex::new(n, 0.0)
    }

    fn z_ray(x: f64, y: f64, z: f64) -> Result<Ray> {
        Ray::new(Vec3::new(x, y, z), Vec3::z(), 550.0, 1.0)
    }

    fn trace_one(
        s: &Surface,
        ray: &Ray,
        n1: f64,
        n2: f64,
    ) -> core::result::Result<(SurfaceHit, Vec<Outgoing>), Box<dyn std::error::Error>> {
        let mut out = Vec::new();
        let hit = s.trace(ray, 1e-9, re(n1), re(n2), &mut out)?.ok_or("miss")?;
        Ok((hit, out))
    }

    #[test]
    fn uncoated_refraction_pays_the_fresnel_loss() -> TestResult {
        let s = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 10.0))?);
        let (hit, out) = trace_one(&s, &z_ray(1.0, 2.0, 0.0)?, 1.0, 1.5)?;
        assert!((hit.global.point - Vec3::new(1.0, 2.0, 10.0)).norm() < 1e-12);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].kind, BranchKind::Refracted);
        // Normal incidence, air to n = 1.5: R = (0.5 / 2.5)² = 0.04.
        assert!((out[0].ray.energy - 0.96).abs() < 1e-15, "{}", out[0].ray.energy);
        Ok(())
    }

    #[test]
    fn fresnel_branching_splits_power() -> TestResult {
        let s = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
            .with_coating(Arc::new(FresnelCoating));
        let (_, out) = trace_one(&s, &z_ray(0.0, 0.0, -1.0)?, 1.0, 1.5)?;
        assert_eq!(out.len(), 2);
        assert!((out[0].ray.energy - 0.96).abs() < 1e-12);
        assert_eq!(out[1].kind, BranchKind::Reflected);
        assert!((out[1].ray.energy - 0.04).abs() < 1e-12);
        assert!((out[1].ray.direction + Vec3::z()).norm() < 1e-12);
        Ok(())
    }

    #[test]
    fn tir_is_a_branch() -> TestResult {
        let s = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()));
        let d = Vec3::new(0.8, 0.0, 0.6); // 53° > 41.8° critical angle
        let ray = Ray::new(Vec3::new(0.0, 0.0, -1.0), d, 550.0, 1.0)?;
        let (_, out) = trace_one(&s, &ray, 1.5, 1.0)?;
        assert_eq!(out[0].kind, BranchKind::TotalInternalReflection);
        assert!((out[0].ray.direction - Vec3::new(0.8, 0.0, -0.6)).norm() < 1e-12);
        Ok(())
    }

    #[test]
    fn fold_mirror_sends_z_to_y() -> TestResult {
        let s = Surface::new(Arc::new(Conic::plane()), Arc::new(Reflective::default()))
            .with_frame(Frame::from_tilts_deg(Vec3::new(0.0, 0.0, 5.0), 45.0, 0.0, 0.0)?);
        let (hit, out) = trace_one(&s, &z_ray(0.0, 0.0, 0.0)?, 1.0, 1.0)?;
        assert!((hit.global.point - Vec3::new(0.0, 0.0, 5.0)).norm() < 1e-12);
        assert!((out[0].ray.direction - Vec3::y()).norm() < 1e-12);
        // The frame's own fold helper agrees.
        assert!((s.frame.folded(out[0].ray.direction)?.axis() - Vec3::y()).norm() < 1e-12);
        Ok(())
    }

    #[test]
    fn partial_mirror_branches() -> TestResult {
        let s = Surface::new(Arc::new(Conic::plane()), Arc::new(Reflective { branching: true }))
            .with_coating(Arc::new(IdealCoating::splitter(0.2)));
        let (_, out) = trace_one(&s, &z_ray(0.0, 0.0, -1.0)?, 1.5, 1.5)?;
        assert_eq!(out.len(), 2);
        assert!((out[0].ray.energy - 0.2).abs() < 1e-12 && out[0].kind == BranchKind::Reflected);
        assert!((out[1].ray.energy - 0.8).abs() < 1e-12 && out[1].kind == BranchKind::Refracted);
        Ok(())
    }

    #[test]
    fn vignetting_is_reported() -> TestResult {
        let s = Surface::new(Arc::new(Conic::sphere(50.0)?), Arc::new(Refractive::default()))
            .with_aperture(Aperture::circular(5.0));
        let (inside, _) = trace_one(&s, &z_ray(0.0, 3.0, -5.0)?, 1.0, 1.5)?;
        let (outside, _) = trace_one(&s, &z_ray(0.0, 7.0, -5.0)?, 1.0, 1.5)?;
        assert!(!inside.vignetted && outside.vignetted);
        Ok(())
    }

    #[test]
    fn grating_couples_into_waveguide() -> TestResult {
        // In-coupler: 380 nm pitch on n = 1.8 glass at 532 nm; order +1 is guided.
        let g = Diffractive {
            phase: Arc::new(LinearGrating::along_x(380e-6)),
            side: Side::Transmit,
            design_order: 1,
            orders: vec![-1, 0, 1, 2],
            efficiency: Some(Arc::new(TableEfficiency {
                orders: vec![(0, 0.5), (1, 0.3), (-1, 0.1), (2, 0.1)],
            })),
            guided_order0: false,
        };
        let s = Surface::new(Arc::new(Conic::plane()), Arc::new(g));
        let ray = Ray::new(Vec3::new(0.0, 0.0, -1.0), Vec3::z(), 532.0, 1.0)?;
        let mut out = Vec::new();
        s.trace(&ray, 1e-9, re(1.0), re(1.8), &mut out)?.ok_or("miss")?;
        // Order 2 is evanescent (2·532/380 = 2.8 > 1.8) and is dropped.
        let orders: Vec<_> = out.iter().map(|o| o.kind).collect();
        assert_eq!(
            orders[0],
            BranchKind::Diffracted {
                order: 1,
                side: Side::Transmit
            }
        );
        assert_eq!(out.len(), 3);
        assert!((1.8 * out[0].ray.direction.x - 532.0 / 380.0).abs() < 1e-12);
        assert!((out[0].ray.energy - 0.3).abs() < 1e-12);
        // Guided: TIR at a glass/air face parallel to the grating.
        let back = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 1.0))?);
        let (_, out2) = trace_one(&back, &out[0].ray, 1.8, 1.0)?;
        assert_eq!(out2[0].kind, BranchKind::TotalInternalReflection);
        Ok(())
    }

    #[test]
    fn thin_lens_focuses() -> TestResult {
        let s = Surface::new(Arc::new(Conic::plane()), Arc::new(ThinLens { focal_length_mm: 40.0 }));
        let (_, out) = trace_one(&s, &z_ray(0.0, 4.0, -10.0)?, 1.0, 1.0)?;
        let r = out[0].ray;
        let t = (40.0 - r.origin.z) / r.direction.z;
        assert!(r.at(t).y.abs() < 1e-12);
        assert!((s.paraxial_power(1.0, 1.0, 550.0) - 0.025).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn diffractive_lens_focuses_paraxially() -> TestResult {
        let f = 100.0;
        let s = Surface::new(
            Arc::new(Conic::plane()),
            Arc::new(Diffractive::ideal(
                Arc::new(RadialPhase::lens(f, 550.0)),
                Side::Transmit,
                1,
            )),
        );
        let (_, out) = trace_one(&s, &z_ray(0.0, 0.5, -1.0)?, 1.0, 1.0)?;
        let r = out[0].ray;
        let t = (f - r.origin.z) / r.direction.z;
        assert!(r.at(t).y.abs() < 1e-4, "y at focus {}", r.at(t).y);
        assert!((s.paraxial_power(1.0, 1.0, 550.0) - 1.0 / f).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn mirror_paraxial_power() -> TestResult {
        let s = Surface::new(Arc::new(Conic::sphere(-200.0)?), Arc::new(Reflective::default()));
        // Concave toward incoming light (R < 0): converging, f = 100 mm.
        assert!((s.paraxial_power(1.0, 1.0, 550.0) - 0.01).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn an_interactions_own_coating_wins_over_the_surfaces() -> TestResult {
        // The face says 20 % reflected, the interaction 5 %: the interaction's
        // coating wins, and the face's is the fallback for an uncoated one.
        let branching: Arc<dyn Interaction> = Arc::new(Reflective { branching: true });
        let s = Surface::new(
            Arc::new(Conic::plane()),
            Arc::new(Coated::new(
                Arc::clone(&branching),
                Arc::new(IdealCoating::splitter(0.05)),
            )),
        )
        .with_coating(Arc::new(IdealCoating::splitter(0.2)));
        let (_, out) = trace_one(&s, &z_ray(0.0, 0.0, -1.0)?, 1.5, 1.5)?;
        assert_eq!(out.len(), 2);
        assert!((out[0].ray.energy - 0.05).abs() < 1e-15);
        assert!((out[1].ray.energy - 0.95).abs() < 1e-15);
        // Without a coating of its own the interaction uses the face's.
        let bare =
            Surface::new(Arc::new(Conic::plane()), branching).with_coating(Arc::new(IdealCoating::splitter(0.2)));
        let (_, out) = trace_one(&bare, &z_ray(0.0, 0.0, -1.0)?, 1.5, 1.5)?;
        assert!((out[0].ray.energy - 0.2).abs() < 1e-15);
        assert!((out[1].ray.energy - 0.8).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn a_non_finite_index_is_an_error_before_any_geometry() -> TestResult {
        // The surface is behind the ray, so it would be a plain miss: the
        // index is checked first, and the caller learns why.
        let s = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()));
        let ray = Ray::new(Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, -1.0), 550.0, 1.0)?;
        let mut out = Vec::new();
        for (n1, n2) in [(f64::NAN, 1.5), (1.0, f64::INFINITY)] {
            let error = s.trace(&ray, 1e-9, re(n1), re(n2), &mut out).err();
            assert!(matches!(error, Some(Error::InvalidParameter(_))), "{error:?}");
        }
        assert!(out.is_empty(), "nothing may be produced for an undefined index");
        // A hit is refused the same way, whatever the geometry.
        let hit = s.intersect(&z_ray(0.0, 0.0, -1.0)?, 1e-9)?.ok_or("miss")?;
        let error = s.interact(&hit, re(f64::NAN), re(1.5), &mut out).err();
        assert!(matches!(error, Some(Error::InvalidParameter(_))), "{error:?}");
        assert!(out.is_empty());
        Ok(())
    }
}
