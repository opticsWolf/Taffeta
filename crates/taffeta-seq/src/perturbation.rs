//! Manufacturing perturbations on a built sequential system.
//!
//! [`SequentialSystem::perturbed`] takes a list of [`SurfacePerturbation`]s and
//! returns a copy of the system with those swaps applied. It clones the built
//! stack rather than rebuilding from rows, so catalogue lookups, stop roles and
//! the order of the surfaces are untouched. Every field of a perturbation is
//! optional: geometry, the medium after a surface, its thickness to the next
//! surface, and a surface-local centering break ([`crate::SeqSurface::local_break`]).
//!
//! A perturbation that changes nothing leaves the system bit for bit identical
//! to the nominal one. A geometry replacement with a zero [`SagDelta`](taffeta_core::SagDelta)
//! also stays on the base geometry's packet fast path.

use std::sync::Arc;

use taffeta_core::CoordinateBreak;
use taffeta_core::geometry::Geometry;
use taffeta_core::material::Material;

use crate::error::{Result, SeqError};
use crate::system::{SeqSurface, SequentialSystem};

/// One swap on a surface of a built [`SequentialSystem`].
///
/// A surface can carry several entries in one slice, for example one for a
/// geometry tolerance and one for a material or thickness shift. Entries are
/// applied in slice order: fields left `None` keep their current value, and a
/// later `Some` replaces the value of the same field.
#[derive(Debug, Clone, Default)]
pub struct SurfacePerturbation {
    /// The surface to change, zero-based in stack order.
    pub surface: usize,
    /// Replacement geometry, for a radius or form tolerance.
    pub geometry: Option<Arc<dyn Geometry>>,
    /// Replacement medium after the surface, for an index or dispersion shift.
    pub medium_after: Option<Arc<dyn Material>>,
    /// Replacement axial distance to the next surface in mm, for a thickness
    /// tolerance.
    pub thickness_mm: Option<f64>,
    /// A surface-local centering break (the break half of a break/return pair),
    /// for a centering tolerance. It moves this surface only; the next surface
    /// stays where the nominal axis puts it.
    pub local_break: Option<CoordinateBreak>,
}

impl SurfacePerturbation {
    /// An empty perturbation targeting `surface`: nothing changes.
    #[must_use]
    pub fn new(surface: usize) -> Self {
        Self {
            surface,
            ..Self::default()
        }
    }

    /// Replaces the surface's geometry.
    #[must_use]
    pub fn with_geometry(mut self, geometry: Arc<dyn Geometry>) -> Self {
        self.geometry = Some(geometry);
        self
    }

    /// Replaces the medium after the surface.
    #[must_use]
    pub fn with_medium_after(mut self, medium: Arc<dyn Material>) -> Self {
        self.medium_after = Some(medium);
        self
    }

    /// Replaces the distance from this surface to the next, in mm.
    #[must_use]
    pub fn with_thickness_mm(mut self, thickness_mm: f64) -> Self {
        self.thickness_mm = Some(thickness_mm);
        self
    }

    /// Moves this surface by a local break, leaving its neighbours in place.
    #[must_use]
    pub fn with_local_break(mut self, local_break: CoordinateBreak) -> Self {
        self.local_break = Some(local_break);
        self
    }

    /// Whether this entry changes none of the four fields.
    #[must_use]
    pub fn is_noop(&self) -> bool {
        self.geometry.is_none()
            && self.medium_after.is_none()
            && self.thickness_mm.is_none()
            && self.local_break.is_none()
    }
}

impl SequentialSystem {
    /// Returns a copy of this built system with the perturbations applied.
    ///
    /// The system is cloned, not rebuilt from rows, so materials resolved by
    /// name and solved geometry are kept as they are. A perturbation whose
    /// surface index is out of range is ignored here; [`Self::try_perturbed`]
    /// reports it instead. A zero-valued perturbation leaves the system bit for
    /// bit identical to the nominal one.
    #[must_use]
    pub fn perturbed(&self, perturbations: &[SurfacePerturbation]) -> Self {
        let mut system = self.clone();
        for perturbation in perturbations {
            let Some(surface) = system.surfaces.get_mut(perturbation.surface) else {
                continue;
            };
            apply(surface, perturbation);
        }
        system
    }

    /// [`Self::perturbed`], reporting an unknown surface, a non-finite
    /// thickness or a break that cannot be built.
    ///
    /// # Errors
    /// [`SeqError::IndexOutOfRange`] for a surface the system does not have,
    /// and [`SeqError::InvalidSurface`] for a non-finite thickness or invalid
    /// local break.
    pub fn try_perturbed(&self, perturbations: &[SurfacePerturbation]) -> Result<Self> {
        let mut system = self.clone();
        for perturbation in perturbations {
            let count = system.surfaces.len();
            let surface = system
                .surfaces
                .get_mut(perturbation.surface)
                .ok_or(SeqError::IndexOutOfRange {
                    index: perturbation.surface,
                    count,
                })?;
            if let Some(thickness_mm) = perturbation.thickness_mm
                && !thickness_mm.is_finite()
            {
                return Err(SeqError::surface(
                    perturbation.surface,
                    format!("thickness must be finite, got {thickness_mm}"),
                ));
            }
            if let Some(local_break) = &perturbation.local_break {
                local_break
                    .to_frame()
                    .map_err(|error| SeqError::surface(perturbation.surface, error.to_string()))?;
            }
            apply(surface, perturbation);
        }
        Ok(system)
    }
}

fn apply(surface: &mut SeqSurface, perturbation: &SurfacePerturbation) {
    if let Some(geometry) = &perturbation.geometry {
        surface.surface.geometry = Arc::clone(geometry);
    }
    if let Some(medium) = &perturbation.medium_after {
        surface.medium_after = Arc::clone(medium);
    }
    if let Some(thickness_mm) = perturbation.thickness_mm {
        surface.thickness_mm = thickness_mm;
    }
    if let Some(local_break) = perturbation.local_break {
        surface.local_break = (local_break != CoordinateBreak::default()).then_some(local_break);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_empty_perturbation_is_a_noop() {
        let p = SurfacePerturbation::new(3);
        assert!(p.is_noop());
        assert_eq!(p.surface, 3);
        let p = SurfacePerturbation::new(0).with_thickness_mm(2.0);
        assert!(!p.is_noop());
    }
}
