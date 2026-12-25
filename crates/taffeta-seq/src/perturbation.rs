//! Manufacturing perturbations on a built sequential system.
//!
//! [`SequentialSystem::perturbed`] takes a list of [`SurfacePerturbation`]s and
//! returns a copy of the system with those swaps applied. It clones the built
//! stack rather than rebuilding from rows, so catalogue lookups, stop roles and
//! the order of the surfaces are untouched. Every field of a perturbation is
//! optional: geometry, the medium after a surface, its thickness to the next
//! surface, a surface-local centering break ([`crate::SeqSurface::local_break`])
//! and a rigid motion in the system's global frame, for a part that sits wrongly
//! in its mount.
//!
//! # Rigid motions
//!
//! A mounting error moves several rows together, so it is given as one
//! [`Frame`] in global coordinates that every row of the part shares
//! ([`SurfacePerturbation::with_rigid_motion`]). It is applied after every
//! other field, so it carries the part with its own surface errors in it. A row
//! that appears twice in the stack, as in a double pass, gets the same motion
//! at both places.
//!
//! The rows are then placed at `M·F`, `F` being the frame they had. Written
//! back into the stack, the axial part of a motion goes into the gaps before
//! and after the row and the rest into its local break. So the first-order
//! model, which reads gaps and not local breaks, sees a part that slid along
//! the axis, and the axis carried to rows without a motion stays where it was.
//! The object stays too: when the first row slides, a finite object distance
//! changes with it.
//!
//! A perturbation that changes nothing leaves the system bit for bit identical
//! to the nominal one. A geometry replacement with a zero [`SagDelta`](taffeta_core::SagDelta)
//! also stays on the base geometry's packet fast path.

use std::sync::Arc;

use taffeta_core::geometry::Geometry;
use taffeta_core::material::Material;
use taffeta_core::{CoordinateBreak, Frame, Vec3};

use crate::error::{Result, SeqError};
use crate::system::{AxisConvention, Conjugate, SeqSurface, SequentialSystem};

/// Below this a length (mm) or an angle (degrees) left over from composing
/// frames is round-off.
const ROUND_OFF: f64 = 1e-12;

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
    /// A rigid motion in the system's global frame: a point `p` of the surface
    /// goes to `motion.to_global_point(p)`. Applied after every other field of
    /// every entry; see the module documentation.
    pub motion: Option<Frame>,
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

    /// Moves this surface by a rigid motion in the global frame, leaving the
    /// rows without one in place.
    #[must_use]
    pub fn with_rigid_motion(mut self, motion: Frame) -> Self {
        self.motion = Some(motion);
        self
    }

    /// Whether this entry changes none of the fields.
    #[must_use]
    pub fn is_noop(&self) -> bool {
        self.geometry.is_none()
            && self.medium_after.is_none()
            && self.thickness_mm.is_none()
            && self.local_break.is_none()
            && self.motion.is_none()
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
    ///
    /// Rigid motions need the frames of the system. A system whose frames
    /// cannot be built keeps its rows where they were, and fails with the
    /// reason when it is resolved.
    #[must_use]
    pub fn perturbed(&self, perturbations: &[SurfacePerturbation]) -> Self {
        let mut system = self.clone();
        for perturbation in perturbations {
            let Some(surface) = system.surfaces.get_mut(perturbation.surface) else {
                continue;
            };
            apply(surface, perturbation);
        }
        if let Some(motions) = motions(system.surfaces.len(), perturbations) {
            system = moved(&system, &motions).unwrap_or(system);
        }
        system
    }

    /// [`Self::perturbed`], reporting an unknown surface, a non-finite
    /// thickness, a break that cannot be built or a rigid motion that leaves
    /// no valid stack.
    ///
    /// # Errors
    /// [`SeqError::IndexOutOfRange`] for a surface the system does not have,
    /// and [`SeqError::InvalidSurface`] for a non-finite thickness or invalid
    /// local break. With a rigid motion also the errors of
    /// [`SequentialSystem::frames`].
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
        match motions(system.surfaces.len(), perturbations) {
            Some(motions) => moved(&system, &motions),
            None => Ok(system),
        }
    }
}

/// The motion of every row, or `None` when none moves. A later entry replaces
/// an earlier one, as for the other fields.
fn motions(count: usize, perturbations: &[SurfacePerturbation]) -> Option<Vec<Option<Frame>>> {
    let mut motions = vec![None; count];
    for perturbation in perturbations {
        if let (Some(slot), Some(motion)) = (motions.get_mut(perturbation.surface), perturbation.motion) {
            *slot = Some(motion);
        }
    }
    motions.iter().any(Option::is_some).then_some(motions)
}

/// The frames the axis is carried in: those of the stack without local breaks.
fn carried_frames(system: &SequentialSystem) -> Result<Vec<Frame>> {
    let mut bare = system.clone();
    for surface in &mut bare.surfaces {
        surface.local_break = None;
    }
    bare.frames()
}

/// The stack with every row at `motion · frame`; see the module documentation.
fn moved(system: &SequentialSystem, motions: &[Option<Frame>]) -> Result<SequentialSystem> {
    let folds = system.folds_at_mirrors();
    let before = carried_frames(system)?;
    let mut placed = Vec::with_capacity(before.len());
    for (row, (frame, surface)) in before.iter().zip(&system.surfaces).enumerate() {
        placed.push(match &surface.local_break {
            Some(local) => frame.then(
                &local
                    .to_frame()
                    .map_err(|error| SeqError::surface(row, error.to_string()))?,
            ),
            None => *frame,
        });
    }
    let shifts: Vec<Vec3> = placed
        .iter()
        .zip(motions)
        .map(|(frame, motion)| {
            motion.map_or_else(Vec3::zeros, |motion| {
                motion.to_global_point(frame.origin()) - frame.origin()
            })
        })
        .collect();

    let mut result = system.clone();
    // The direction each gap runs in: the carried axis, turned at a mirror of
    // a folded stack.
    let mut along = Vec3::z();
    for (row, surface) in result.surfaces.iter_mut().enumerate() {
        let axis = before[row].axis();
        along = if folds && surface.surface.interaction.is_reflective() {
            taffeta_core::snell::reflect(&along, &-axis)
        } else {
            axis
        };
        if let Some(next) = shifts.get(row + 1) {
            let change = (next - shifts[row]).dot(&along);
            if change != 0.0 {
                surface.thickness_mm += change;
            }
        }
    }
    let slide = shifts[0].dot(&before[0].axis());
    if slide != 0.0 {
        let step = Frame::translation(Vec3::new(0.0, 0.0, slide))?;
        let first = &mut result.surfaces[0];
        let nominal = match &first.break_before {
            Some(b) => b.to_frame()?.then(&step),
            None => step,
        };
        first.break_before = Some(CoordinateBreak::from_frame(&nominal));
        if let Conjugate::Finite { distance_mm } = &mut result.conjugate {
            *distance_mm += slide;
        }
    }
    // A gap that changed its sign must not change how the stack is read.
    if result.folds_at_mirrors() != folds {
        result.axis = if folds {
            AxisConvention::Folded
        } else {
            AxisConvention::AsWritten
        };
    }

    let after = carried_frames(&result)?;
    for (row, surface) in result.surfaces.iter_mut().enumerate() {
        let target = motions[row].map_or(placed[row], |motion| motion.then(&placed[row]));
        // A row that kept its place keeps its own local break, digit for digit.
        if motions[row].is_none()
            && is_round_off(&CoordinateBreak::from_frame(&after[row].inverse().then(&before[row])))
        {
            continue;
        }
        let mut local = CoordinateBreak::from_frame(&after[row].inverse().then(&target));
        for value in local.decenter_mm.iter_mut().chain(local.tilt_deg.iter_mut()) {
            if value.abs() <= ROUND_OFF {
                *value = 0.0;
            }
        }
        surface.local_break = (local != CoordinateBreak::default()).then_some(local);
    }
    Ok(result)
}

fn is_round_off(local: &CoordinateBreak) -> bool {
    local
        .decenter_mm
        .iter()
        .chain(local.tilt_deg.iter())
        .all(|value| value.abs() <= ROUND_OFF)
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
