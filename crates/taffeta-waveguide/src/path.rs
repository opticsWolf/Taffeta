//! Records of the rays a trace followed.
//!
//! A [`PathRecord`] is the ordered list of interactions one branch went
//! through, which is what a stray-light report or an eyebox study needs when
//! it asks *where* the light came from rather than how much of it there was.
//! Recording costs one allocation per branched ray, so it is switched off by
//! default through [`crate::trace::TraceConfig::max_paths`].

use taffeta_core::polarization::ComplexField;
use taffeta_core::{BranchKind, Vec3};

/// One interaction of a traced branch.
#[derive(Debug, Clone, PartialEq)]
pub struct PathStep {
    /// Surface index in the scene.
    pub surface: usize,
    /// How the ray left the surface.
    pub kind: BranchKind,
    /// Energy carried by the outgoing ray — in a polarized trace, `|E|²`.
    pub energy: f64,
    /// Global hit point in mm.
    pub point: Vec3,
    /// The direction the branch left the surface in, unit, in world
    /// coordinates.
    ///
    /// A path record is a record of *travel*: the points say where the light was
    /// and this says where it went next, so the segment between two steps is
    /// `point` to `point` along `direction`, and a step's field can be checked
    /// against the ray it rides — which is what
    /// [`taffeta_core::polarization::invariants`] does with it.
    pub direction: Vec3,
    /// The field the branch carried after this step, in world coordinates, or
    /// `None` in a scalar trace.
    ///
    /// This is the whole reason a polarized path is worth recording: two paths
    /// with the same energy can arrive with orthogonal fields, and only the
    /// fields say so.
    pub field: Option<ComplexField>,
}

/// The interactions one branch of a trace went through, in order.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PathRecord {
    /// The steps, first interaction first.
    pub steps: Vec<PathStep>,
}

impl PathRecord {
    /// Steps of the record.
    #[must_use]
    pub fn len(&self) -> usize {
        self.steps.len()
    }

    /// Whether the record has no steps.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.steps.is_empty()
    }

    /// Energy the branch carried after the last step.
    #[must_use]
    pub fn final_energy(&self) -> f64 {
        self.steps.last().map_or(0.0, |s| s.energy)
    }

    /// The surface indices, in order.
    pub fn surface_ids(&self) -> impl Iterator<Item = usize> + '_ {
        self.steps.iter().map(|s| s.surface)
    }

    /// The branch kinds, in order.
    pub fn kinds(&self) -> impl Iterator<Item = BranchKind> + '_ {
        self.steps.iter().map(|s| s.kind)
    }

    /// The field the branch carried after the last step, when the trace was
    /// polarized.
    #[must_use]
    pub fn final_field(&self) -> Option<&ComplexField> {
        self.steps.last().and_then(|s| s.field.as_ref())
    }

    /// Number of steps that recorded a field, i.e. whether this record came from
    /// a polarized trace.
    #[must_use]
    pub fn polarized_steps(&self) -> usize {
        self.steps.iter().filter(|s| s.field.is_some()).count()
    }

    /// Number of total-internal-reflection steps.
    #[must_use]
    pub fn tir_count(&self) -> usize {
        self.steps.iter().filter(|s| s.kind == BranchKind::TotalInternalReflection).count()
    }

    /// The diffraction orders taken, in order of occurrence.
    #[must_use]
    pub fn orders(&self) -> Vec<i32> {
        self.steps
            .iter()
            .filter_map(|s| match s.kind {
                BranchKind::Diffracted { order, .. } => Some(order),
                _ => None,
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use taffeta_core::snell::Side;

    fn step(surface: usize, kind: BranchKind, energy: f64) -> PathStep {
        PathStep {
            surface,
            kind,
            energy,
            point: Vec3::new(surface as f64, 0.0, 0.0),
            direction: Vec3::z(),
            field: None,
        }
    }

    /// A step with a field, the way a polarized trace writes one.
    fn polarized_step(surface: usize, energy: f64, field: ComplexField) -> PathStep {
        PathStep { field: Some(field), ..step(surface, BranchKind::Reflected, energy) }
    }

    #[test]
    fn an_empty_record_is_harmless() {
        let record = PathRecord::default();
        assert!(record.is_empty());
        assert_eq!(record.len(), 0);
        assert!(record.final_energy().abs() < 1e-15);
        assert!(record.surface_ids().next().is_none());
        assert!(record.orders().is_empty());
        assert_eq!(record.tir_count(), 0);
    }

    #[test]
    fn a_polarized_record_carries_its_fields() {
        let field = taffeta_core::polarization::as_complex(&Vec3::new(0.0, 1.0, 0.0));
        let record = PathRecord { steps: vec![polarized_step(1, 0.5, field)] };
        assert_eq!(record.polarized_steps(), 1);
        let power: f64 = record.final_field().map_or(0.0, |e| e.iter().map(|z| z.norm_sqr()).sum());
        assert!((power - 1.0).abs() < 1e-15);
        assert!(PathRecord::default().final_field().is_none());
        assert_eq!(PathRecord::default().polarized_steps(), 0);
    }

    #[test]
    fn a_record_reports_its_own_contents() {
        let record = PathRecord {
            steps: vec![
                step(2, BranchKind::Diffracted { order: 1, side: Side::Transmit }, 0.9),
                step(0, BranchKind::TotalInternalReflection, 0.9),
                step(2, BranchKind::Diffracted { order: -1, side: Side::Transmit }, 0.3),
                step(0, BranchKind::TotalInternalReflection, 0.3),
            ],
        };
        assert_eq!(record.len(), 4);
        assert_eq!(record.surface_ids().collect::<Vec<_>>(), vec![2, 0, 2, 0]);
        assert_eq!(record.tir_count(), 2);
        assert_eq!(record.orders(), vec![1, -1]);
        assert!((record.final_energy() - 0.3).abs() < 1e-15);
        assert_eq!(record.kinds().filter(|k| k.crosses()).count(), 2);
    }
}
