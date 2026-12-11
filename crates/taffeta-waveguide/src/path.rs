//! Records of the rays a trace followed.
//!
//! A [`PathRecord`] is the ordered list of interactions one branch went
//! through, which is what a stray-light report or an eyebox study needs when
//! it asks *where* the light came from rather than how much of it there was.
//! Recording costs one allocation per branched ray, so it is switched off by
//! default through [`crate::trace::TraceConfig::max_paths`].

use taffeta_core::{BranchKind, Vec3};

/// One interaction of a traced branch.
#[derive(Debug, Clone, PartialEq)]
pub struct PathStep {
    /// Surface index in the scene.
    pub surface: usize,
    /// How the ray left the surface.
    pub kind: BranchKind,
    /// Energy carried by the outgoing ray.
    pub energy: f64,
    /// Global hit point in mm.
    pub point: Vec3,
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
        PathStep { surface, kind, energy, point: Vec3::new(surface as f64, 0.0, 0.0) }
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
