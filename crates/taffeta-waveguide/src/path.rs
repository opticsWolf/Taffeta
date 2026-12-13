//! Records of the rays a trace followed.
//!
//! A [`PathRecord`] is the ordered list of interactions one branch went
//! through, which is what a stray-light report or an eyebox study needs when
//! it asks *where* the light came from rather than how much of it there was.
//! Recording costs one allocation per branched ray, so it is switched off by
//! default through [`crate::trace::TraceConfig::max_paths`].
//!
//! Each step carries the segment that ended at it — the distance from the
//! previous step, and the index of the medium it crossed — so a record is also a
//! **path length**: [`PathRecord::path_mm`] is the geometric length of the branch
//! and [`PathRecord::opl_mm`] its optical length. Both are summed with
//! [`CompensatedSum`], because a guided branch is fifty or a hundred segments and
//! a plain `+=` loses a digit per bounce: on a 1e4 mm optical path that is 3e-11
//! mm, which is a hundred times the coherence a stray-light or wavefront budget
//! is read to. The accumulation happens once, in the readout, so a record costs
//! its two fields per step and the trace pays nothing when recording is off.

use taffeta_core::compensated::CompensatedSum;
use taffeta_core::interaction::InteractionKind;
use taffeta_core::polarization::ComplexField;
use taffeta_core::snell::Side;
use taffeta_core::{BranchKind, Vec3};

/// Initial 64-bit path key for a launched ray before any surface interaction.
///
/// The golden-ratio fractional constant (`⌊2⁶⁴ / φ⌋`), matching the SplitMix64
/// state increment.
pub const PATH_KEY_SEED: u64 = 0x9E37_79B9_7F4A_7C15;

/// SplitMix64 (`fmix64`) bijective 64-bit avalanche finaliser.
#[must_use]
#[inline]
const fn splitmix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Mixes one interaction step into an incremental 64-bit path key.
///
/// Each step folds `(surface, interaction, branch_kind, diffraction_order, side)`
/// into the running key via a fixed, platform-independent SplitMix64 avalanche
/// step with no external hashing dependency. The left rotation of `key` breaks
/// commutativity and prevents repeated identical steps from cancelling.
#[must_use]
#[inline]
pub fn mix_path_key(key: u64, surface: usize, interaction: InteractionKind, branch: BranchKind) -> u64 {
    mix_path_key_with_region(key, surface, 0, interaction, branch)
}

/// Mixes one interaction step — including the sub-region identifier on a
/// composite ([`crate::Regional`]) surface — into an incremental 64-bit path
/// key.
#[must_use]
#[inline]
pub fn mix_path_key_with_region(
    key: u64,
    surface: usize,
    region: usize,
    interaction: InteractionKind,
    branch: BranchKind,
) -> u64 {
    let ik: u64 = match interaction {
        InteractionKind::Refract => 1,
        InteractionKind::Reflect => 2,
        InteractionKind::Diffract => 3,
        InteractionKind::ThinLens => 4,
        InteractionKind::PassThrough => 5,
        InteractionKind::Absorb => 6,
        InteractionKind::Composite => 7,
    };
    let (bk, order_bits): (u64, u64) = match branch {
        BranchKind::Refracted => (1, 0),
        BranchKind::Reflected => (2, 0),
        BranchKind::TotalInternalReflection => (3, 0),
        BranchKind::Transmitted => (4, 0),
        BranchKind::Diffracted { order, side } => {
            let s = match side {
                Side::Transmit => 5,
                Side::Reflect => 6,
            };
            (s, u64::from(order.cast_unsigned()))
        }
    };
    let tag = (ik << 36) | (bk << 32) | order_bits;
    let reg_mix = (region as u64).wrapping_mul(0x94D0_49BB_1331_11EB);
    let mixed = key.rotate_left(13) ^ (surface as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9) ^ reg_mix ^ tag;
    splitmix64(mixed)
}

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
    /// Length of the segment that ended at this step, in mm: the distance from
    /// the previous step's point — or from the launch, for the first step.
    pub segment_mm: f64,
    /// Real part of the index the segment was travelled in.
    ///
    /// The medium the ray arrived *from*, so `n_before × segment_mm` is the
    /// optical length of that segment. A polarized trace's index would be complex;
    /// this is the real part, which is what an optical path length means.
    pub n_before: f64,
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

    /// Geometric length of the branch in mm: the sum of its segments.
    ///
    /// Summed with [`CompensatedSum`] in step order, so the total is one rounding
    /// of the exact sum of the segments rather than `n` of them. A branch that
    /// went nowhere has length zero.
    #[must_use]
    pub fn path_mm(&self) -> f64 {
        CompensatedSum::of(self.steps.iter().map(|step| step.segment_mm)).value()
    }

    /// Optical length of the branch in mm: the sum of `n_before × segment_mm`.
    ///
    /// The same compensated accumulation as [`PathRecord::path_mm`], over the
    /// optical length of each segment. `n_before` is the medium the segment was
    /// travelled in, so a path that zig-zags inside a plate and refracts out at the
    /// end counts each part in the medium it was in.
    #[must_use]
    pub fn opl_mm(&self) -> f64 {
        CompensatedSum::of(self.steps.iter().map(|step| step.n_before * step.segment_mm)).value()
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
        self.steps
            .iter()
            .filter(|s| s.kind == BranchKind::TotalInternalReflection)
            .count()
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
            segment_mm: 1.0,
            n_before: 1.0,
            field: None,
        }
    }

    /// A step with a field, the way a polarized trace writes one.
    fn polarized_step(surface: usize, energy: f64, field: ComplexField) -> PathStep {
        PathStep {
            field: Some(field),
            ..step(surface, BranchKind::Reflected, energy)
        }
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
        assert_eq!(record.path_mm(), 0.0);
        assert_eq!(record.opl_mm(), 0.0);
    }

    #[test]
    fn a_record_measures_its_own_path() {
        // Two steps of 1 mm in air, then one of 1 mm in glass: the geometric
        // length is 3 mm and the optical length 1 + 1 + 1.5.
        let mut steps = vec![
            step(0, BranchKind::Refracted, 0.9),
            step(0, BranchKind::TotalInternalReflection, 0.9),
        ];
        steps.push(PathStep {
            n_before: 1.5,
            ..step(0, BranchKind::Refracted, 0.81)
        });
        let record = PathRecord { steps };
        assert!((record.path_mm() - 3.0).abs() < 1e-15);
        assert!((record.opl_mm() - 3.5).abs() < 1e-15);
    }

    #[test]
    fn a_polarized_record_carries_its_fields() {
        let field = taffeta_core::polarization::as_complex(&Vec3::new(0.0, 1.0, 0.0));
        let record = PathRecord {
            steps: vec![polarized_step(1, 0.5, field)],
        };
        assert_eq!(record.polarized_steps(), 1);
        let power: f64 = record
            .final_field()
            .map_or(0.0, |e| e.iter().map(|z| z.norm_sqr()).sum());
        assert!((power - 1.0).abs() < 1e-15);
        assert!(PathRecord::default().final_field().is_none());
        assert_eq!(PathRecord::default().polarized_steps(), 0);
    }

    #[test]
    fn a_record_reports_its_own_contents() {
        let record = PathRecord {
            steps: vec![
                step(
                    2,
                    BranchKind::Diffracted {
                        order: 1,
                        side: Side::Transmit,
                    },
                    0.9,
                ),
                step(0, BranchKind::TotalInternalReflection, 0.9),
                step(
                    2,
                    BranchKind::Diffracted {
                        order: -1,
                        side: Side::Transmit,
                    },
                    0.3,
                ),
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
