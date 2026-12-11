//! Pupil maps of a polarized trace: the power a given input state gets through,
//! and the diattenuation and retardance of the path it took.
//!
//! The scalar analyses bin an image point and read the optical path; a
//! polarization analysis wants two more numbers per pupil point, and both come
//! from the accumulated 3×3 matrix of [`trace_polarized`]:
//!
//! - the **power** the input state got through, `|E_out|²`, which for a unit
//!   state is also the transmission — it equals the scalar trace's throughput
//!   only where the surfaces carry physical losses (see the
//!   [module docs](crate::polarized));
//! - the **diattenuation** and **retardance** of the accumulated matrix in
//!   Chipman's sense, which say how strongly the path separates the two
//!   polarizations and how much phase it puts between them.
//!
//! A pupil map samples the existing [`PupilPattern`], so the same points serve
//! the scalar analyses and this one, and a reader can compare a spot diagram at
//! `pupil` with the power collected there.

use taffeta_core::polarization::JonesVector;

use crate::aiming::{AimingMode, Launcher};
use crate::error::Result;
use crate::field::{Field, Pupil};
use crate::polarized::trace_polarized;
use crate::system::ResolvedSystem;
use crate::trace::BlockReason;

use super::sampling::PupilPattern;

/// One pupil sample of a polarized trace.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PolarizedPupilPoint {
    /// Normalized pupil coordinate the ray was launched for.
    pub pupil: Pupil,
    /// `|E|²` at the last surface reached, for the map's input state; `None`
    /// when the ray never met a surface.
    pub power: Option<f64>,
    /// The same trace's scalar throughput times the launched power, for
    /// comparison.
    pub scalar_power: Option<f64>,
    /// Chipman's diattenuation of the accumulated matrix.
    pub diattenuation: Option<f64>,
    /// Chipman's retardance of the accumulated matrix, in radians.
    pub retardance: Option<f64>,
    /// Why the ray did not reach the image, if it did not.
    pub blocked: Option<BlockReason>,
}

/// A pupil map of a polarized trace.
#[derive(Debug, Clone, PartialEq)]
pub struct PolarizedPupilMap {
    /// The field the map was traced for.
    pub field: Field,
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// The input state, written in the `(ŝ, p̂_in)` basis of each ray's first
    /// surface.
    pub input: JonesVector,
    /// The samples, in pattern order.
    pub points: Vec<PolarizedPupilPoint>,
}

impl PolarizedPupilMap {
    /// Traces the pattern through the system.
    ///
    /// # Errors
    /// The launch errors of [`Launcher::launch`] and the trace's own.
    pub fn compute(
        system: &ResolvedSystem,
        field: Field,
        wavelength_nm: f64,
        pattern: PupilPattern,
        mode: AimingMode,
        input: JonesVector,
    ) -> Result<Self> {
        let launcher = Launcher::new(system, wavelength_nm)?.with_mode(mode);
        Self::compute_with(&launcher, field, pattern, input)
    }

    /// Traces the pattern with a prepared launcher.
    ///
    /// # Errors
    /// As [`Self::compute`].
    pub fn compute_with(
        launcher: &Launcher<'_>,
        field: Field,
        pattern: PupilPattern,
        input: JonesVector,
    ) -> Result<Self> {
        let mut points = Vec::with_capacity(pattern.count());
        for pupil in pattern.points() {
            let ray = launcher.launch(field, pupil)?;
            let traced = trace_polarized(launcher.system(), &ray, &input)?;
            let reached = !traced.steps.is_empty();
            let jones = traced.jones();
            points.push(PolarizedPupilPoint {
                pupil,
                power: reached.then(|| traced.power()),
                scalar_power: reached.then(|| traced.scalar_power()),
                diattenuation: jones.map(|j| j.diattenuation()),
                retardance: jones.and_then(|j| j.retardance()),
                blocked: traced.trace.blocked,
            });
        }
        Ok(Self { field, wavelength_nm: launcher.wavelength_nm(), input, points })
    }

    /// Number of rays that reached a surface.
    #[must_use]
    pub fn used(&self) -> usize {
        self.points.iter().filter(|p| p.power.is_some()).count()
    }

    /// Number of rays the aperture, a miss, absorption or an evanescent order
    /// removed.
    #[must_use]
    pub fn blocked(&self) -> usize {
        self.points.iter().filter(|p| p.blocked.is_some()).count()
    }

    /// The powers of the samples that reached a surface.
    #[must_use]
    pub fn powers(&self) -> Vec<f64> {
        self.points.iter().filter_map(|p| p.power).collect()
    }

    /// The scalar throughputs of the samples that reached a surface.
    #[must_use]
    pub fn scalar_powers(&self) -> Vec<f64> {
        self.points.iter().filter_map(|p| p.scalar_power).collect()
    }

    /// Arithmetic mean of the powers, 0 when no ray reached a surface.
    #[must_use]
    pub fn mean_power(&self) -> f64 {
        mean(&self.powers())
    }

    /// Smallest power of the samples that reached a surface, 0 when there are
    /// none.
    #[must_use]
    pub fn min_power(&self) -> f64 {
        let powers = self.powers();
        if powers.is_empty() { 0.0 } else { powers.into_iter().fold(f64::INFINITY, f64::min) }
    }

    /// Largest power of the samples that reached a surface.
    #[must_use]
    pub fn max_power(&self) -> f64 {
        self.powers().into_iter().fold(0.0, f64::max)
    }

    /// Mean diattenuation over the samples that have one.
    #[must_use]
    pub fn mean_diattenuation(&self) -> f64 {
        mean(&self.points.iter().filter_map(|p| p.diattenuation).collect::<Vec<_>>())
    }

    /// Mean retardance over the samples that have one, in radians.
    #[must_use]
    pub fn mean_retardance(&self) -> f64 {
        mean(&self.points.iter().filter_map(|p| p.retardance).collect::<Vec<_>>())
    }

    /// The power at the pupil centre (the chief ray), when it reached a surface.
    #[must_use]
    pub fn chief_power(&self) -> Option<f64> {
        self.points.iter().find(|p| p.pupil == Pupil::on_axis()).and_then(|p| p.power)
    }
}

/// The arithmetic mean of `values`, 0 for an empty set.
fn mean(values: &[f64]) -> f64 {
    if values.is_empty() { 0.0 } else { values.iter().sum::<f64>() / values.len() as f64 }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    use taffeta_core::coating::FresnelCoating;
    use taffeta_core::geometry::Conic;
    use taffeta_core::interaction::Refractive;
    use taffeta_core::material::{Constant, Material, Vacuum};
    use taffeta_core::{Frame, Surface, Vec3};

    use crate::system::{Conjugate, SeqSurface, SequentialSystem};

    /// A flat plate of glass with a Fresnel coating on both faces, stopped at
    /// the first one so the launcher has an entrance pupil.
    fn plate() -> Result<ResolvedSystem> {
        let mut system = SequentialSystem::new(Arc::new(Vacuum) as Arc<dyn Material>, Conjugate::Infinite);
        let glass = Arc::new(Constant::real("glass", 1.5)) as Arc<dyn Material>;
        for (i, (z, after)) in [(0.0, glass.clone()), (5.0, Arc::new(Vacuum) as Arc<dyn Material>)]
            .into_iter()
            .enumerate()
        {
            let mut surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z))?)
                .with_coating(Arc::new(FresnelCoating));
            if i == 0 {
                surface = surface.with_aperture(taffeta_core::Aperture::circular(13.0));
            }
            system.push(SeqSurface::new(surface, after, 10.0));
        }
        system.with_stop(0)?.resolve()
    }

    #[test]
    fn the_map_is_one_sample_per_pupil_point_in_pattern_order() -> Result<()> {
        let resolved = plate()?;
        let pattern = PupilPattern::hexapolar(2);
        // A pupil radius inside the stop, so the outer ring is not exactly on
        // the rim of the aperture (that rounding is not the subject here).
        let launcher = Launcher::new(&resolved, 550.0)?.with_pupil_radius(11.0);
        let map = PolarizedPupilMap::compute_with(&launcher, Field::on_axis(), pattern, JonesVector::linear_horizontal())?;
        assert_eq!(map.points.len(), pattern.count());
        assert_eq!(map.points.len(), 1 + 3 * 2 * 3);
        assert_eq!(map.points[0].pupil, Pupil::on_axis());
        assert_eq!(map.used(), pattern.count());
        assert_eq!(map.blocked(), 0);
        assert!(map.chief_power().is_some());
        // On axis: two normal-incidence faces, each transmitting the s/p average
        // of 0.96, and the frustum does not change with the pupil coordinate
        // because a plate has no power.
        let power = map.chief_power().unwrap_or_default();
        let one_face = taffeta_core::fresnel::power(1.0, taffeta_core::fresnel::Index::new(1.5, 0.0), 1.0);
        assert!((power - one_face.t() * one_face.t()).abs() < 1e-12, "{power}");
        // s and p are equal everywhere here, so there is no diattenuation and no
        // retardance: the plate is a scalar attenuator.
        assert!(map.mean_diattenuation() < 1e-12);
        assert!(map.mean_retardance() < 1e-12);
        assert!(map.max_power() >= map.min_power());
        assert!((map.max_power() - map.min_power()).abs() < 1e-12, "a plate has no field dependence");
        Ok(())
    }

    #[test]
    fn a_polarized_map_separates_the_two_states_of_a_tilted_plate() -> Result<()> {
        // The same plate, sampled across a field: the off-axis rays meet the
        // faces at an angle, so s and p part and the two states no longer agree.
        let resolved = plate()?;
        let horizontal = PolarizedPupilMap::compute(
            &resolved,
            Field::angle_y(10.0),
            550.0,
            PupilPattern::rectangular(3, 3),
            AimingMode::Paraxial,
            JonesVector::linear_horizontal(),
        )?;
        let vertical = PolarizedPupilMap::compute(
            &resolved,
            Field::angle_y(10.0),
            550.0,
            PupilPattern::rectangular(3, 3),
            AimingMode::Paraxial,
            JonesVector::linear_vertical(),
        )?;
        assert!(horizontal.used() > 0 && vertical.used() == horizontal.used());
        // For a tilt in y the plane of incidence is the page, so the x (s)
        // channel reflects more than the y (p) one and gets through with less:
        // this is Fresnel's own prediction, and the map has to show it.
        let s: Vec<f64> = horizontal.powers();
        let p: Vec<f64> = vertical.powers();
        assert!(s.len() > 1);
        assert!(s.iter().zip(&p).all(|(a, b)| *b > *a - 1e-15), "s {s:?} vs p {p:?}");
        // A tilted plate transmits the two channels by different amounts, so the
        // accumulated matrix is a real diattenuator even without a coating that
        // polarizes: this is the number a coating design is judged on.
        assert!(horizontal.mean_diattenuation() > 1e-4, "D = {}", horizontal.mean_diattenuation());
        assert!((horizontal.mean_diattenuation() - vertical.mean_diattenuation()).abs() < 1e-12);
        // With no absorbing layer and no TIR there is no retardance either: the
        // phases of the two channels are equal (0 or π) at every face.
        assert!(horizontal.mean_retardance() < 1e-9, "R = {}", horizontal.mean_retardance());
        Ok(())
    }
}
