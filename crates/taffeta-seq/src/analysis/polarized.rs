//! Pupil maps of a polarized trace: the power a given input state gets through,
//! and the diattenuation and retardance of the path it took.
//!
//! The scalar analyses bin an image point and read the optical path; a
//! polarization analysis wants two more numbers per pupil point, and both come
//! from the accumulated 3×3 matrix of the polarized bundle trace:
//!
//! - the **power** the input state got through, `|E_out|²`, which for a unit
//!   state is also the transmission — it equals the scalar trace's throughput
//!   only where the surfaces carry physical losses (see the
//!   [module docs](crate::polarized));
//! - the **diattenuation** and **retardance** of the accumulated matrix in
//!   Chipman's sense, which say how strongly the path separates the two
//!   polarizations and how much phase it puts between them. The retardance is
//!   reported twice: as the magnitude in `[0, π]` and as the **signed** phase
//!   split about the readout pair's `ŝ` axis in `(−π, π]`, which is the number
//!   a fold or a double pass needs — a half-wave path and its π-shifted twin
//!   share the magnitude and differ in the sign.
//!
//! A pupil map samples the existing [`PupilPattern`], so the same points serve
//! the scalar analyses and this one, and a reader can compare a spot diagram at
//! `pupil` with the power collected there.

use taffeta_core::polarization::JonesVector;

use crate::aiming::{AimingMode, Launcher};
use crate::error::Result;
use crate::field::{Field, Pupil};
use crate::packet::trace_polarized_bundle;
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
    /// Chipman's retardance of the accumulated matrix, in radians, in
    /// `[0, π]`.
    pub retardance: Option<f64>,
    /// The same retardance with a sign, about the readout pair's `ŝ` axis, in
    /// radians in `(−π, π]`.
    ///
    /// Positive when the `p̂` channel carries the larger phase, i.e. when `ŝ`
    /// is the fast axis; negative when `p̂` is. `|signed_retardance|` equals
    /// [`Self::retardance`] only where `ŝ` is an eigenaxis of the retarder.
    pub signed_retardance: Option<f64>,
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
        let pupils = pattern.points();
        let launches = launcher.for_field(field)?;
        let mut rays = Vec::with_capacity(pupils.len());
        let mut blocked = Vec::new();
        for (index, &pupil) in pupils.iter().enumerate() {
            let aim = launches.aim(pupil)?;
            if let Some(reason) = launcher.unreachable_reason(&aim) {
                blocked.push((index, reason));
            } else {
                rays.push(aim.ray);
            }
        }
        let mut traces = Vec::new();
        trace_polarized_bundle(launcher.system(), &rays, &input, launcher.scalar_bundles(), &mut traces)?;
        let mut points = Vec::with_capacity(pupils.len());
        let mut traced_iter = traces.into_iter();
        let mut blocked_iter = blocked.into_iter().peekable();
        for (index, pupil) in pupils.into_iter().enumerate() {
            if let Some((_, reason)) = blocked_iter.next_if(|&(b, _)| b == index) {
                points.push(PolarizedPupilPoint {
                    pupil,
                    power: None,
                    scalar_power: None,
                    diattenuation: None,
                    retardance: None,
                    signed_retardance: None,
                    blocked: Some(reason),
                });
            } else if let Some(traced) = traced_iter.next() {
                let reached = traced.summary.reached != 0;
                let jones = traced.jones();
                points.push(PolarizedPupilPoint {
                    pupil,
                    power: reached.then(|| traced.power()),
                    scalar_power: reached.then(|| traced.scalar_power()),
                    diattenuation: jones.map(|j| j.diattenuation()),
                    retardance: jones.and_then(|j| j.retardance()),
                    signed_retardance: jones.and_then(|j| j.signed_retardance(0.0)),
                    blocked: traced.summary.blocked,
                });
            }
        }
        Ok(Self {
            field,
            wavelength_nm: launcher.wavelength_nm(),
            input,
            points,
        })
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
        if powers.is_empty() {
            0.0
        } else {
            powers.into_iter().fold(f64::INFINITY, f64::min)
        }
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

    /// Mean signed retardance over the samples that have one, in radians.
    ///
    /// Signed values are not magnitudes, so this is the arithmetic mean of the
    /// phase splits as they stand: a map that alternates `+δ` and `−δ` averages
    /// to 0 rather than to `δ`. Use [`Self::mean_retardance`] for the size.
    #[must_use]
    pub fn mean_signed_retardance(&self) -> f64 {
        mean(
            &self
                .points
                .iter()
                .filter_map(|p| p.signed_retardance)
                .collect::<Vec<_>>(),
        )
    }

    /// The signed retardances of the samples that have one, in radians.
    #[must_use]
    pub fn signed_retardances(&self) -> Vec<f64> {
        self.points.iter().filter_map(|p| p.signed_retardance).collect()
    }

    /// The power at the pupil centre (the chief ray), when it reached a surface.
    #[must_use]
    pub fn chief_power(&self) -> Option<f64> {
        self.points
            .iter()
            .find(|p| p.pupil == Pupil::on_axis())
            .and_then(|p| p.power)
    }
}

/// The arithmetic mean of `values`, 0 for an empty set.
fn mean(values: &[f64]) -> f64 {
    if values.is_empty() {
        0.0
    } else {
        values.iter().sum::<f64>() / values.len() as f64
    }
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
        let map =
            PolarizedPupilMap::compute_with(&launcher, Field::on_axis(), pattern, JonesVector::linear_horizontal())?;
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
        assert!(
            (map.max_power() - map.min_power()).abs() < 1e-12,
            "a plate has no field dependence"
        );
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
        assert!(
            horizontal.mean_diattenuation() > 1e-4,
            "D = {}",
            horizontal.mean_diattenuation()
        );
        assert!((horizontal.mean_diattenuation() - vertical.mean_diattenuation()).abs() < 1e-12);
        // With no absorbing layer and no TIR there is no retardance either: the
        // phases of the two channels are equal (0 or π) at every face. The
        // *magnitude* is read off `acos` of the polar decomposition's trace,
        // which resolves a retardance of zero only to `√ε` ≈ 1.5e-8 rad —
        // `acos(1 − x) ≈ √(2x)` — so the magnitude is asserted at that
        // resolution and the *signed* readout, which is an argument difference
        // and is exactly zero here, at the tighter one.
        assert!(
            horizontal.mean_retardance() < 1e-7,
            "R = {}",
            horizontal.mean_retardance()
        );
        assert!(horizontal.mean_signed_retardance().abs() < 1e-9);
        Ok(())
    }

    /// A glass face that a prism meets past its critical angle: the reflection
    /// keeps the power and puts the analytic s-p phase between the two
    /// channels, which is a retardance with a sign and not only a size.
    fn tir_face(tilt_deg: f64) -> Result<ResolvedSystem> {
        let glass = Arc::new(Constant::real("glass", 1.5)) as Arc<dyn Material>;
        let mut system = SequentialSystem::new(Arc::new(Vacuum) as Arc<dyn Material>, Conjugate::Infinite);
        let stop = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()))
            .with_aperture(taffeta_core::Aperture::circular(6.0));
        system.push(SeqSurface::new(stop, Arc::clone(&glass), 10.0));
        let hypotenuse = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()))
            .with_aperture(taffeta_core::Aperture::circular(20.0));
        system.push(
            SeqSurface::new(hypotenuse, Arc::new(Vacuum) as Arc<dyn Material>, 0.0).with_break(
                taffeta_core::CoordinateBreak::new(Vec3::zeros(), Vec3::new(tilt_deg, 0.0, 0.0)),
            ),
        );
        system.with_stop(0)?.resolve()
    }

    /// Asserts that a value is within `tolerance` of the expected one.
    fn assert_near(actual: f64, expected: f64, tolerance: f64, what: &str) {
        assert!(
            (actual - expected).abs() <= tolerance,
            "{what}: {actual} differs from {expected} by more than {tolerance}"
        );
    }

    #[test]
    fn the_pupil_map_reports_the_signed_retardance_of_a_tir_face() -> Result<()> {
        let resolved = tir_face(45.0)?;
        let launcher = Launcher::new(&resolved, 550.0)?.with_pupil_radius(4.0);
        let map = PolarizedPupilMap::compute_with(
            &launcher,
            Field::angle_y(10.0),
            PupilPattern::rectangular(3, 3),
            JonesVector::linear_horizontal(),
        )?;
        let magnitudes = map.points.iter().filter_map(|p| p.retardance).collect::<Vec<_>>();
        let signed = map.signed_retardances();
        assert_eq!(map.used(), map.points.len(), "the whole bundle clears the prism");
        assert_eq!(
            signed.len(),
            magnitudes.len(),
            "one signed value per sample that has one"
        );
        println!(
            "TIR face: {} samples, retardance {:.12}, signed {:.12}",
            magnitudes.len(),
            map.mean_retardance(),
            map.mean_signed_retardance()
        );
        // The 10° of field refracts to 6.65° in the glass, so the bundle meets
        // the 45° face at 51.65°, where TIR splits s and p by 2.3520 rad: the
        // module's own Fresnel convention has r_p leading, so the signed readout
        // is positive — ŝ is the fast axis of the face.
        for (magnitude, sign) in magnitudes.iter().zip(&signed) {
            assert_near(*magnitude, 2.3520114168688897, 1e-9, "the TIR retardance");
            assert_near(*sign, *magnitude, 1e-12, "the signed readout of the TIR face");
        }
        assert_near(map.mean_retardance(), 2.3520114168688897, 1e-9, "the mean magnitude");
        assert_near(map.mean_signed_retardance(), 2.3520114168688897, 1e-9, "the mean sign");
        // A signed retardance is an angle in (−π, π], so it is not a magnitude
        // that happens to be positive.
        for sign in &signed {
            assert!(
                (*sign > -std::f64::consts::PI) && (*sign <= std::f64::consts::PI),
                "{sign} is outside the half-open interval a signed retardance lives in"
            );
        }
        // The prism written the other way round, traced at the mirror-image
        // field, meets the face at the same angle: the readout follows the light
        // and does not depend on which side of the axis the fold is written on.
        let mirrored = tir_face(-45.0)?;
        let launcher = Launcher::new(&mirrored, 550.0)?.with_pupil_radius(4.0);
        let other = PolarizedPupilMap::compute_with(
            &launcher,
            Field::angle_y(-10.0),
            PupilPattern::rectangular(3, 3),
            JonesVector::linear_horizontal(),
        )?;
        println!(
            "the mirrored fold: retardance {:.12}, signed {:.12}",
            other.mean_retardance(),
            other.mean_signed_retardance()
        );
        assert_near(
            other.mean_retardance(),
            map.mean_retardance(),
            1e-12,
            "the same magnitude",
        );
        assert_near(
            other.mean_signed_retardance(),
            map.mean_signed_retardance(),
            1e-12,
            "the same sign on the mirror-image fold",
        );
        Ok(())
    }
}
