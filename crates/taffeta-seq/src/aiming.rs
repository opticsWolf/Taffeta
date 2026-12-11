// Adapted from OpticsLab @ c17e08a, crates/optics-core/src/aiming.rs (`trace_aimed_ray`,
// `RayAimingMode`, the damped Gauss-Newton loop) (MIT OR Apache-2.0).
//!
//! Launching rays: paraxial aiming and real-ray aiming at the stop.
//!
//! A pupil coordinate is a point on the **entrance pupil** paraxially and a
//! point on the **stop** for real-ray aiming. The difference matters in wide
//! fields and fast systems, where pupil aberration moves the real pupil away
//! from its paraxial image — OpticsLab launched from the estimated entrance
//! pupil, which is why its aimer could miss the physical stop.
//!
//! Both aimers vary two launch coordinates and leave the rest of the field
//! fixed:
//!
//! - object at infinity: the launch point moves on a plane in front of the
//!   system while the direction stays the field's;
//! - finite object: the ray starts at the field's object point and the
//!   *direction* is the pair being solved for.
//!
//! Changes from OpticsLab: the target is the real stop surface's local
//! coordinates (not the paraxial entrance pupil), the launch plane is derived
//! from the paraxial entrance pupil instead of the "maximum field" heuristic,
//! the polarization half is dropped (it belongs to the coatings area), and the
//! step control is a plain damped Gauss-Newton on `JᵀJ + λI`.

use taffeta_core::types::{Ray, Vec3};

use crate::error::{Result, SeqError};
use crate::field::{Field, Pupil};
use crate::paraxial::{ParaxialSystem, PupilSize};
use crate::system::{Conjugate, ResolvedSystem};
use crate::trace::{self, TraceResult};

/// How a pupil coordinate becomes a ray.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum AimingMode {
    /// Aim at the paraxial entrance pupil; exact for the paraxial model, fast.
    #[default]
    Paraxial,
    /// Solve for the launch that hits the real stop at the requested point.
    RealIterative,
}

/// What real-ray aiming achieved for one ray.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AimOutcome {
    /// The ray to trace.
    pub ray: Ray,
    /// Distance in mm between the stop hit and the requested point; `None`
    /// when the stop was never reached.
    pub residual_mm: Option<f64>,
    /// Newton iterations used.
    pub iterations: usize,
    /// Whether the residual is inside the tolerance.
    pub converged: bool,
}

impl AimOutcome {
    /// Whether this outcome came from a plain paraxial launch without
    /// iteration.
    #[must_use]
    pub fn is_paraxial(&self) -> bool {
        self.iterations == 0
    }
}

/// Builds launch rays for one system and wavelength.
///
/// The launcher caches the paraxial model (built once) and the entrance pupil,
/// so sampling a whole pupil is cheap.
#[derive(Debug, Clone)]
pub struct Launcher<'a> {
    system: &'a ResolvedSystem,
    paraxial: ParaxialSystem,
    wavelength_nm: f64,
    mode: AimingMode,
    entrance_pupil: Option<PupilSize>,
    /// Where the entrance pupil is, in mm in front of the first vertex
    /// (`PupilSize::position_mm`'s sign). Independent of the stop's clear
    /// aperture, so an EPD launch still puts the pupil in the right plane when
    /// the stop carries no aperture.
    pupil_position_mm: Option<f64>,
    pupil_radius_mm: Option<f64>,
    tolerance_mm: f64,
    max_iterations: usize,
}

impl<'a> Launcher<'a> {
    /// Builds the launcher, computing the paraxial model at the wavelength.
    ///
    /// # Errors
    /// [`SeqError::NoSurfaces`] and the index errors of
    /// [`ParaxialSystem::new`].
    pub fn new(system: &'a ResolvedSystem, wavelength_nm: f64) -> Result<Self> {
        let paraxial = ParaxialSystem::new(system, wavelength_nm)?;
        let entrance_pupil = paraxial.entrance_pupil().ok();
        let pupil_position_mm = paraxial.entrance_pupil_position().ok();
        Ok(Self {
            system,
            paraxial,
            wavelength_nm,
            mode: AimingMode::default(),
            entrance_pupil,
            pupil_position_mm,
            pupil_radius_mm: None,
            tolerance_mm: 1e-9,
            max_iterations: 25,
        })
    }

    /// Chooses the aiming mode.
    #[must_use]
    pub fn with_mode(mut self, mode: AimingMode) -> Self {
        self.mode = mode;
        self
    }

    /// Overrides the entrance pupil radius in mm, e.g. to launch a pupil that
    /// the declared stop does not define (an explicit EPD).
    #[must_use]
    pub fn with_pupil_radius(mut self, radius_mm: f64) -> Self {
        self.pupil_radius_mm = Some(radius_mm);
        self
    }

    /// Sets the aiming tolerance in mm (default `1e-9`).
    #[must_use]
    pub fn with_tolerance(mut self, tolerance_mm: f64) -> Self {
        self.tolerance_mm = tolerance_mm;
        self
    }

    /// Sets the aiming iteration cap (default 25).
    #[must_use]
    pub fn with_max_iterations(mut self, iterations: usize) -> Self {
        self.max_iterations = iterations;
        self
    }

    /// The system being launched into.
    #[must_use]
    pub fn system(&self) -> &ResolvedSystem {
        self.system
    }

    /// The paraxial model at the wavelength.
    #[must_use]
    pub fn paraxial(&self) -> &ParaxialSystem {
        &self.paraxial
    }

    /// The trace wavelength in nm.
    #[must_use]
    pub fn wavelength_nm(&self) -> f64 {
        self.wavelength_nm
    }

    /// The aiming mode.
    #[must_use]
    pub fn mode(&self) -> AimingMode {
        self.mode
    }

    /// The paraxial entrance pupil, when the stop defines one (which needs a
    /// clear aperture for its size).
    #[must_use]
    pub fn entrance_pupil(&self) -> Option<PupilSize> {
        self.entrance_pupil
    }

    /// The axial position of the entrance pupil in mm, when a stop fixes one:
    /// the plane the launch puts a normalized pupil coordinate on.
    #[must_use]
    pub fn pupil_position_mm(&self) -> Option<f64> {
        self.pupil_position_mm
    }

    /// The pupil semi-diameter used to scale normalized coordinates, in mm.
    ///
    /// # Errors
    /// [`SeqError::NoStop`] when no stop and no override define a pupil.
    pub fn pupil_radius(&self) -> Result<f64> {
        if let Some(r) = self.pupil_radius_mm {
            return Ok(r);
        }
        match self.entrance_pupil {
            Some(pupil) if pupil.semi_diameter_mm > 0.0 => Ok(pupil.semi_diameter_mm),
            _ => Err(SeqError::NoStop),
        }
    }

    /// The stop surface index, when the system declares one.
    #[must_use]
    pub fn stop_index(&self) -> Option<usize> {
        self.paraxial.stop_index()
    }

    /// The stop's clear semi-diameter in mm.
    ///
    /// # Errors
    /// [`SeqError::NoStop`] / [`SeqError::StopWithoutAperture`].
    pub fn stop_radius(&self) -> Result<f64> {
        self.paraxial.stop_radius()
    }

    /// The frame of the first surface, in which the object space is `−z`.
    fn object_frame(&self) -> taffeta_core::frame::Frame {
        self.system
            .surfaces()
            .first()
            .map(|s| *s.frame())
            .unwrap_or_else(taffeta_core::frame::Frame::identity)
    }

    /// The plane from which infinite-conjugate rays are launched, in the first
    /// surface's frame, and the transverse offset per unit pupil coordinate.
    fn launch_geometry(&self) -> Result<LaunchGeometry> {
        let frame = self.object_frame();
        let radius = self.pupil_radius()?;
        // Entrance pupil position in front of the first vertex, which the
        // stop's index fixes even when the stop has no clear aperture. A
        // telecentric object space (pupil at infinity) falls back to aiming at
        // the first surface plane.
        let along = self.pupil_position_mm.filter(|d| d.is_finite()).unwrap_or(0.0);
        let z_pupil = -along;
        // Never launch inside the system: a virtual pupil plane (behind the
        // first vertex) moves the launch plane out in front instead, and the
        // transverse offset is extrapolated along the ray.
        let margin = 1.0_f64.max(0.01 * along.abs());
        let z_launch = match self.system.conjugate() {
            Conjugate::Infinite => z_pupil.min(-margin),
            Conjugate::Finite { distance_mm } => -distance_mm,
        };
        Ok(LaunchGeometry { frame, radius, z_pupil, z_launch, margin })
    }

    /// The ray for a field and pupil coordinate, best effort.
    ///
    /// With [`AimingMode::Paraxial`] the ray is the exact paraxial one; with
    /// [`AimingMode::RealIterative`] it is the converged real-ray launch, or
    /// the best launch found when the stop cannot be reached.
    ///
    /// # Errors
    /// [`SeqError::FieldConjugateMismatch`] for a field that does not fit the
    /// conjugate, [`SeqError::NoStop`] when nothing defines the pupil radius,
    /// and [`SeqError::Core`] for a refused ray.
    pub fn launch(&self, field: Field, pupil: Pupil) -> Result<Ray> {
        Ok(self.aim(field, pupil)?.ray)
    }

    /// Aims a ray and reports how well it hit the stop.
    ///
    /// # Errors
    /// As [`Launcher::launch`].
    pub fn aim(&self, field: Field, pupil: Pupil) -> Result<AimOutcome> {
        let geometry = self.launch_geometry()?;
        let ray = self.paraxial_ray(field, pupil, &geometry)?;
        if self.mode == AimingMode::Paraxial {
            return Ok(AimOutcome { ray, residual_mm: None, iterations: 0, converged: true });
        }
        self.iterate(pupil, &geometry, ray)
    }

    /// Launches and traces one ray.
    ///
    /// # Errors
    /// As [`Launcher::launch`], plus the core errors of [`crate::trace::trace`].
    pub fn trace(&self, field: Field, pupil: Pupil) -> Result<TraceResult> {
        let ray = self.launch(field, pupil)?;
        trace::trace(self.system, &ray)
    }

    /// The paraxial launch for a field and pupil.
    fn paraxial_ray(&self, field: Field, pupil: Pupil, geometry: &LaunchGeometry) -> Result<Ray> {
        field.check_conjugate(self.system.conjugate())?;
        let offset = Vec3::new(pupil.px * geometry.radius, pupil.py * geometry.radius, 0.0);
        match self.system.conjugate() {
            Conjugate::Infinite => {
                let direction = field
                    .direction()
                    .ok_or(SeqError::FieldConjugateMismatch { field: field.name(), conjugate: "infinite" })?;
                // Launch on the plane through `z_launch`, offset so that the
                // backward extension crosses the pupil point exactly.
                let dz = geometry.z_launch - geometry.z_pupil;
                let slope = Vec3::new(direction.x / direction.z, direction.y / direction.z, 0.0);
                let origin = offset + slope * dz + Vec3::new(0.0, 0.0, geometry.z_launch);
                let global = geometry.frame.to_global_ray(&Ray::new(origin, direction, self.wavelength_nm, 1.0)?)?;
                Ok(global)
            }
            Conjugate::Finite { distance_mm } => {
                let height = field.height_mm().ok_or(SeqError::FieldConjugateMismatch {
                    field: field.name(),
                    conjugate: "finite",
                })?;
                let origin = Vec3::new(height.x, height.y, -distance_mm);
                let target = offset + Vec3::new(0.0, 0.0, geometry.z_pupil);
                let delta = target - origin;
                if delta.norm() < 1e-12 {
                    return Err(SeqError::Analysis(
                        "the object point coincides with the entrance pupil centre".into(),
                    ));
                }
                let global =
                    geometry.frame.to_global_ray(&Ray::new(origin, delta, self.wavelength_nm, 1.0)?)?;
                Ok(global)
            }
        }
    }

    /// The residual `(dx, dy)` of a trial launch at the stop, or `None` when the
    /// stop is not reached.
    fn residual(&self, ray: &Ray, stop: usize, target: (f64, f64)) -> Result<Option<(f64, f64)>> {
        let result = trace::trace(self.system, ray)?;
        let Some(record) = result.record(stop) else {
            return Ok(None);
        };
        Ok(Some((record.local.x - target.0, record.local.y - target.1)))
    }

    /// Damped Gauss-Newton on the two launch coordinates, aiming at the real
    /// stop hit of the requested pupil point.
    fn iterate(&self, pupil: Pupil, geometry: &LaunchGeometry, start: Ray) -> Result<AimOutcome> {
        let Some(stop) = self.stop_index() else {
            return Ok(AimOutcome { ray: start, residual_mm: None, iterations: 0, converged: false });
        };
        let stop_radius = self.stop_radius()?;
        let target = (pupil.px * stop_radius, pupil.py * stop_radius);
        let finite = self.system.conjugate().distance_mm().is_finite();

        // The two parameters: the launch offset for an infinite object, the
        // direction's transverse components for a finite one.
        let mut parameters = if finite {
            let local = geometry.frame.to_local_direction(start.direction);
            (local.x / local.z, local.y / local.z)
        } else {
            let local = geometry.frame.to_local_point(start.origin);
            (local.x, local.y)
        };
        let build = |parameters: (f64, f64)| -> Result<Ray> {
            let mut local = geometry.frame.to_local_ray(&start)?;
            if finite {
                local.direction = Vec3::new(parameters.0, parameters.1, 1.0).normalize();
            } else {
                local.origin.x = parameters.0;
                local.origin.y = parameters.1;
            }
            Ok(geometry.frame.to_global_ray(&local)?)
        };

        let mut best = (parameters, start, f64::INFINITY);
        let mut lambda = 1e-3_f64;
        let mut iterations = 0;
        let step = 1e-4_f64;
        let limit = geometry.margin.min(geometry.radius.max(1e-3));

        for _ in 0..self.max_iterations {
            iterations += 1;
            let ray = build(parameters)?;
            let Some(residual) = self.residual(&ray, stop, target)? else {
                // The stop is not reached: back off toward the best launch.
                parameters = (0.5 * (parameters.0 + best.0.0), 0.5 * (parameters.1 + best.0.1));
                lambda *= 4.0;
                continue;
            };
            let error = residual.0.hypot(residual.1);
            if error < best.2 {
                best = (parameters, ray, error);
                lambda = (lambda * 0.5).max(1e-9);
            }
            if error < self.tolerance_mm {
                return Ok(AimOutcome {
                    ray,
                    residual_mm: Some(error),
                    iterations,
                    converged: true,
                });
            }
            // Numerical Jacobian: rows are the residual components, columns the
            // two parameters.
            let mut jacobian = [[0.0_f64; 2]; 2];
            for (column, shift) in [(0usize, (step, 0.0)), (1usize, (0.0, step))] {
                let perturbed = (parameters.0 + shift.0, parameters.1 + shift.1);
                let probe = build(perturbed)?;
                let Some(r) = self.residual(&probe, stop, target)? else {
                    jacobian[0][column] = f64::NAN;
                    continue;
                };
                jacobian[0][column] = (r.0 - residual.0) / step;
                jacobian[1][column] = (r.1 - residual.1) / step;
            }
            if jacobian.iter().flatten().any(|v| !v.is_finite()) {
                lambda *= 4.0;
                continue;
            }
            // Normal equations (JᵀJ + λI) δ = Jᵀ r.
            let a11 = jacobian[0][0] * jacobian[0][0] + jacobian[1][0] * jacobian[1][0] + lambda;
            let a12 = jacobian[0][0] * jacobian[0][1] + jacobian[1][0] * jacobian[1][1];
            let a22 = jacobian[0][1] * jacobian[0][1] + jacobian[1][1] * jacobian[1][1] + lambda;
            let b1 = jacobian[0][0] * residual.0 + jacobian[1][0] * residual.1;
            let b2 = jacobian[0][1] * residual.0 + jacobian[1][1] * residual.1;
            let determinant = a11 * a22 - a12 * a12;
            if determinant.abs() < 1e-18 {
                lambda *= 4.0;
                continue;
            }
            let delta1 = (a22 * b1 - a12 * b2) / determinant;
            let delta2 = (a11 * b2 - a12 * b1) / determinant;
            let length = (delta1 * delta1 + delta2 * delta2).sqrt();
            let scale = if length > limit { limit / length } else { 1.0 };
            parameters = (parameters.0 - delta1 * scale, parameters.1 - delta2 * scale);
        }

        let residual = self.residual(&best.1, stop, target)?;
        Ok(AimOutcome {
            ray: best.1,
            residual_mm: residual.map(|r| r.0.hypot(r.1)),
            iterations,
            converged: best.2 < self.tolerance_mm,
        })
    }
}

/// Where and how wide the launch plane is, in the first surface's frame.
#[derive(Debug, Clone, Copy)]
struct LaunchGeometry {
    frame: taffeta_core::frame::Frame,
    radius: f64,
    z_pupil: f64,
    z_launch: f64,
    margin: f64,
}
