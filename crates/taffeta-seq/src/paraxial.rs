// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-geometric/src/sequential.rs
// (`ParaxialSurface`, `ParaxialSystem`) and from OpticsLab @ c17e08a,
// crates/optics-core/src/prescription.rs (`ParaxialRay`, `trace_paraxial_ray`,
// `calculate_paraxial_properties`) (MIT OR Apache-2.0).
//!
//! First-order optics: a y–nu trace, ABCD composition, focal lengths, pupils.
//!
//! # The trace
//!
//! The paraxial state at a surface vertex is the height `y` in mm and the
//! slope `u` (radians) measured against the local axis. Refraction is
//! `n'·u' = n·u − y·φ` with the surface power `φ` taken from
//! [`taffeta_core::Surface::paraxial_power`], so refraction, mirrors,
//! diffractive elements and thin lenses all go through one recurrence and stay
//! consistent with the real trace. Between surfaces the height transfers as
//! `y ← y + t·u`.
//!
//! A mirror keeps its index (`n' = n`) and has power `−2·n·c`; the axis folds,
//! so the distance after it is a positive thickness along the reflected axis.
//! That is the unfolded convention, and it keeps `det = 1` per element and
//! `n₁/n₂` for a whole all-refractive system.
//!
//! # Fixes to the collected code
//!
//! The OpticsLab defects listed in the area manifest, all fixed here and each
//! covered by a test:
//!
//! 1. The object-space index is the system's, not a hard-coded 1.0, so
//!    immersion and object-in-glass systems are right.
//! 2. The entrance pupil is the paraxial image of the stop in object space
//!    (a reverse trace through the surfaces in front of it), not the sum of
//!    the thicknesses up to the stop. The exit pupil is the forward image of
//!    the stop through the surfaces behind it, not `−BFL`.
//! 3. `F/#` uses the entrance pupil diameter the stop implies, and the working
//!    `F/#` comes from the image-space marginal angle.
//! 4. The marginal ray is the ray that fills the stop, so pupil constriction
//!    by later surfaces is representable; the "detector last surface" special
//!    case is gone: [`ParaxialSystem::bfl`] measures from the last optical
//!    surface (the last row whose role acts on the light), and
//!    [`ParaxialSystem::focus_distance_from`] measures from any other.

use crate::error::{Result, SeqError};
use crate::system::{Conjugate, ResolvedSystem};

/// One surface in the paraxial model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ParaxialSurface {
    /// Paraxial vertex curvature in 1/mm.
    pub curvature_mm: f64,
    /// Refracting power in 1/mm, from the surface's interaction.
    pub power: f64,
    /// Distance to the next vertex in mm (positive along the folded axis).
    pub thickness_mm: f64,
    /// Real index in front of the surface.
    pub n_before: f64,
    /// Real index after it. For a mirror this equals `n_before`: the ray
    /// returns into the medium it came from.
    pub n_after: f64,
    /// Whether the axis folds here.
    pub reflective: bool,
    /// Clear semi-diameter in mm, when the surface has an aperture.
    pub semi_diameter_mm: Option<f64>,
}

impl ParaxialSurface {
    /// Applies the surface to a paraxial state.
    #[must_use]
    pub fn refract(&self, y: f64, u: f64) -> (f64, f64) {
        (y, (self.n_before * u - y * self.power) / self.n_after)
    }

    /// Undoes [`ParaxialSurface::refract`].
    #[must_use]
    pub fn unrefract(&self, y: f64, u_after: f64) -> f64 {
        (self.n_after * u_after + y * self.power) / self.n_before
    }
}

/// A pupil: where it is and how big it is.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PupilSize {
    /// Position in mm. For the entrance pupil, distance in front of the first
    /// vertex (positive = toward the object, negative = a virtual pupil inside
    /// the system); for the exit pupil, distance after the last vertex
    /// (positive = toward the image).
    pub position_mm: f64,
    /// Diameter in mm (the paraxial image of the stop).
    pub diameter_mm: f64,
    /// Semi-diameter in mm.
    pub semi_diameter_mm: f64,
    /// Magnification from the stop to this pupil (signed).
    pub magnification: f64,
}

impl PupilSize {
    /// Position relative to the object, i.e. `position_mm` as given.
    #[must_use]
    pub fn is_virtual(&self) -> bool {
        self.position_mm < 0.0
    }
}

/// The first-order description of a system.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ParaxialProperties {
    /// Effective focal length in mm; `None` for an afocal system.
    pub efl_mm: Option<f64>,
    /// Back focal distance from the last optical surface in mm.
    pub bfl_mm: Option<f64>,
    /// `EFL / EPD`; `None` without a stop or a focus.
    pub f_number: Option<f64>,
    /// `1 / (2·NA)` in image space, from the marginal angle.
    pub working_f_number: Option<f64>,
    /// Transverse magnification (finite conjugates only).
    pub magnification: Option<f64>,
    /// The entrance pupil, when a stop is known.
    pub entrance_pupil: Option<PupilSize>,
    /// The exit pupil, when a stop is known.
    pub exit_pupil: Option<PupilSize>,
}

/// First-order (paraxial) model of a resolved system at one wavelength.
#[derive(Debug, Clone)]
pub struct ParaxialSystem {
    surfaces: Vec<ParaxialSurface>,
    object_index: f64,
    conjugate: Conjugate,
    stop_index: Option<usize>,
    /// The vertex a back focal distance is measured from: the last row that
    /// acts on the light, so an image plane or a dummy at the end of the stack
    /// does not move the back focal point.
    bfl_index: Option<usize>,
}

impl ParaxialSystem {
    /// Builds the paraxial model at the given vacuum wavelength in nm.
    ///
    /// # Errors
    /// [`SeqError::NoSurfaces`] for an empty system, and [`SeqError::Core`] if
    /// an index is undefined (`Material::nk` returning NaN).
    pub fn new(system: &ResolvedSystem, wavelength_nm: f64) -> Result<Self> {
        if system.is_empty() {
            return Err(SeqError::NoSurfaces);
        }
        let object_index = system.object().n(wavelength_nm);
        if !object_index.is_finite() {
            return Err(SeqError::Analysis(format!(
                "the object medium has no index at {wavelength_nm} nm"
            )));
        }
        let mut surfaces = Vec::with_capacity(system.len());
        let mut n_before = object_index;
        for (i, s) in system.surfaces().iter().enumerate() {
            let reflective = s.surface.interaction.is_reflective();
            let n_medium = s.medium_after.n(wavelength_nm);
            if !n_medium.is_finite() && !reflective {
                return Err(SeqError::Analysis(format!(
                    "surface {i}: the medium after it has no index at {wavelength_nm} nm"
                )));
            }
            let n_after = if reflective { n_before } else { n_medium };
            let power = s.paraxial_power(n_before, n_after, wavelength_nm);
            surfaces.push(ParaxialSurface {
                curvature_mm: s.surface.geometry.paraxial_curvature(),
                power,
                thickness_mm: s.thickness_mm,
                n_before,
                n_after,
                reflective,
                semi_diameter_mm: s.semi_diameter_mm(),
            });
            n_before = n_after;
        }
        Ok(Self {
            surfaces,
            object_index,
            conjugate: system.conjugate(),
            stop_index: system.effective_stop(),
            bfl_index: system.last_optical_index(),
        })
    }

    /// The surfaces in order.
    #[must_use]
    pub fn surfaces(&self) -> &[ParaxialSurface] {
        &self.surfaces
    }

    /// Number of surfaces.
    #[must_use]
    pub fn len(&self) -> usize {
        self.surfaces.len()
    }

    /// Whether the model has no surfaces.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.surfaces.is_empty()
    }

    /// The object-space index.
    #[must_use]
    pub fn object_index(&self) -> f64 {
        self.object_index
    }

    /// The object conjugate.
    #[must_use]
    pub fn conjugate(&self) -> Conjugate {
        self.conjugate
    }

    /// The stop index the model uses.
    #[must_use]
    pub fn stop_index(&self) -> Option<usize> {
        self.stop_index
    }

    /// The ABCD matrix from just before the first surface to just after the
    /// last: the product of the element matrices and the transfers.
    ///
    /// Each element matrix is `[[1, 0], [−φ/n', n/n']]`, i.e. exactly
    /// [`ParaxialSurface::refract`], so the matrix and the y–nu trace agree by
    /// construction. Its determinant is `n/n'`, matching
    /// [`crate::abcd::refracting_surface`] and [`crate::abcd::mirror`].
    ///
    /// # Errors
    /// [`SeqError::NoSurfaces`] for an empty model.
    pub fn abcd(&self) -> Result<taffeta_core::nalgebra::Matrix2<f64>> {
        use taffeta_core::nalgebra::Matrix2;
        if self.surfaces.is_empty() {
            return Err(SeqError::NoSurfaces);
        }
        let mut m = Matrix2::identity();
        for (i, s) in self.surfaces.iter().enumerate() {
            let element = Matrix2::new(1.0, 0.0, -s.power / s.n_after, s.n_before / s.n_after);
            m = element * m;
            if i + 1 < self.surfaces.len() {
                m = crate::abcd::free_space(s.thickness_mm) * m;
            }
        }
        Ok(m)
    }

    /// Traces a paraxial ray from the first surface vertex to the last,
    /// returning the state after each surface.
    #[must_use]
    pub fn trace(&self, y0: f64, u0: f64) -> Vec<(f64, f64)> {
        let mut states = Vec::with_capacity(self.surfaces.len());
        let mut y = y0;
        let mut u = u0;
        for s in &self.surfaces {
            let (y2, u2) = s.refract(y, u);
            states.push((y2, u2));
            y = y2 + s.thickness_mm * u2;
            u = u2;
        }
        states
    }

    /// Traces from the outgoing side of surface `start` (its vertex) to the
    /// last surface: `(y, u)` is the state just *after* `start`.
    #[must_use]
    pub fn trace_from(&self, start: usize, y0: f64, u0: f64) -> Vec<(f64, f64)> {
        let mut states = Vec::new();
        let mut y = y0;
        let mut u = u0;
        for i in start + 1..self.surfaces.len() {
            y += self.surfaces[i - 1].thickness_mm * u;
            let (y2, u2) = self.surfaces[i].refract(y, u);
            y = y2;
            u = u2;
            states.push((y, u));
        }
        states
    }

    /// Traces backwards from just before surface `from` to just before surface
    /// 0, returning the state `(y, u)` at the first vertex.
    ///
    /// With `from == 0` the input is returned unchanged.
    #[must_use]
    pub fn trace_back(&self, from: usize, y0: f64, u0: f64) -> (f64, f64) {
        let mut y = y0;
        let mut u = u0;
        for i in (0..from.min(self.surfaces.len())).rev() {
            // The height is continuous at a vertex; only the transfer and the
            // (undone) refraction differ.
            y -= self.surfaces[i].thickness_mm * u;
            u = self.surfaces[i].unrefract(y, u);
        }
        (y, u)
    }

    /// The paraxial marginal ray: a parallel ray at unit height, i.e. the ray
    /// whose launch height is 1 mm at the first surface.
    #[must_use]
    pub fn marginal_ray(&self) -> Vec<(f64, f64)> {
        self.trace(1.0, 0.0)
    }

    /// The paraxial ray from the axial object point with unit slope, for a
    /// finite conjugate. `None` for an object at infinity.
    #[must_use]
    pub fn object_ray(&self) -> Option<Vec<(f64, f64)>> {
        match self.conjugate {
            Conjugate::Infinite => None,
            Conjugate::Finite { distance_mm } => Some(self.trace(distance_mm, 1.0)),
        }
    }

    /// The paraxial chief ray for the given field angle (radians) in the
    /// object space: the ray that crosses the stop centre.
    ///
    /// # Errors
    /// [`SeqError::NoStop`] without a stop.
    pub fn chief_ray(&self, field_angle_rad: f64) -> Result<Vec<(f64, f64)>> {
        let stop = self.stop_index.ok_or(SeqError::NoStop)?;
        let u0 = field_angle_rad.tan();
        // Two trial traces: the field ray through the first vertex, and the
        // unit-height parallel ray whose height at the stop is the scaling.
        let trial = self.trace(0.0, u0);
        let unit = self.trace(1.0, 0.0);
        let y_stop_field = trial.get(stop).map_or(0.0, |s| s.0);
        let y_stop_unit = unit.get(stop).map_or(0.0, |s| s.0);
        let y0 = if y_stop_unit.abs() > 1e-15 { -y_stop_field / y_stop_unit } else { 0.0 };
        Ok(self.trace(y0, u0))
    }

    /// Effective focal length in mm (`−y/u'` for a collimated axial beam);
    /// `None` for an afocal system.
    #[must_use]
    pub fn efl(&self) -> Option<f64> {
        let (_, u) = *self.marginal_ray().last()?;
        if u.abs() < 1e-14 { None } else { Some(-1.0 / u) }
    }

    /// Back focal distance in mm: from the last optical surface vertex to the
    /// axial focus.
    ///
    /// The last optical surface is the last row that acts on the light
    /// ([`SurfaceRole::Normal`](crate::system::SurfaceRole::Normal) or
    /// [`SurfaceRole::Stop`](crate::system::SurfaceRole::Stop)), so an image
    /// plane appended by [`SequentialSystem::with_image_plane`](crate::system::SequentialSystem::with_image_plane)
    /// or a dummy row does not move the focal point. For a finite conjugate
    /// this is the image distance from that surface for the axial object
    /// point.
    #[must_use]
    pub fn bfl(&self) -> Option<f64> {
        let states = self.object_ray().unwrap_or_else(|| self.marginal_ray());
        // A stack with no optical row at all falls back to its last surface.
        let index = self.bfl_index.or_else(|| states.len().checked_sub(1))?;
        let (y, u) = *states.get(index)?;
        if u.abs() < 1e-14 { None } else { Some(-y / u) }
    }

    /// Distance in mm from the vertex of surface `index` to the axial focus,
    /// positive toward the image.
    ///
    /// # Errors
    /// [`SeqError::IndexOutOfRange`] when `index` is not a surface, and
    /// [`SeqError::Afocal`] when the marginal ray does not cross the axis.
    pub fn focus_distance_from(&self, index: usize) -> Result<f64> {
        let states = self.marginal_ray();
        let (y, u) = *states
            .get(index)
            .ok_or(SeqError::IndexOutOfRange { index, count: self.surfaces.len() })?;
        if u.abs() < 1e-14 {
            return Err(SeqError::Afocal { what: "focus distance" });
        }
        Ok(-y / u)
    }

    /// Transverse magnification, for a finite conjugate only.
    #[must_use]
    pub fn magnification(&self) -> Option<f64> {
        let states = self.object_ray()?;
        let (_, u_image) = *states.last()?;
        if u_image.abs() < 1e-14 {
            return None;
        }
        let n_image = self.surfaces.last()?.n_after;
        Some(self.object_index / (n_image * u_image))
    }

    /// The stop's clear semi-diameter in mm.
    ///
    /// # Errors
    /// [`SeqError::NoStop`], or [`SeqError::StopWithoutAperture`] when the stop
    /// surface has no aperture.
    pub fn stop_radius(&self) -> Result<f64> {
        let stop = self.stop_index.ok_or(SeqError::NoStop)?;
        self.surfaces
            .get(stop)
            .and_then(|s| s.semi_diameter_mm)
            .ok_or(SeqError::StopWithoutAperture { index: stop })
    }

    /// The entrance pupil: the paraxial image of the stop seen from object
    /// space.
    ///
    /// # Errors
    /// [`SeqError::NoStop`] / [`SeqError::StopWithoutAperture`] when the stop is
    /// unusable.
    pub fn entrance_pupil(&self) -> Result<PupilSize> {
        let stop = self.stop_index.ok_or(SeqError::NoStop)?;
        let radius = self.stop_radius()?;
        // Unit parallel ray: its height at the stop scales the stop radius to
        // the launch height, which is the entrance pupil radius.
        let unit = self.trace(1.0, 0.0);
        let y_stop = unit
            .get(stop)
            .map(|s| s.0)
            .ok_or(SeqError::IndexOutOfRange { index: stop, count: self.surfaces.len() })?;
        if y_stop.abs() < 1e-15 {
            return Err(SeqError::Analysis(format!(
                "the stop (surface {stop}) is at the paraxial image of the first surface: its \
                 entrance pupil has infinite size"
            )));
        }
        let magnification = 1.0 / y_stop;
        // Reverse ray from the stop centre with unit slope in the medium in
        // front of it: where it crosses the axis is the pupil centre.
        let (y0, u0) = self.trace_back(stop, 0.0, 1.0);
        let position_mm = if u0.abs() < 1e-14 { f64::INFINITY } else { y0 / u0 };
        let semi_diameter_mm = radius * magnification.abs();
        Ok(PupilSize {
            position_mm,
            diameter_mm: 2.0 * semi_diameter_mm,
            semi_diameter_mm,
            magnification,
        })
    }

    /// The exit pupil: the paraxial image of the stop seen from image space.
    ///
    /// # Errors
    /// [`SeqError::NoStop`] / [`SeqError::StopWithoutAperture`] when the stop is
    /// unusable.
    pub fn exit_pupil(&self) -> Result<PupilSize> {
        let stop = self.stop_index.ok_or(SeqError::NoStop)?;
        let radius = self.stop_radius()?;
        // A ray from the stop centre through the surfaces behind it.
        let states = self.trace_from(stop, 0.0, 1.0);
        let (y, u) = states
            .last()
            .copied()
            .unwrap_or((0.0f64, self.surfaces[stop].n_after.recip()));
        let position_mm = if u.abs() < 1e-14 { f64::INFINITY } else { -y / u };
        // The image of the stop plane: a parallel ray from it arrives at the
        // exit pupil plane with the magnification built in.
        let parallel = self.trace_from(stop, 1.0, 0.0);
        let (yp, up) = parallel.last().copied().unwrap_or((1.0, 0.0));
        let magnification = yp + position_mm * up;
        let semi_diameter_mm = radius * magnification.abs();
        Ok(PupilSize {
            position_mm,
            diameter_mm: 2.0 * semi_diameter_mm,
            semi_diameter_mm,
            magnification,
        })
    }

    /// Paraxial `F/#`: `EFL / EPD`, with the EPD from the stop.
    ///
    /// # Errors
    /// [`SeqError::NoStop`] and friends, or [`SeqError::Afocal`].
    pub fn f_number(&self) -> Result<f64> {
        let efl = self.efl().ok_or(SeqError::Afocal { what: "F/#" })?;
        let epd = self.entrance_pupil()?.diameter_mm;
        if epd <= 0.0 {
            return Err(SeqError::Analysis("the entrance pupil diameter is zero".into()));
        }
        Ok(efl.abs() / epd)
    }

    /// Working `F/#` in image space: `1 / (2·NA)` with `NA = n·|u|` from the
    /// marginal ray that fills the stop.
    ///
    /// # Errors
    /// [`SeqError::NoStop`] and friends, or [`SeqError::Afocal`] when the
    /// marginal ray does not cross the axis.
    pub fn working_f_number(&self) -> Result<f64> {
        self.stop_radius()?;
        let marginal = self.marginal_states();
        let (_, u) = *marginal.last().ok_or(SeqError::NoSurfaces)?;
        let n_image = self.surfaces.last().map_or(1.0, |s| s.n_after);
        let na = n_image * u.abs();
        if na < 1e-15 {
            return Err(SeqError::Afocal { what: "working F/#" });
        }
        Ok(1.0 / (2.0 * na))
    }

    /// Launch height in mm of the marginal ray that just fills the stop.
    #[must_use]
    pub fn marginal_launch_height(&self) -> f64 {
        let Some(stop) = self.stop_index else {
            return 1.0;
        };
        let Some(radius) = self.surfaces.get(stop).and_then(|s| s.semi_diameter_mm) else {
            return 1.0;
        };
        let y_stop = self.trace(1.0, 0.0).get(stop).map_or(0.0, |s| s.0);
        if y_stop.abs() < 1e-15 { 1.0 } else { radius / y_stop.abs() }
    }

    /// The marginal ray that fills the stop: states after each surface.
    #[must_use]
    pub fn marginal_states(&self) -> Vec<(f64, f64)> {
        self.trace(self.marginal_launch_height(), 0.0)
    }

    /// Image height of the paraxial chief ray for a field angle in degrees.
    ///
    /// # Errors
    /// [`SeqError::NoStop`] without a stop.
    pub fn paraxial_image_height(&self, field_angle_deg: f64) -> Result<f64> {
        let states = self.chief_ray(field_angle_deg.to_radians())?;
        Ok(states.last().map_or(0.0, |s| s.0))
    }

    /// Collects the first-order description.
    #[must_use]
    pub fn properties(&self) -> ParaxialProperties {
        ParaxialProperties {
            efl_mm: self.efl(),
            bfl_mm: self.bfl(),
            f_number: self.f_number().ok(),
            working_f_number: self.working_f_number().ok(),
            magnification: self.magnification(),
            entrance_pupil: self.entrance_pupil().ok(),
            exit_pupil: self.exit_pupil().ok(),
        }
    }

    /// The paraxial state `(y, u)` of the chief ray at the image surface.
    ///
    /// # Errors
    /// [`SeqError::NoStop`] without a stop.
    pub fn chief_state_at_image(&self, field_angle_deg: f64) -> Result<(f64, f64)> {
        let states = self.chief_ray(field_angle_deg.to_radians())?;
        states.last().copied().ok_or(SeqError::NoSurfaces)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_transfer_round_trips_through_a_surface() {
        let s = ParaxialSurface {
            curvature_mm: 0.02,
            power: 0.01,
            thickness_mm: 5.0,
            n_before: 1.0,
            n_after: 1.5,
            reflective: false,
            semi_diameter_mm: None,
        };
        let (y, u) = s.refract(2.0, 0.1);
        assert!((s.unrefract(y, u) - 0.1).abs() < 1e-15);
    }
}
