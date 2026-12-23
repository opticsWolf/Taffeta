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
//! # Return legs
//!
//! A stack written with negative gaps ([`SequentialSystem::folds_at_mirrors`]
//! is `false`) keeps its own axes and lets the light run backwards along them
//! after a mirror. The paraxial state here is carried in the frame of the
//! *light*, not of the axis, so two things follow:
//!
//! - a transfer is the gap's magnitude, `y ← y + |t|·u`: the ray always
//!   advances along its own direction, whether that is `+z` or `−z` of the
//!   surface it left;
//! - a surface reached against its local `+z` has the negative of its power
//!   ([`crate::system::ResolvedSurface::paraxial_power`]), because the same sag bends the
//!   other way when the beam comes from the far side.
//!
//! Both are `taffeta_core`'s own sign, folded into the second: with them a
//! lens + mirror + the same lens traces exactly like the unfolded two-lens
//! system — the same `EFL`, the same heights, the same pupils — which is the
//! test that pins the convention (`a_double_pass_equals_the_unfolded_twin`).
//!
//! [`SequentialSystem::folds_at_mirrors`]: crate::system::SequentialSystem::folds_at_mirrors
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
    /// Paraxial vertex curvature in 1/mm along the `x` meridian.
    ///
    /// For a rotationally symmetric surface this is the curvature;
    /// [`ParaxialSurface::curvature_y_mm`] is the same. A cylinder, biconic
    /// or toroid has two.
    pub curvature_mm: f64,
    /// Paraxial vertex curvature in 1/mm along the `y` meridian.
    pub curvature_y_mm: f64,
    /// Refracting power in 1/mm along the `x` meridian, from the surface's
    /// interaction.
    ///
    /// Signed for the direction the light arrives from: a surface on a return
    /// leg bends the other way, so its power is the negative of the descending
    /// one. See [`crate::system::ResolvedSurface::paraxial_power`].
    pub power: f64,
    /// Refracting power in 1/mm along the `y` meridian.
    pub power_y: f64,
    /// Distance to the next vertex in mm (positive along the folded axis).
    ///
    /// Always the magnitude of the stack's own gap: the paraxial state is
    /// carried in the frame of the *light*, so a return leg — written with a
    /// negative thickness — is a positive transfer of the same length, and the
    /// sign of the curvature is what carries the reversal (see
    /// [`ParaxialSurface::power`]).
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
    /// Transfer `[A, B, C, D]` of `(y, u)` across the gap after the surface in
    /// the `x` and the `y` meridian, when that gap is a gradient medium.
    pub gradient_transfer: Option<[[f64; 4]; 2]>,
}

impl ParaxialSurface {
    /// The ray state just before the next surface, from the one just after
    /// this one.
    #[must_use]
    pub fn transfer(&self, y: f64, u: f64, y_meridian: bool) -> (f64, f64) {
        match &self.gradient_transfer {
            None => (y + self.thickness_mm * u, u),
            Some(meridians) => {
                let [a, b, c, d] = meridians[usize::from(y_meridian)];
                (a * y + b * u, c * y + d * u)
            }
        }
    }

    /// Undoes [`ParaxialSurface::transfer`].
    #[must_use]
    pub fn untransfer(&self, y: f64, u: f64, y_meridian: bool) -> (f64, f64) {
        match &self.gradient_transfer {
            None => (y - self.thickness_mm * u, u),
            Some(meridians) => {
                let [a, b, c, d] = meridians[usize::from(y_meridian)];
                let determinant = a * d - b * c;
                ((d * y - b * u) / determinant, (a * u - c * y) / determinant)
            }
        }
    }

    /// Applies the surface to a paraxial state in the `x` meridian.
    #[must_use]
    pub fn refract(&self, y: f64, u: f64) -> (f64, f64) {
        (y, (self.n_before * u - y * self.power) / self.n_after)
    }

    /// Applies the surface to a paraxial state in the `y` meridian.
    #[must_use]
    pub fn refract_y(&self, y: f64, u: f64) -> (f64, f64) {
        (y, (self.n_before * u - y * self.power_y) / self.n_after)
    }

    /// Undoes [`ParaxialSurface::refract`] (the `x` meridian).
    #[must_use]
    pub fn unrefract(&self, y: f64, u_after: f64) -> f64 {
        (self.n_after * u_after + y * self.power) / self.n_before
    }

    /// Undoes [`ParaxialSurface::refract_y`] (the `y` meridian).
    #[must_use]
    pub fn unrefract_y(&self, y: f64, u_after: f64) -> f64 {
        (self.n_after * u_after + y * self.power_y) / self.n_before
    }

    /// The surface power in 1/mm along a meridian (`true` = `y`).
    #[must_use]
    pub fn power_meridian(&self, y_meridian: bool) -> f64 {
        if y_meridian { self.power_y } else { self.power }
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
    /// Effective focal length in mm; `None` for an afocal system and for an
    /// astigmatic one (which has two — see `efl_x_mm` / `efl_y_mm`).
    pub efl_mm: Option<f64>,
    /// Effective focal length in the `x` meridian in mm; `None` when that
    /// meridian is afocal.
    pub efl_x_mm: Option<f64>,
    /// Effective focal length in the `y` meridian in mm; `None` when that
    /// meridian is afocal.
    pub efl_y_mm: Option<f64>,
    /// Back focal distance from the last optical surface in mm; `None` for
    /// an afocal or astigmatic system.
    pub bfl_mm: Option<f64>,
    /// Back focal distance in the `x` meridian in mm.
    pub bfl_x_mm: Option<f64>,
    /// Back focal distance in the `y` meridian in mm.
    pub bfl_y_mm: Option<f64>,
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
            let (power_x, power_y) = s.paraxial_powers(n_before, n_after, wavelength_nm);
            let (curvature_x, curvature_y) = s.surface.geometry.paraxial_curvatures();
            let gradient = s
                .medium_after
                .gradient()
                .filter(|_| i + 1 < system.len())
                .map(|profile| crate::approach::paraxial_transfer(profile, n_after, s.depth_mm));
            surfaces.push(ParaxialSurface {
                curvature_mm: curvature_x,
                curvature_y_mm: curvature_y,
                power: power_x,
                power_y,
                thickness_mm: s.light_distance_mm,
                n_before,
                n_after,
                reflective,
                semi_diameter_mm: s.semi_diameter_mm(),
                gradient_transfer: gradient.map(|(meridians, _)| meridians),
            });
            n_before = gradient.map_or(n_after, |(_, n_end)| n_end);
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

    /// Whether any surface has different `x` and `y` meridian powers, so the
    /// system is astigmatic to first order (a cylinder, biconic or toroid
    /// somewhere in it).
    ///
    /// An astigmatic system has no single EFL, BFL, ABCD matrix or pupil:
    /// [`ParaxialSystem::abcd`] and the pupil/`F/#` queries refuse it
    /// explicitly, `efl()`/`bfl()`/`magnification()` return `None`, and the
    /// per‑meridian queries (`efl_x`, `efl_y`, `abcd_x`, `abcd_y`, …) answer
    /// instead. The scalar [`ParaxialSystem::trace`] is the `x` meridian.
    #[must_use]
    pub fn is_astigmatic(&self) -> bool {
        self.surfaces
            .iter()
            .any(|s| s.power != s.power_y || s.gradient_transfer.is_some_and(|[x, y]| x != y))
    }

    /// The explicit refusal shared by the scalar queries an astigmatic system
    /// does not have.
    fn refuse_astigmatic(&self, what: &str) -> Result<()> {
        if self.is_astigmatic() {
            Err(SeqError::Analysis(format!(
                "{what} is undefined for an astigmatic system (its x and y meridians differ); \
                 ask per meridian (efl_x/efl_y, abcd_x/abcd_y, bfl_x/bfl_y)"
            )))
        } else {
            Ok(())
        }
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
    /// [`SeqError::NoSurfaces`] for an empty model, and
    /// [`SeqError::Analysis`] for an astigmatic system, which has two matrices
    /// ([`ParaxialSystem::abcd_x`] / [`ParaxialSystem::abcd_y`]) and not one.
    pub fn abcd(&self) -> Result<taffeta_core::nalgebra::Matrix2<f64>> {
        self.refuse_astigmatic("a single ABCD matrix")?;
        self.abcd_meridian(false)
    }

    /// The ABCD matrix of the `x` meridian.
    ///
    /// # Errors
    /// [`SeqError::NoSurfaces`] for an empty model.
    pub fn abcd_x(&self) -> Result<taffeta_core::nalgebra::Matrix2<f64>> {
        self.abcd_meridian(false)
    }

    /// The ABCD matrix of the `y` meridian.
    ///
    /// # Errors
    /// [`SeqError::NoSurfaces`] for an empty model.
    pub fn abcd_y(&self) -> Result<taffeta_core::nalgebra::Matrix2<f64>> {
        self.abcd_meridian(true)
    }

    fn abcd_meridian(&self, y_meridian: bool) -> Result<taffeta_core::nalgebra::Matrix2<f64>> {
        use taffeta_core::nalgebra::Matrix2;
        if self.surfaces.is_empty() {
            return Err(SeqError::NoSurfaces);
        }
        let mut m = Matrix2::identity();
        for (i, s) in self.surfaces.iter().enumerate() {
            let element = Matrix2::new(
                1.0,
                0.0,
                -s.power_meridian(y_meridian) / s.n_after,
                s.n_before / s.n_after,
            );
            m = element * m;
            if i + 1 < self.surfaces.len() {
                let gap = match &s.gradient_transfer {
                    None => crate::abcd::free_space(s.thickness_mm),
                    Some(meridians) => {
                        let [a, b, c, d] = meridians[usize::from(y_meridian)];
                        Matrix2::new(a, b, c, d)
                    }
                };
                m = gap * m;
            }
        }
        Ok(m)
    }

    /// Traces a paraxial ray from the first surface vertex to the last in the
    /// `x` meridian, returning the state after each surface.
    ///
    /// For the `y` meridian use [`ParaxialSystem::trace_y`]; on a rotationally
    /// symmetric system the two agree.
    #[must_use]
    pub fn trace(&self, y0: f64, u0: f64) -> Vec<(f64, f64)> {
        self.trace_meridian(y0, u0, false)
    }

    /// Traces a paraxial ray in the `y` meridian.
    #[must_use]
    pub fn trace_y(&self, y0: f64, u0: f64) -> Vec<(f64, f64)> {
        self.trace_meridian(y0, u0, true)
    }

    fn trace_meridian(&self, y0: f64, u0: f64, y_meridian: bool) -> Vec<(f64, f64)> {
        let mut states = Vec::with_capacity(self.surfaces.len());
        let mut y = y0;
        let mut u = u0;
        for s in &self.surfaces {
            let (y2, u2) = if y_meridian { s.refract_y(y, u) } else { s.refract(y, u) };
            states.push((y2, u2));
            (y, u) = s.transfer(y2, u2, y_meridian);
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
            (y, u) = self.surfaces[i - 1].transfer(y, u, false);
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
            (y, u) = self.surfaces[i].untransfer(y, u, false);
            u = self.surfaces[i].unrefract(y, u);
        }
        (y, u)
    }

    /// The paraxial marginal ray of the `x` meridian: a parallel ray at unit
    /// height, i.e. the ray whose launch height is 1 mm at the first surface.
    #[must_use]
    pub fn marginal_ray(&self) -> Vec<(f64, f64)> {
        self.trace(1.0, 0.0)
    }

    /// The paraxial marginal ray of the `y` meridian.
    #[must_use]
    pub fn marginal_ray_y(&self) -> Vec<(f64, f64)> {
        self.trace_y(1.0, 0.0)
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
    /// [`SeqError::NoStop`] without a stop, and [`SeqError::Analysis`] for an
    /// astigmatic system, whose chief ray differs per meridian.
    pub fn chief_ray(&self, field_angle_rad: f64) -> Result<Vec<(f64, f64)>> {
        self.refuse_astigmatic("a single chief ray")?;
        let stop = self.stop_index.ok_or(SeqError::NoStop)?;
        let u0 = field_angle_rad.tan();
        // Two trial traces: the field ray through the first vertex, and the
        // unit-height parallel ray whose height at the stop is the scaling.
        let trial = self.trace(0.0, u0);
        let unit = self.trace(1.0, 0.0);
        let y_stop_field = trial.get(stop).map_or(0.0, |s| s.0);
        let y_stop_unit = unit.get(stop).map_or(0.0, |s| s.0);
        let y0 = if y_stop_unit.abs() > 1e-15 {
            -y_stop_field / y_stop_unit
        } else {
            0.0
        };
        Ok(self.trace(y0, u0))
    }

    /// The object-space slope a finite-conjugate ray leaving the object point
    /// at `height` needs to cross the plane of surface `index` at `target`.
    ///
    /// This is the launch a **telecentric object space** needs. There the
    /// entrance pupil is at infinity, so a pupil coordinate is not a point on
    /// any plane in front of the system: it names an intersection with the stop
    /// plane, and the direction that produces it is the unknown. The trace is
    /// linear in `(height, slope)`, so two trial traces at surface `index` give
    /// the slope outright:
    ///
    /// ```text
    /// y(index) = a·(height + d·u) + b·u   ⇒   u = (target − a·height) / (a·d + b)
    /// ```
    ///
    /// with `a` the height a unit parallel ray reaches there and `b` the height
    /// a unit slope from the first vertex does. The x and y components are
    /// independent (the paraxial model has no tilt), so one solve serves both.
    ///
    /// # Errors
    /// [`SeqError::IndexOutOfRange`] for a surface the model does not have,
    /// [`SeqError::FieldConjugateMismatch`] for an object at infinity (its
    /// launch is a height, not a slope), and [`SeqError::Analysis`] when the
    /// two planes coincide, so that no slope reaches `target`.
    pub fn launch_slope_at(&self, index: usize, height: (f64, f64), target: (f64, f64)) -> Result<(f64, f64)> {
        self.refuse_astigmatic("a single launch slope")?;
        let distance_mm = match self.conjugate {
            Conjugate::Finite { distance_mm } => distance_mm,
            Conjugate::Infinite => {
                return Err(SeqError::FieldConjugateMismatch {
                    field: "height",
                    conjugate: "infinite",
                });
            }
        };
        let count = self.surfaces.len();
        let at = |states: Vec<(f64, f64)>| states.get(index).map(|state| state.0);
        let a = at(self.trace(1.0, 0.0)).ok_or(SeqError::IndexOutOfRange { index, count })?;
        let b = at(self.trace(0.0, 1.0)).ok_or(SeqError::IndexOutOfRange { index, count })?;
        let denominator = a * distance_mm + b;
        if denominator.abs() < 1e-15 {
            return Err(SeqError::Analysis(format!(
                "surface {index} sits at the paraxial image of the object plane: no slope reaches \
                 it from an object point"
            )));
        }
        Ok((
            (target.0 - a * height.0) / denominator,
            (target.1 - a * height.1) / denominator,
        ))
    }

    /// Effective focal length in mm (`−y/u'` for a collimated axial beam);
    /// `None` for an afocal system and for an astigmatic one, which has two
    /// ([`ParaxialSystem::efl_x`] / [`ParaxialSystem::efl_y`]).
    #[must_use]
    pub fn efl(&self) -> Option<f64> {
        if self.is_astigmatic() {
            return None;
        }
        self.efl_x()
    }

    /// Effective focal length of the `x` meridian in mm; `None` when that
    /// meridian is afocal.
    #[must_use]
    pub fn efl_x(&self) -> Option<f64> {
        let (_, u) = *self.marginal_ray().last()?;
        if u.abs() < 1e-14 { None } else { Some(-1.0 / u) }
    }

    /// Effective focal length of the `y` meridian in mm; `None` when that
    /// meridian is afocal (a cylinder lens has no `y` EFL: it focuses to a
    /// line, not a point).
    #[must_use]
    pub fn efl_y(&self) -> Option<f64> {
        let (_, u) = *self.marginal_ray_y().last()?;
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
    /// point. `None` for an afocal or astigmatic system (use
    /// [`ParaxialSystem::bfl_x`] / [`ParaxialSystem::bfl_y`]).
    #[must_use]
    pub fn bfl(&self) -> Option<f64> {
        if self.is_astigmatic() {
            return None;
        }
        self.bfl_meridian(false)
    }

    /// Back focal distance of the `x` meridian in mm.
    #[must_use]
    pub fn bfl_x(&self) -> Option<f64> {
        self.bfl_meridian(false)
    }

    /// Back focal distance of the `y` meridian in mm.
    #[must_use]
    pub fn bfl_y(&self) -> Option<f64> {
        self.bfl_meridian(true)
    }

    fn bfl_meridian(&self, y_meridian: bool) -> Option<f64> {
        let trace = |y0: f64, u0: f64| {
            if y_meridian {
                self.trace_y(y0, u0)
            } else {
                self.trace(y0, u0)
            }
        };
        let states = match self.conjugate {
            Conjugate::Infinite => trace(1.0, 0.0),
            Conjugate::Finite { distance_mm } => trace(distance_mm, 1.0),
        };
        // A stack with no optical row at all falls back to its last surface.
        let index = self.bfl_index.or_else(|| states.len().checked_sub(1))?;
        let (y, u) = *states.get(index)?;
        if u.abs() < 1e-14 { None } else { Some(-y / u) }
    }

    /// Distance in mm from the vertex of surface `index` to the axial focus,
    /// positive toward the image.
    ///
    /// # Errors
    /// [`SeqError::IndexOutOfRange`] when `index` is not a surface,
    /// [`SeqError::Afocal`] when the marginal ray does not cross the axis, and
    /// [`SeqError::Analysis`] for an astigmatic system (see
    /// [`ParaxialSystem::focus_distance_from_x`] /
    /// [`ParaxialSystem::focus_distance_from_y`]).
    pub fn focus_distance_from(&self, index: usize) -> Result<f64> {
        self.refuse_astigmatic("a single focus distance")?;
        self.focus_distance_from_meridian(index, false)
    }

    /// Distance in mm from the vertex of surface `index` to the `x` meridian's
    /// axial focus.
    ///
    /// # Errors
    /// [`SeqError::IndexOutOfRange`] / [`SeqError::Afocal`] as
    /// [`ParaxialSystem::focus_distance_from`].
    pub fn focus_distance_from_x(&self, index: usize) -> Result<f64> {
        self.focus_distance_from_meridian(index, false)
    }

    /// Distance in mm from the vertex of surface `index` to the `y` meridian's
    /// axial focus.
    ///
    /// # Errors
    /// [`SeqError::IndexOutOfRange`] / [`SeqError::Afocal`] as
    /// [`ParaxialSystem::focus_distance_from`].
    pub fn focus_distance_from_y(&self, index: usize) -> Result<f64> {
        self.focus_distance_from_meridian(index, true)
    }

    fn focus_distance_from_meridian(&self, index: usize, y_meridian: bool) -> Result<f64> {
        let states = if y_meridian {
            self.marginal_ray_y()
        } else {
            self.marginal_ray()
        };
        let (y, u) = *states.get(index).ok_or(SeqError::IndexOutOfRange {
            index,
            count: self.surfaces.len(),
        })?;
        if u.abs() < 1e-14 {
            return Err(SeqError::Afocal { what: "focus distance" });
        }
        Ok(-y / u)
    }

    /// Transverse magnification, for a finite conjugate only; `None` for an
    /// astigmatic system (its two meridians magnify differently), an afocal
    /// image, or an infinite conjugate.
    #[must_use]
    pub fn magnification(&self) -> Option<f64> {
        if self.is_astigmatic() {
            return None;
        }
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

    /// The axial position of the entrance pupil: the paraxial image of the stop
    /// seen from object space, `∞` when the stop sits at the front focal point
    /// (a telecentric object space).
    ///
    /// This is the pupil's *place*, which the stop's index alone fixes, so it
    /// survives a stop that carries no clear aperture — where the pupil's size
    /// (and hence [`ParaxialSystem::entrance_pupil`]) is undefined. A caller
    /// that supplies the pupil size itself, such as an EPD launch, needs only
    /// this much.
    ///
    /// # Errors
    /// [`SeqError::NoStop`] when the system declares no stop, and
    /// [`SeqError::Analysis`] for an astigmatic system, whose entrance pupil
    /// is elliptical (two meridians, two pupils).
    pub fn entrance_pupil_position(&self) -> Result<f64> {
        self.refuse_astigmatic("a single entrance pupil")?;
        let stop = self.stop_index.ok_or(SeqError::NoStop)?;
        if self.surfaces.get(stop).is_none() {
            return Err(SeqError::IndexOutOfRange {
                index: stop,
                count: self.surfaces.len(),
            });
        }
        // Reverse ray from the stop centre with unit slope in the medium in
        // front of it: where it crosses the axis is the pupil centre.
        let (y0, u0) = self.trace_back(stop, 0.0, 1.0);
        Ok(if u0.abs() < 1e-14 { f64::INFINITY } else { y0 / u0 })
    }

    /// The entrance pupil: the paraxial image of the stop seen from object
    /// space.
    ///
    /// # Errors
    /// [`SeqError::NoStop`] / [`SeqError::StopWithoutAperture`] when the stop is
    /// unusable, and [`SeqError::Analysis`] for an astigmatic system.
    pub fn entrance_pupil(&self) -> Result<PupilSize> {
        self.refuse_astigmatic("a single entrance pupil")?;
        let stop = self.stop_index.ok_or(SeqError::NoStop)?;
        let radius = self.stop_radius()?;
        // Unit parallel ray: its height at the stop scales the stop radius to
        // the launch height, which is the entrance pupil radius.
        let unit = self.trace(1.0, 0.0);
        let y_stop = unit.get(stop).map(|s| s.0).ok_or(SeqError::IndexOutOfRange {
            index: stop,
            count: self.surfaces.len(),
        })?;
        if y_stop.abs() < 1e-15 {
            return Err(SeqError::Analysis(format!(
                "the stop (surface {stop}) is at the paraxial image of the first surface: its \
                 entrance pupil has infinite size"
            )));
        }
        let magnification = 1.0 / y_stop;
        let position_mm = self.entrance_pupil_position()?;
        let semi_diameter_mm = radius * magnification.abs();
        Ok(PupilSize {
            position_mm,
            diameter_mm: 2.0 * semi_diameter_mm,
            semi_diameter_mm,
            magnification,
        })
    }

    /// The axial position of the exit pupil: the paraxial image of the stop
    /// seen from image space, `∞` when the stop sits at the rear focal point
    /// (a telecentric image space).
    ///
    /// This is the pupil's *place*, which the stop's index alone fixes, so it
    /// survives a stop that carries no clear aperture — where the pupil's size
    /// (and hence [`ParaxialSystem::exit_pupil`]) is undefined. A caller that
    /// only needs the reference sphere of a wavefront, such as
    /// [`crate::analysis::Wavefront`], needs only this much.
    ///
    /// # Errors
    /// [`SeqError::NoStop`] when the system declares no stop, and
    /// [`SeqError::Analysis`] for an astigmatic system (two exit pupils).
    pub fn exit_pupil_position(&self) -> Result<f64> {
        self.refuse_astigmatic("a single exit pupil")?;
        let stop = self.stop_index.ok_or(SeqError::NoStop)?;
        if self.surfaces.get(stop).is_none() {
            return Err(SeqError::IndexOutOfRange {
                index: stop,
                count: self.surfaces.len(),
            });
        }
        // A ray from the stop centre through the surfaces behind it: where it
        // crosses the axis is the pupil centre, measured from the last vertex.
        let (y, u) = self
            .trace_from(stop, 0.0, 1.0)
            .last()
            .copied()
            .unwrap_or((0.0f64, self.surfaces[stop].n_after.recip()));
        Ok(if u.abs() < 1e-14 { f64::INFINITY } else { -y / u })
    }

    /// The exit pupil: the paraxial image of the stop seen from image space.
    ///
    /// # Errors
    /// [`SeqError::NoStop`] / [`SeqError::StopWithoutAperture`] when the stop is
    /// unusable, and [`SeqError::Analysis`] for an astigmatic system.
    pub fn exit_pupil(&self) -> Result<PupilSize> {
        self.refuse_astigmatic("a single exit pupil")?;
        let radius = self.stop_radius()?;
        let position_mm = self.exit_pupil_position()?;
        let stop = self.stop_index.ok_or(SeqError::NoStop)?;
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
    /// [`SeqError::NoStop`] and friends, [`SeqError::Afocal`], or
    /// [`SeqError::Analysis`] for an astigmatic system (two EFLs, two pupils).
    pub fn f_number(&self) -> Result<f64> {
        self.refuse_astigmatic("a single F/#")?;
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
    /// [`SeqError::NoStop`] and friends, [`SeqError::Afocal`] when the
    /// marginal ray does not cross the axis, or [`SeqError::Analysis`] for an
    /// astigmatic system (two working angles).
    pub fn working_f_number(&self) -> Result<f64> {
        self.refuse_astigmatic("a single working F/#")?;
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
        if y_stop.abs() < 1e-15 {
            1.0
        } else {
            radius / y_stop.abs()
        }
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
            efl_x_mm: self.efl_x(),
            efl_y_mm: self.efl_y(),
            bfl_mm: self.bfl(),
            bfl_x_mm: self.bfl_x(),
            bfl_y_mm: self.bfl_y(),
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
    use std::sync::Arc;

    use taffeta_core::Surface;
    use taffeta_core::interaction::{PassThrough, Reflective, Refractive};
    use taffeta_core::material::{Constant, Material, Vacuum};

    use crate::system::{SeqSurface, SequentialSystem};

    type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

    const D_LINE: f64 = 587.5618;

    fn air() -> Arc<dyn Material> {
        Arc::new(Vacuum)
    }

    /// A glass of index 1.5 at every wavelength, so the first-order numbers do
    /// not depend on a dispersion model.
    fn glass() -> Arc<dyn Material> {
        Arc::new(Constant::real("n=1.5", 1.5))
    }

    /// A refracting row of the given radius, gap and semi-diameter.
    fn face(radius_mm: f64, medium: Arc<dyn Material>, thickness_mm: f64) -> Result<SeqSurface> {
        Ok(SeqSurface::new(
            Surface::new(
                Arc::new(taffeta_core::Conic::from_radius(radius_mm, 0.0)?),
                Arc::new(Refractive::default()),
            ),
            medium,
            thickness_mm,
        ))
    }

    /// A plane row: a mirror when asked, a pass-through reference plane
    /// otherwise.
    fn plane(medium: Arc<dyn Material>, thickness_mm: f64, mirror: bool) -> SeqSurface {
        let interaction: Arc<dyn taffeta_core::Interaction> = if mirror {
            Arc::new(Reflective::default())
        } else {
            Arc::new(PassThrough)
        };
        SeqSurface::new(
            Surface::new(Arc::new(taffeta_core::Conic::plane()), interaction),
            medium,
            thickness_mm,
        )
    }

    /// A symmetric biconvex singlet: R = ±50 mm, 5 mm of n = 1.5. The front
    /// face carries a 10 mm aperture and is the stop when `stop` is set.
    fn lens(stop: bool) -> Result<Vec<SeqSurface>> {
        let mut front = face(50.0, glass(), 5.0)?;
        front.surface = front.surface.with_aperture(taffeta_core::Aperture::circular(10.0));
        if stop {
            front.role = crate::system::SurfaceRole::Stop;
        }
        Ok(vec![front, face(-50.0, air(), 0.0)?])
    }

    /// A flat image plane `thickness_mm` after the row before it.
    fn image_plane(thickness_mm: f64) -> SeqSurface {
        let mut plane = plane(air(), thickness_mm, false);
        plane.role = crate::system::SurfaceRole::Image;
        plane
    }

    /// The lens, a flat mirror against its rear vertex, and the same lens
    /// again on the way back: a double pass written the way a Zemax file
    /// writes it, with negative gaps on the return leg.
    ///
    /// The return leg's faces carry the *same* radii as the descending ones
    /// (`-50` and `+50`), which is the point of the sign convention: the file's
    /// axis does not turn, so the returning light meets each face from behind
    /// and [`crate::system::ResolvedSurface::paraxial_power`] does the flipping.
    fn double_pass() -> Result<SequentialSystem> {
        let mut system = SequentialSystem::vacuum();
        for row in lens(true)? {
            system.push(row);
        }
        system.push(plane(air(), 0.0, true));
        system.push(face(-50.0, glass(), -5.0)?);
        system.push(face(50.0, air(), -20.0)?);
        system.push(image_plane(0.0));
        Ok(system)
    }

    /// The unfolded twin of [`double_pass`]: two of the same lens, the mirror
    /// against the first one's rear vertex unfolded to a zero gap and to the
    /// *mirrored* copy of the lens, which for this symmetric singlet is the
    /// lens itself.
    fn two_lenses() -> Result<SequentialSystem> {
        let mut system = SequentialSystem::vacuum();
        for row in lens(true)? {
            system.push(row);
        }
        for row in lens(false)? {
            system.push(row);
        }
        if let Some(rear) = system.surfaces.get_mut(3) {
            rear.thickness_mm = 20.0;
        }
        system.push(image_plane(0.0));
        Ok(system)
    }

    fn paraxial(system: &SequentialSystem) -> Result<ParaxialSystem> {
        ParaxialSystem::new(&system.resolve()?, D_LINE)
    }

    #[track_caller]
    fn assert_close(got: f64, want: f64, tolerance: f64, what: &str) {
        let scale = want.abs().max(got.abs()).max(1e-30);
        let error = (got - want).abs() / scale;
        assert!(error <= tolerance, "{what}: got {got}, want {want}, {error:e} relative");
    }

    #[test]
    fn a_transfer_round_trips_through_a_surface() {
        let s = ParaxialSurface {
            curvature_mm: 0.02,
            curvature_y_mm: 0.02,
            power: 0.01,
            power_y: 0.01,
            thickness_mm: 5.0,
            n_before: 1.0,
            n_after: 1.5,
            reflective: false,
            semi_diameter_mm: None,
            gradient_transfer: None,
        };
        let (y, u) = s.refract(2.0, 0.1);
        assert!((s.unrefract(y, u) - 0.1).abs() < 1e-15);
    }

    #[test]
    fn a_double_pass_equals_the_unfolded_twin() -> TestResult {
        let pass = paraxial(&double_pass()?)?;
        let twin = paraxial(&two_lenses()?)?;
        let pass_system = double_pass()?.resolve()?;
        let twin_system = two_lenses()?.resolve()?;
        // The pass writes a return gap, so its second half is traced against
        // the surfaces' own +z; the twin never turns.
        assert!(!double_pass()?.folds_at_mirrors());
        assert!(pass_system.surfaces()[3].reversed, "the return leg is reversed");
        assert!(twin_system.surfaces().iter().all(|s| !s.reversed));

        // The first-order numbers of the two are one system in two spellings.
        let (pass_efl, twin_efl) = (pass.efl(), twin.efl());
        assert_close(pass_efl.unwrap_or(f64::NAN), twin_efl.unwrap_or(f64::NAN), 1e-12, "EFL");
        let bfl = (pass.bfl(), twin.bfl());
        assert_close(bfl.0.unwrap_or(f64::NAN), bfl.1.unwrap_or(f64::NAN), 1e-12, "BFL");
        // And both are the hand y–nu trace of the double pass, face by face:
        // u = −0.01/1.5 = −6.6667e-3 out of R = +50 with y = 0.96667 at the
        // rear face; u = −19.6667e-3 there into R = −50; the flat mirror leaves
        // both alone; u = −19.5556e-3 out of the returning −50 face with
        // y = 0.86889 after 5 mm of glass; u = −38.0222e-3 out of the returning
        // +50 face. So EFL = 1/38.0222e-3 and BFL = 0.86889/38.0222e-3.
        assert_close(pass_efl.ok_or("a focus")?, 26.3004091174752, 1e-12, "the hand EFL");
        assert_close(bfl.0.ok_or("a focus")?, 22.8521332554062, 1e-12, "the hand BFL");

        // The same heights after the same physical surfaces.
        let pass_states = pass.trace(1.0, 0.0);
        let twin_states = twin.trace(1.0, 0.0);
        for (pass_index, twin_index) in [(0, 0), (1, 1), (3, 2), (4, 3)] {
            assert_close(pass_states[pass_index].0, twin_states[twin_index].0, 1e-12, "height");
            assert_close(pass_states[pass_index].1, twin_states[twin_index].1, 1e-12, "slope");
        }

        // Pupils too: the stop is the first face of both.
        let (pass_entrance, twin_entrance) = (pass.entrance_pupil()?, twin.entrance_pupil()?);
        assert_close(
            pass_entrance.position_mm,
            twin_entrance.position_mm,
            1e-12,
            "entrance pupil",
        );
        assert_close(
            pass_entrance.magnification,
            twin_entrance.magnification,
            1e-12,
            "entrance magn",
        );
        let (pass_exit, twin_exit) = (pass.exit_pupil()?, twin.exit_pupil()?);
        assert_close(pass_exit.position_mm, twin_exit.position_mm, 1e-12, "exit pupil");
        assert_close(
            pass_exit.semi_diameter_mm,
            twin_exit.semi_diameter_mm,
            1e-12,
            "exit radius",
        );
        // And the chief ray of a 2° field lands in the same place.
        assert_close(
            pass.paraxial_image_height(2.0)?,
            twin.paraxial_image_height(2.0)?,
            1e-12,
            "paraxial image height",
        );
        Ok(())
    }

    #[test]
    fn a_double_pass_keeps_the_image_distance_of_its_twin() -> TestResult {
        let pass = paraxial(&double_pass()?)?;
        // The last optical row is the far face of the lens, so the back focal
        // distance is measured from it — the image plane 20 mm down the
        // returning beam does not move it.
        let bfl = pass.bfl().ok_or("a focus")?;
        assert_close(
            bfl,
            pass.focus_distance_from(4)?,
            1e-12,
            "measured from the last optical surface",
        );
        // Which puts the focus 2.852 mm past that plane: the plane sits behind
        // the focus, so the spot there is the overshoot times the final slope.
        let overshoot = pass.focus_distance_from(5)?;
        assert_close(bfl - 20.0, overshoot, 1e-12, "the focus past the image plane");
        let (y, u) = pass.trace(10.0, 0.0)[5];
        assert_close(y.abs(), overshoot * u.abs(), 1e-12, "the defocused spot");
        Ok(())
    }

    #[test]
    fn a_spherical_mirror_reports_minus_half_its_radius() -> TestResult {
        // Convention: a radius is measured in the surface's own frame, whose
        // +z is the direction the light arrives from, so a concave mirror facing
        // the beam has a negative radius (its centre of curvature is on the
        // object side) and a positive focal length — the Zemax statement,
        // `f = −R/2`, and this crate's `φ = −2·n·c`.
        for radius in [-100.0, -250.0, 400.0] {
            let mut system = SequentialSystem::vacuum();
            let mut mirror = SeqSurface::new(
                Surface::new(
                    Arc::new(taffeta_core::Conic::from_radius(radius, 0.0)?),
                    Arc::new(Reflective::default()),
                ),
                air(),
                0.0,
            );
            mirror.role = crate::system::SurfaceRole::Normal;
            system.push(mirror);
            system.push(plane(air(), 0.0, false));
            let paraxial = paraxial(&system)?;
            let efl = paraxial.efl().ok_or("a focus")?;
            assert_close(efl, -radius / 2.0, 1e-12, "the mirror's focal length");
            // The reflected axis is the one a back focal distance measures
            // along, and the mirror is the last optical surface.
            assert_close(
                paraxial.focus_distance_from(0)?,
                -radius / 2.0,
                1e-12,
                "the focus from the mirror",
            );
        }
        Ok(())
    }

    #[test]
    fn a_reversed_face_transfers_its_gap_as_a_length() -> TestResult {
        // A gap of −20 mm on a return leg is a 20 mm advance along the light's
        // own direction, so the paraxial surface carries 20 and not −20.
        let pass = paraxial(&double_pass()?)?;
        let gaps: Vec<f64> = pass.surfaces().iter().map(|s| s.thickness_mm).collect();
        assert_eq!(gaps, [5.0, 0.0, 0.0, 5.0, 20.0, 0.0]);
        Ok(())
    }
}
