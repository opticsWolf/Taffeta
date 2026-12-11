// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-geometric/src/sequential.rs (MIT OR
// Apache-2.0), and from OpticsLab @ c17e08a, crates/optics-core/src/prescription.rs
// (MIT OR Apache-2.0).
//! The sequential model: an ordered stack of surfaces, each placed by a frame.
//!
//! A [`SequentialSystem`] is what a designer writes down: for every surface its
//! shape and physics, the medium after it, the distance to the next vertex, and
//! optionally a coordinate break that tilts or decenters it. [`SequentialSystem::resolve`]
//! turns that into a [`ResolvedSystem`], where every surface has exactly one
//! global [`Frame`].
//!
//! # Frames and folds
//!
//! Resolution walks the stack: surface `i` sits at the vertex reached by
//! running the previous thickness along the *current* axis, and its own
//! coordinate break (if any) is applied there. A mirror ends the segment: the
//! axis folds onto the reflected direction, so the thickness after a mirror
//! runs along the folded axis, as in Optiland's folded coordinate systems.
//! `taffeta_core::Frame::folded` does the turn and a 180° fold (a mirror at
//! normal incidence) is handled there too.
//!
//! Each surface's local `+z` is the direction of travel into it, and its
//! position is the vertex, so a ray that runs along the axis arrives with a
//! positive `z` component in every surface frame. (`taffeta_core`'s geometries
//! put their surface normal on `−z`, facing that incoming ray.)
//!
//! # Units
//!
//! Millimetres for every length, nanometres for every wavelength, `f64`
//! everywhere. Indices come from the [`Material`] handles per trace
//! wavelength, so one resolved system serves any number of wavelengths.

use std::sync::Arc;

use taffeta_core::frame::{CoordinateBreak, Frame};
use taffeta_core::material::{Material, Vacuum};
use taffeta_core::surface::Surface;
use taffeta_core::types::Vec3;

use crate::error::{Result, SeqError};

/// The object the system images.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum Conjugate {
    /// An object at infinity: rays arrive collimated, the field is an angle.
    #[default]
    Infinite,
    /// An object plane at a finite distance in front of the first vertex.
    Finite {
        /// Distance from the first surface vertex to the object plane, in mm,
        /// measured along the object-space axis (positive = in front).
        distance_mm: f64,
    },
}

impl Conjugate {
    /// Whether the object is at infinity.
    #[must_use]
    pub fn is_infinite(&self) -> bool {
        matches!(self, Self::Infinite)
    }

    /// The object distance in mm, or `f64::INFINITY`.
    #[must_use]
    pub fn distance_mm(&self) -> f64 {
        match self {
            Self::Infinite => f64::INFINITY,
            Self::Finite { distance_mm } => *distance_mm,
        }
    }

    /// The name used in messages.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Infinite => "infinite",
            Self::Finite { .. } => "finite",
        }
    }
}

/// What a row of the stack is for.
///
/// A role is a property of the *prescription*, not of a surface: it says where
/// this row sits in the design, which is what [`SequentialSystem::effective_stop`],
/// [`ResolvedSystem::image`] and [`crate::paraxial::ParaxialSystem::bfl`] read
/// instead of the "the last surface is the image" convention. What the row
/// *does* to a ray comes from its [`taffeta_core::Interaction`]
/// ([`taffeta_core::InteractionKind`]), never from here, so the two can never
/// contradict each other.
///
/// The role lives in this crate rather than in [`taffeta_core::Surface`]: a
/// stop or an image plane is a position in an ordered stack, and a surface on
/// its own has no stack to be at. (`taffeta-waveguide`'s `scene::SurfaceRole`
/// is a different axis: it says whether energy absorbed at a scene surface is
/// a loss or delivered light.)
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SurfaceRole {
    /// An ordinary optical surface: a lens face, a mirror.
    #[default]
    Normal,
    /// The aperture stop. At most one row may be the stop.
    Stop,
    /// The image surface: where a spot, a fan or a wavefront is read. At most
    /// one row may be the image.
    Image,
    /// A reference plane: it carries a coordinate break or a thickness and
    /// does nothing to the ray.
    Dummy,
}

impl SurfaceRole {
    /// Whether the surface acts on the light, i.e. whether it is a surface a
    /// focal distance or a back focal distance can be measured from.
    #[must_use]
    pub fn is_optical(self) -> bool {
        matches!(self, Self::Normal | Self::Stop)
    }

    /// Whether the surface is where an analysis reads the image.
    #[must_use]
    pub fn is_image(self) -> bool {
        matches!(self, Self::Image)
    }

    /// The name used in messages.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Self::Normal => "normal",
            Self::Stop => "stop",
            Self::Image => "image",
            Self::Dummy => "dummy",
        }
    }
}

/// Whether a surface's clear semi-diameter is the designer's or the ray
/// footprint's.
///
/// A prescription has two kinds of clear aperture: the ones the design pins —
/// the stop, which defines the pupil, and any surface a designer has fixed to a
/// known lens edge — and the ones that only exist because the beam needs room.
/// [`ClearAperture::Solved`] marks the second kind:
/// [`SequentialSystem::solve_semi_diameters`] sizes it from the marginal and
/// chief rays and leaves every [`ClearAperture::Fixed`] surface exactly as it
/// was. The marker lives on the row rather than in the
/// [`Aperture`](taffeta_core::Aperture) so that a solved surface can also start
/// out unbounded.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ClearAperture {
    /// The aperture on the surface is the design's last word: the solve never
    /// touches it, and a ray outside it is vignetted.
    #[default]
    Fixed,
    /// [`SequentialSystem::solve_semi_diameters`] replaces the surface's
    /// aperture with the largest ray height it sees, times the solve's margin.
    Solved,
}

impl ClearAperture {
    /// Whether the footprint solve sizes this surface.
    #[must_use]
    pub fn is_solved(self) -> bool {
        matches!(self, Self::Solved)
    }
}

/// One entry of a sequential surface stack.
///
/// [`SeqSurface::surface`] holds the physics (geometry, interaction, coating,
/// aperture) and, once resolved, its [`Frame`]. Resolution *overwrites* the
/// frame the surface was built with, so the placement of a surface belongs to
/// the stack and not to the surface: tilt or decenter it with
/// [`SeqSurface::with_break`], which is what
/// [`crate::builder::Row::tilt_deg`] fills in.
#[derive(Debug, Clone)]
pub struct SeqSurface {
    /// Shape, interaction, coating and aperture; the frame is filled in by
    /// [`SequentialSystem::resolve`].
    pub surface: Surface,
    /// What this row is for in the design.
    pub role: SurfaceRole,
    /// Whether the row's clear semi-diameter is pinned or solved.
    pub clear_aperture: ClearAperture,
    /// The medium the ray is in after the surface.
    ///
    /// After a mirror this is the medium the ray returns into, so a mirror
    /// should repeat the medium before it; the trace uses the branch kind
    /// rather than this field to decide where the ray continues, so a
    /// mismatch only affects the paraxial model.
    pub medium_after: Arc<dyn Material>,
    /// Distance along the axis from this vertex to the next, in mm. The last
    /// surface's thickness is unused.
    pub thickness_mm: f64,
    /// Decenter and tilt of this surface inside the frame carried forward from
    /// the previous one (a coordinate break placed *at* the vertex).
    pub break_before: Option<CoordinateBreak>,
}

impl SeqSurface {
    /// A surface with the given physics, medium after it and thickness.
    ///
    /// What the surface does comes from its
    /// [`Interaction`](taffeta_core::Interaction); whether it folds the axis
    /// follows from [`taffeta_core::Interaction::is_reflective`].
    #[must_use]
    pub fn new(surface: Surface, medium_after: Arc<dyn Material>, thickness_mm: f64) -> Self {
        Self {
            surface,
            role: SurfaceRole::Normal,
            clear_aperture: ClearAperture::Fixed,
            medium_after,
            thickness_mm,
            break_before: None,
        }
    }

    /// Gives the row a role.
    #[must_use]
    pub fn with_role(mut self, role: SurfaceRole) -> Self {
        self.role = role;
        self
    }

    /// Marks the row's clear semi-diameter as the footprint's to decide.
    ///
    /// The aperture the surface already carries is replaced by
    /// [`SequentialSystem::solve_semi_diameters`]; a surface marked solved and
    /// left unbounded is sized by the solve alone.
    #[must_use]
    pub fn with_solved_semi_diameter(mut self) -> Self {
        self.clear_aperture = ClearAperture::Solved;
        self
    }

    /// Pins the row's clear semi-diameter: the solve leaves it alone.
    #[must_use]
    pub fn with_fixed_semi_diameter(mut self) -> Self {
        self.clear_aperture = ClearAperture::Fixed;
        self
    }

    /// Adds a coordinate break at this vertex.
    #[must_use]
    pub fn with_break(mut self, break_before: CoordinateBreak) -> Self {
        self.break_before = Some(break_before);
        self
    }

    /// The surface's clear semi-diameter in mm, when it has an aperture.
    #[must_use]
    pub fn semi_diameter_mm(&self) -> Option<f64> {
        self.surface.aperture.as_ref().map(taffeta_core::Aperture::max_radial_extent)
    }
}

/// A sequential prescription: surfaces in propagation order plus the object.
#[derive(Debug, Clone)]
pub struct SequentialSystem {
    /// Index of the medium in front of the first surface.
    pub object: Arc<dyn Material>,
    /// Where the object is.
    pub conjugate: Conjugate,
    /// Surfaces in propagation order. The stop is the row whose
    /// [`SurfaceRole`] is [`SurfaceRole::Stop`] and the image the row whose
    /// role is [`SurfaceRole::Image`]; a stack without them falls back to the
    /// first apertured row and to the last row.
    pub surfaces: Vec<SeqSurface>,
}

impl SequentialSystem {
    /// An empty system with a vacuum object space and an object at infinity.
    #[must_use]
    pub fn new(object: Arc<dyn Material>, conjugate: Conjugate) -> Self {
        Self { object, conjugate, surfaces: Vec::new() }
    }

    /// An empty system in vacuum, object at infinity.
    #[must_use]
    pub fn vacuum() -> Self {
        Self::new(Arc::new(Vacuum), Conjugate::Infinite)
    }

    /// Appends a surface.
    pub fn push(&mut self, surface: SeqSurface) {
        self.surfaces.push(surface);
    }

    /// Appends a surface and returns the system, for chaining.
    #[must_use]
    pub fn with(mut self, surface: SeqSurface) -> Self {
        self.push(surface);
        self
    }

    /// Appends a flat, refracting plane with the given semi-diameter,
    /// thickness and medium after it (an image plane at the end of a stack when
    /// the thickness is zero).
    ///
    /// # Errors
    /// [`SeqError::Core`] if the plane cannot be built.
    pub fn with_plane(
        self,
        semi_diameter_mm: Option<f64>,
        medium_after: Arc<dyn Material>,
        thickness_mm: f64,
    ) -> Result<Self> {
        let mut surface = Surface::new(
            Arc::new(taffeta_core::Conic::plane()),
            Arc::new(taffeta_core::interaction::PassThrough),
        );
        if let Some(r) = semi_diameter_mm {
            surface = surface.with_aperture(taffeta_core::Aperture::circular(r));
        }
        Ok(self.with(SeqSurface::new(
            surface,
            medium_after,
            thickness_mm,
        )))
    }

    /// Declares surface `index` the aperture stop.
    ///
    /// # Errors
    /// [`SeqError::IndexOutOfRange`] when `index` is not a surface.
    pub fn with_stop(mut self, index: usize) -> Result<Self> {
        let count = self.surfaces.len();
        let surface = self
            .surfaces
            .get_mut(index)
            .ok_or(SeqError::IndexOutOfRange { index, count })?;
        surface.role = SurfaceRole::Stop;
        Ok(self)
    }

    /// Index of the declared stop, if the design names one.
    #[must_use]
    pub fn stop_index(&self) -> Option<usize> {
        self.surfaces.iter().position(|s| s.role == SurfaceRole::Stop)
    }

    /// Index of the declared image surface, if the design names one.
    #[must_use]
    pub fn image_index(&self) -> Option<usize> {
        self.surfaces.iter().position(|s| s.role.is_image())
    }

    /// Appends a flat image plane `distance_mm` after the last surface,
    /// replacing that surface's thickness with the gap to the plane.
    ///
    /// The appended row's [`SurfaceRole`] is [`SurfaceRole::Image`], so a
    /// traced spot, fan or wavefront is read there and a back focal distance
    /// is measured from the last surface *before* it.
    ///
    /// # Errors
    /// [`SeqError::NoSurfaces`] for an empty stack, and
    /// [`SeqError::InvalidSurface`] for a negative or non-finite distance.
    pub fn with_image_plane(mut self, distance_mm: f64, semi_diameter_mm: Option<f64>) -> Result<Self> {
        if self.surfaces.is_empty() {
            return Err(SeqError::NoSurfaces);
        }
        if !(distance_mm.is_finite() && distance_mm >= 0.0) {
            return Err(SeqError::surface(
                self.surfaces.len() - 1,
                format!("image distance must be finite and non-negative, got {distance_mm}"),
            ));
        }
        if let Some(last) = self.surfaces.last_mut() {
            last.thickness_mm = distance_mm;
        }
        let mut system = self.with_plane(semi_diameter_mm, Arc::new(Vacuum), 0.0)?;
        if let Some(last) = system.surfaces.last_mut() {
            last.role = SurfaceRole::Image;
        }
        Ok(system)
    }

    /// Sets the conjugate.
    #[must_use]
    pub fn with_conjugate(mut self, conjugate: Conjugate) -> Self {
        self.conjugate = conjugate;
        self
    }

    /// Number of surfaces.
    #[must_use]
    pub fn len(&self) -> usize {
        self.surfaces.len()
    }

    /// Whether the system has no surfaces.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.surfaces.is_empty()
    }

    /// The declared stop index, or the first surface with an aperture if the
    /// design names none.
    #[must_use]
    pub fn effective_stop(&self) -> Option<usize> {
        self.stop_index()
            .or_else(|| self.surfaces.iter().position(|s| s.semi_diameter_mm().is_some()))
    }

    /// Marks every optical surface except the stop as footprint-solved.
    ///
    /// This is the "size the whole stack" case: the stop keeps its fixed clear
    /// semi-diameter because it is what defines the pupil the solve launches
    /// into, and a dummy or an image plane is not a lens edge. Everything else
    /// is handed to [`SequentialSystem::solve_semi_diameters`], which replaces
    /// the preset's semi-diameters rather than trusting them.
    #[must_use]
    pub fn with_solved_apertures(mut self) -> Self {
        let stop = self.effective_stop();
        for (index, surface) in self.surfaces.iter_mut().enumerate() {
            if Some(index) != stop && surface.role.is_optical() {
                surface.clear_aperture = ClearAperture::Solved;
            }
        }
        self
    }

    /// The clear semi-diameters of the stack in mm, `None` for an unbounded row.
    #[must_use]
    pub fn semi_diameters_mm(&self) -> Vec<Option<f64>> {
        self.surfaces.iter().map(SeqSurface::semi_diameter_mm).collect()
    }

    /// Checks that the stack is a well-formed prescription.
    ///
    /// # Errors
    /// [`SeqError::NoSurfaces`] for an empty stack; [`SeqError::InvalidSurface`]
    /// for a non-finite or negative thickness before the last surface, a break
    /// or frame that cannot be built, or more than one stop or image row.
    pub fn validate(&self) -> Result<()> {
        if self.surfaces.is_empty() {
            return Err(SeqError::NoSurfaces);
        }
        let last = self.surfaces.len() - 1;
        for (i, s) in self.surfaces.iter().enumerate() {
            if i != last && !(s.thickness_mm.is_finite() && s.thickness_mm >= 0.0) {
                return Err(SeqError::surface(
                    i,
                    format!("thickness must be finite and non-negative, got {}", s.thickness_mm),
                ));
            }
            if let Some(b) = &s.break_before {
                // Building the frame both checks finiteness and normalizes the
                // rotation; the result is recomputed during resolution.
                b.to_frame()?;
            }
        }
        // A stop or an image surface is a single position in the stack.
        for role in [SurfaceRole::Stop, SurfaceRole::Image] {
            let mut rows = self.surfaces.iter().enumerate().filter(|(_, s)| s.role == role);
            if rows.next().is_some()
                && let Some((second, _)) = rows.next()
            {
                return Err(SeqError::surface(
                    second,
                    format!("more than one surface is the {}", role.name()),
                ));
            }
        }
        Ok(())
    }

    /// One global frame per surface, the vertex position in mm along the axis.
    ///
    /// # Errors
    /// See [`SequentialSystem::validate`]; also
    /// [`SeqError::Core`] when a break or a translation cannot be built.
    pub fn frames(&self) -> Result<Vec<Frame>> {
        self.validate()?;
        let mut frames = Vec::with_capacity(self.surfaces.len());
        // The axis carried into the next vertex: identity at the first surface,
        // then the previous vertex frame with the thickness applied, folded at a
        // mirror.
        let mut axis = Frame::identity();
        for (i, s) in self.surfaces.iter().enumerate() {
            let mut frame = if i == 0 {
                axis
            } else {
                let previous = &self.surfaces[i - 1];
                axis.then(&Frame::translation(Vec3::new(0.0, 0.0, previous.thickness_mm))?)
            };
            // The axial ray travels along the carried axis, not along the
            // surface's own normal, so the fold has to reflect the carried axis
            // off the vertex normal.
            let incoming = frame.to_global_direction(Vec3::z());
            if let Some(b) = &s.break_before {
                frame = frame.then(&b.to_frame()?);
            }
            frames.push(frame);
            // A mirror folds the axis; a face whose total internal reflection
            // does not (see `taffeta_core::Frame::folded`) must be declared
            // reflective to fold it.
            axis = if s.surface.interaction.is_reflective() {
                let normal = frame.to_global_direction(Vec3::new(0.0, 0.0, -1.0));
                let reflected = taffeta_core::snell::reflect(&incoming, &normal);
                frame.folded(reflected)?
            } else {
                frame
            };
        }
        Ok(frames)
    }

    /// Places every surface by one global frame, ready to trace.
    ///
    /// # Errors
    /// See [`SequentialSystem::frames`].
    pub fn resolve(&self) -> Result<ResolvedSystem> {
        let frames = self.frames()?;
        let mut surfaces = Vec::with_capacity(self.surfaces.len());
        for (i, (s, frame)) in self.surfaces.iter().zip(frames).enumerate() {
            let mut surface = s.surface.clone();
            surface.frame = frame;
            surfaces.push(ResolvedSurface {
                index: i,
                surface,
                role: s.role,
                medium_after: Arc::clone(&s.medium_after),
                thickness_mm: s.thickness_mm,
            });
        }
        Ok(ResolvedSystem {
            object: Arc::clone(&self.object),
            conjugate: self.conjugate,
            surfaces,
            effective_stop: self.effective_stop(),
        })
    }
}

/// One surface with its global placement.
#[derive(Debug, Clone)]
pub struct ResolvedSurface {
    /// Index in the stack.
    pub index: usize,
    /// Physics and placement; `surface.frame` is the resolved global frame.
    pub surface: Surface,
    /// What this row is for in the design.
    pub role: SurfaceRole,
    /// The medium after it.
    pub medium_after: Arc<dyn Material>,
    /// Distance along the axis to the next vertex in mm.
    pub thickness_mm: f64,
}

impl ResolvedSurface {
    /// The global frame of the surface.
    #[must_use]
    pub fn frame(&self) -> &Frame {
        &self.surface.frame
    }

    /// The vertex position in global mm.
    #[must_use]
    pub fn vertex(&self) -> Vec3 {
        self.surface.frame.origin()
    }

    /// The surface's clear semi-diameter in mm.
    #[must_use]
    pub fn semi_diameter_mm(&self) -> Option<f64> {
        self.surface.aperture.as_ref().map(taffeta_core::Aperture::max_radial_extent)
    }

    /// What the surface does to a ray.
    #[must_use]
    pub fn kind(&self) -> taffeta_core::InteractionKind {
        self.surface.interaction.kind()
    }

    /// Whether the primary branch leaves back toward the object side, i.e.
    /// whether the optical axis folded at this surface.
    #[must_use]
    pub fn is_reflective(&self) -> bool {
        self.surface.interaction.is_reflective()
    }

    /// Paraxial power in 1/mm at the wavelength, between the given indices.
    #[must_use]
    pub fn paraxial_power(&self, n_before: f64, n_after: f64, wavelength_nm: f64) -> f64 {
        let n_after = if self.is_reflective() { n_before } else { n_after };
        self.surface.paraxial_power(n_before, n_after, wavelength_nm)
    }
}

/// A prescription with every surface placed in one global frame.
#[derive(Debug, Clone)]
pub struct ResolvedSystem {
    object: Arc<dyn Material>,
    conjugate: Conjugate,
    effective_stop: Option<usize>,
    surfaces: Vec<ResolvedSurface>,
}

impl ResolvedSystem {
    /// The surfaces in propagation order.
    #[must_use]
    pub fn surfaces(&self) -> &[ResolvedSurface] {
        &self.surfaces
    }

    /// Number of surfaces.
    #[must_use]
    pub fn len(&self) -> usize {
        self.surfaces.len()
    }

    /// Whether the system has no surfaces.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.surfaces.is_empty()
    }

    /// The object-space medium.
    #[must_use]
    pub fn object(&self) -> &Arc<dyn Material> {
        &self.object
    }

    /// Where the object is.
    #[must_use]
    pub fn conjugate(&self) -> Conjugate {
        self.conjugate
    }

    /// The declared stop index: the row whose role is [`SurfaceRole::Stop`].
    #[must_use]
    pub fn stop_index(&self) -> Option<usize> {
        self.surfaces.iter().position(|s| s.role == SurfaceRole::Stop)
    }

    /// The stop the engine uses: the declared one, or the first surface with an
    /// aperture.
    #[must_use]
    pub fn effective_stop(&self) -> Option<usize> {
        self.effective_stop
    }

    /// Index of the image surface: the row whose role is
    /// [`SurfaceRole::Image`], or the last row when the design declares none.
    #[must_use]
    pub fn image_index(&self) -> Option<usize> {
        self.surfaces
            .iter()
            .position(|s| s.role.is_image())
            .or_else(|| self.last_index())
    }

    /// The image surface, as [`ResolvedSystem::image_index`] finds it.
    #[must_use]
    pub fn image(&self) -> Option<&ResolvedSurface> {
        self.image_index().and_then(|i| self.surfaces.get(i))
    }

    /// Index of the last optical surface: the last row that acts on the light,
    /// i.e. the last [`SurfaceRole::Normal`] or [`SurfaceRole::Stop`] row.
    ///
    /// This is where a back focal distance is measured from: an image plane or
    /// a dummy at the end of the stack does not move the focal point.
    #[must_use]
    pub fn last_optical_index(&self) -> Option<usize> {
        self.surfaces.iter().rposition(|s| s.role.is_optical())
    }

    /// Index of the last surface, if any.
    #[must_use]
    pub fn last_index(&self) -> Option<usize> {
        self.surfaces.len().checked_sub(1)
    }

    /// Real index in front of surface `i` at the wavelength: the object medium
    /// for surface 0, the previous surface's medium otherwise.
    ///
    /// # Errors
    /// [`SeqError::IndexOutOfRange`] when `i` is not a surface.
    pub fn index_before(&self, i: usize, wavelength_nm: f64) -> Result<f64> {
        let count = self.surfaces.len();
        if i > count {
            return Err(SeqError::IndexOutOfRange { index: i, count });
        }
        let material = match i.checked_sub(1) {
            None => &self.object,
            Some(previous) => &self.surfaces[previous].medium_after,
        };
        Ok(material.n(wavelength_nm))
    }

    /// Real index after surface `i` at the wavelength.
    ///
    /// # Errors
    /// [`SeqError::IndexOutOfRange`] when `i` is not a surface.
    pub fn index_after(&self, i: usize, wavelength_nm: f64) -> Result<f64> {
        let count = self.surfaces.len();
        let s = self.surfaces.get(i).ok_or(SeqError::IndexOutOfRange { index: i, count })?;
        Ok(s.medium_after.n(wavelength_nm))
    }
}
