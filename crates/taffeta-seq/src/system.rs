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
//! # The two spellings of a stack, and negative thicknesses
//!
//! A thickness is a *signed* distance. Two spellings are legal, and which one
//! a stack is written in is decided by whether any of its gaps is negative
//! ([`SequentialSystem::folds_at_mirrors`]):
//!
//! - **Folded** (every gap `>= 0`, the native spelling): a mirror turns the
//!   axis, so the gap after it is positive and runs along the reflected
//!   direction. The light always travels along the local `+z` of every
//!   surface it meets.
//! - **As written** (at least one negative gap): the stack keeps its own axes,
//!   exactly as a Zemax file writes them — breaks compose on the frame carried
//!   from the previous surface and a gap runs along the local `+z` of the
//!   surface it leaves. After a reflection the light runs the other way, so a
//!   return leg is written with negative gaps and the ray arrives *against*
//!   the local `+z` of the surfaces on it
//!   ([`ResolvedSurface::reversed`]).
//!
//! The second spelling is what a double pass needs: a lens, a mirror and the
//! same lens again cannot be written with positive gaps unless the return
//! break that turns the frame back is spelled out, and a file that does spell
//! it out hands the stack its own axes. A negative gap is only physical where
//! the light has already turned around, so it is refused before any mirror:
//! [`SeqError::InvalidSurface`] names the surface that would sit behind its
//! predecessor with the light still travelling forward.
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
    ///
    /// The sign is the spelling of the stack: `>= 0` for every gap is the
    /// folded one, in which a mirror turns the axis and the gap after it runs
    /// onward along the reflected direction; a negative gap is the one a
    /// double-pass file writes for a return leg, where the light travels
    /// backwards along the surface's own local `+z`. A negative gap is
    /// refused before any mirror — the light would have to run backwards out
    /// of the object space — and is measured along the local axis, so the
    /// vertices of a return leg sit in decreasing `z`.
    pub thickness_mm: f64,
    /// Decenter and tilt of this surface inside the frame carried forward from
    /// the previous one (a coordinate break placed *at* the vertex).
    pub break_before: Option<CoordinateBreak>,
    /// A surface-local break and its return: this break moves only this
    /// surface's frame, and the axis carried to the next surface is the
    /// nominal one, restored exactly without a traced dummy surface.
    ///
    /// Unlike [`SeqSurface::break_before`], which composes into the carried
    /// axis and therefore moves every later surface, this is the local
    /// break/return pair a centering tolerance needs. The return adds no
    /// thickness, has no aperture and cannot clip a ray; a zero break is the
    /// identity, bit for bit.
    pub local_break: Option<CoordinateBreak>,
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
            local_break: None,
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

    /// Adds a surface-local break and its return, moving this surface only.
    ///
    /// The carried axis after this row is the nominal one, so later surfaces
    /// do not move. A zero break is the identity.
    #[must_use]
    pub fn with_local_break(mut self, local_break: CoordinateBreak) -> Self {
        self.local_break = (local_break != CoordinateBreak::default()).then_some(local_break);
        self
    }

    /// The surface's clear semi-diameter in mm, when it has an aperture.
    #[must_use]
    pub fn semi_diameter_mm(&self) -> Option<f64> {
        self.surface
            .aperture
            .as_ref()
            .map(taffeta_core::Aperture::max_radial_extent)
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
        Self {
            object,
            conjugate,
            surfaces: Vec::new(),
        }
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
        Ok(self.with(SeqSurface::new(surface, medium_after, thickness_mm)))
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
    /// is measured from the last surface *before* it. The distance is a
    /// magnitude along the direction the light travels, which is right for the
    /// folded spelling; on a return leg, where the stack's own axes run the
    /// other way, write the gap as a negative row of your own instead — a
    /// negative distance is refused.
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

    /// Whether a mirror turns the axis, i.e. whether the stack is written in
    /// the folded spelling.
    ///
    /// A stack whose gaps are all non-negative is folded: `resolve` turns the
    /// axis at every reflective surface, so the gap after a mirror is positive
    /// and the light always runs along the local `+z` of the surface it meets.
    ///
    /// A stack with at least one negative gap is *as written*: it keeps the
    /// axes the rows were placed on — breaks compose on the frame carried from
    /// the previous surface and a gap runs along the leaving surface's local
    /// `+z` — so a return leg travels against local `+z` and its gaps are
    /// negative, which is how Zemax writes a double pass. The two spellings
    /// cannot be mixed: a negative gap decides the orientation of every frame
    /// downstream of the mirror that starts its leg, so folding anywhere in
    /// such a stack would move the surfaces that follow.
    #[must_use]
    pub fn folds_at_mirrors(&self) -> bool {
        let last = self.surfaces.len().saturating_sub(1);
        !self
            .surfaces
            .iter()
            .enumerate()
            .any(|(index, s)| index != last && s.thickness_mm < 0.0)
    }

    /// Checks that the stack is a well-formed prescription.
    ///
    /// # Errors
    /// [`SeqError::NoSurfaces`] for an empty stack; [`SeqError::InvalidSurface`]
    /// for a non-finite thickness, a negative thickness on a gap the light
    /// meets before it has turned around (or a mirror that would pass its light
    /// straight through in a stack written with negative gaps), a break or
    /// frame that cannot be built, or more than one stop or image row.
    pub fn validate(&self) -> Result<()> {
        if self.surfaces.is_empty() {
            return Err(SeqError::NoSurfaces);
        }
        let last = self.surfaces.len() - 1;
        let folds = self.folds_at_mirrors();
        // Whether the light has turned around: an odd number of mirrors so far.
        // A mirror reflects *at* the surface, so its own gap is already on the
        // returning leg — `backwards` is turned before the gap is checked.
        let mut backwards = false;
        for (i, s) in self.surfaces.iter().enumerate() {
            if s.surface.interaction.is_reflective() {
                backwards = !backwards;
            }
            if i != last {
                if !s.thickness_mm.is_finite() {
                    return Err(SeqError::surface(
                        i,
                        format!("thickness must be finite, got {}", s.thickness_mm),
                    ));
                }
                if s.thickness_mm < 0.0 && !backwards {
                    return Err(SeqError::surface(
                        i,
                        format!(
                            "the thickness {} mm is negative, but the light still travels forward \
                             here: a negative gap runs against the local axis, so only a gap the \
                             light meets after a reflection may have one",
                            s.thickness_mm
                        ),
                    ));
                }
                if s.thickness_mm > 0.0 && !folds && s.surface.interaction.is_reflective() {
                    return Err(SeqError::surface(
                        i,
                        format!(
                            "this mirror carries a thickness of {} mm and the stack writes its \
                             return legs with negative gaps, so its light runs backwards: a mirror \
                             cannot pass the beam on to a surface in front of it. Fold the axis \
                             with a positive thickness everywhere, or write the return gap as a \
                             negative one",
                            s.thickness_mm
                        ),
                    ));
                }
            }
            if let Some(b) = &s.break_before {
                // Building the frame both checks finiteness and normalizes the
                // rotation; the result is recomputed during resolution.
                b.to_frame()?;
            }
            if let Some(b) = &s.local_break {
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
        Ok(self.place()?.0)
    }

    /// The frames and, per surface, whether the ray reaches it against the
    /// surface's own local `+z`.
    fn place(&self) -> Result<(Vec<Frame>, Vec<bool>)> {
        self.validate()?;
        let folds = self.folds_at_mirrors();
        let mut frames = Vec::with_capacity(self.surfaces.len());
        let mut reversed = Vec::with_capacity(self.surfaces.len());
        // The axis carried into the next vertex: identity at the first surface,
        // then the previous vertex frame with the (signed) thickness applied,
        // folded at a mirror in the folded spelling.
        let mut axis = Frame::identity();
        let mut backwards = false;
        for (i, s) in self.surfaces.iter().enumerate() {
            let mut nominal = if i == 0 {
                axis
            } else {
                let previous = &self.surfaces[i - 1];
                axis.then(&Frame::translation(Vec3::new(0.0, 0.0, previous.thickness_mm))?)
            };
            // The axial ray travels along the carried axis, not along the
            // surface's own normal, so the fold has to reflect the carried axis
            // off the vertex normal.
            let incoming = nominal.to_global_direction(Vec3::z());
            if let Some(b) = &s.break_before {
                nominal = nominal.then(&b.to_frame()?);
            }
            // A local break moves this surface's frame and nothing else: the
            // nominal frame stays the one carried to the next vertex, which is
            // the return half of the pair, exact by construction.
            let frame = match &s.local_break {
                Some(b) if *b != CoordinateBreak::default() => nominal.then(&b.to_frame()?),
                _ => nominal,
            };
            frames.push(frame);
            // In the as-written spelling the axes are the rows' own, so after a
            // reflection the light runs against them; the folded spelling keeps
            // every frame oriented with its light instead.
            reversed.push(backwards && !folds);
            let reflective = s.surface.interaction.is_reflective();
            if reflective {
                backwards = !backwards;
            }
            // A mirror folds the axis; a face whose total internal reflection
            // does not (see `taffeta_core::Frame::folded`) must be declared
            // reflective to fold it. A local break does not move the axis, so
            // the fold is taken from the nominal orientation.
            axis = if reflective && folds {
                let normal = nominal.to_global_direction(Vec3::new(0.0, 0.0, -1.0));
                let reflected = taffeta_core::snell::reflect(&incoming, &normal);
                nominal.folded(reflected)?
            } else {
                nominal
            };
        }
        Ok((frames, reversed))
    }

    /// Places every surface by one global frame, ready to trace.
    ///
    /// # Errors
    /// See [`SequentialSystem::frames`].
    pub fn resolve(&self) -> Result<ResolvedSystem> {
        let (frames, reversed) = self.place()?;
        let mut surfaces = Vec::with_capacity(self.surfaces.len());
        for (i, ((s, frame), reversed)) in self.surfaces.iter().zip(frames).zip(reversed).enumerate() {
            let mut surface = s.surface.clone();
            surface.frame = frame;
            surfaces.push(ResolvedSurface {
                index: i,
                surface,
                role: s.role,
                medium_after: Arc::clone(&s.medium_after),
                thickness_mm: s.thickness_mm,
                reversed,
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
    /// Whether the ray reaching this surface runs against its local `+z`.
    ///
    /// True on a return leg of a stack written with negative gaps, i.e. after
    /// an odd number of mirrors. The geometry, the aperture and the trace need
    /// nothing from this — `taffeta_core` orients a surface's normal against
    /// the incoming ray either way — but a first-order quantity does: seen from
    /// the other side, a curvature has the opposite sign, so the paraxial power
    /// of a reversed surface is the negative of the descending one
    /// ([`ResolvedSurface::paraxial_power`]).
    pub reversed: bool,
}

impl ResolvedSurface {
    /// `+1` when the ray runs along the surface's own `+z`, `-1` when it runs
    /// against it.
    #[must_use]
    pub fn direction_sign(&self) -> f64 {
        if self.reversed { -1.0 } else { 1.0 }
    }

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
        self.surface
            .aperture
            .as_ref()
            .map(taffeta_core::Aperture::max_radial_extent)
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
    ///
    /// A surface the light reaches from its own `+z` side has the power its
    /// interaction reports. One reached against it — a return leg — has the
    /// opposite power, because the same sag bends the other way when the beam
    /// runs backwards: `φ = sgn(local z · ray) · φ_surface`, which flips a
    /// refracting face and a mirror alike. That is the sign
    /// [`crate::paraxial::ParaxialSystem`] traces with, and it is what makes a
    /// double pass equal its unfolded equivalent.
    #[must_use]
    pub fn paraxial_power(&self, n_before: f64, n_after: f64, wavelength_nm: f64) -> f64 {
        let n_after = if self.is_reflective() { n_before } else { n_after };
        self.direction_sign() * self.surface.paraxial_power(n_before, n_after, wavelength_nm)
    }

    /// Paraxial powers in 1/mm along the local `x` and `y` meridians at the
    /// wavelength, between the given indices.
    ///
    /// The per‑meridian form of [`ResolvedSurface::paraxial_power`], with the
    /// same return‑leg sign on both meridians. Equal for a rotationally
    /// symmetric surface; apart for a cylinder, biconic or toroid.
    #[must_use]
    pub fn paraxial_powers(&self, n_before: f64, n_after: f64, wavelength_nm: f64) -> (f64, f64) {
        let n_after = if self.is_reflective() { n_before } else { n_after };
        let (power_x, power_y) = self.surface.paraxial_powers(n_before, n_after, wavelength_nm);
        let sign = self.direction_sign();
        (sign * power_x, sign * power_y)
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
        let s = self
            .surfaces
            .get(i)
            .ok_or(SeqError::IndexOutOfRange { index: i, count })?;
        Ok(s.medium_after.n(wavelength_nm))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use taffeta_core::interaction::{PassThrough, Reflective, Refractive};

    type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

    /// A flat row of the given physics, medium after it and gap.
    fn plane(
        interaction: Arc<dyn taffeta_core::Interaction>,
        medium: Arc<dyn Material>,
        thickness_mm: f64,
    ) -> SeqSurface {
        SeqSurface::new(
            Surface::new(Arc::new(taffeta_core::Conic::plane()), interaction),
            medium,
            thickness_mm,
        )
    }

    /// A tilt about x, `deg` degrees, as a coordinate break at the vertex.
    fn tilt_x(deg: f64) -> CoordinateBreak {
        CoordinateBreak::new(Vec3::zeros(), Vec3::new(deg, 0.0, 0.0))
    }

    /// The 45° fold, the 45° return break and a −20 mm gap: the shape
    /// `one_mirror_up_45deg.zmx` has, written out by hand.
    ///
    /// The mirror sits at z = 40 with its frame turned 45°; the return break is
    /// the second 45° turn, so the return leg's axis is −y and its −20 mm gap
    /// puts the image 20 mm up the folded beam, at (0, 20, 40).
    fn one_mirror_return_path() -> Result<SequentialSystem> {
        let air: Arc<dyn Material> = Arc::new(Vacuum);
        let mut system = SequentialSystem::vacuum();
        system.push(plane(Arc::new(Refractive::default()), Arc::clone(&air), 10.0));
        system.push(plane(Arc::new(Refractive::default()), Arc::clone(&air), 30.0).with_role(SurfaceRole::Stop));
        system.push(plane(Arc::new(Reflective::default()), Arc::clone(&air), 0.0).with_break(tilt_x(45.0)));
        system.push(
            plane(Arc::new(PassThrough), Arc::clone(&air), -20.0)
                .with_break(tilt_x(45.0))
                .with_role(SurfaceRole::Dummy),
        );
        system.push(plane(Arc::new(PassThrough), air, 0.0).with_role(SurfaceRole::Image));
        Ok(system)
    }

    #[track_caller]
    fn assert_at(got: Vec3, want: Vec3, what: &str) {
        let delta = (got - want).norm();
        assert!(delta <= 1e-12, "{what}: got {got:?}, want {want:?}, |Δ| = {delta:e}");
    }

    #[test]
    fn a_negative_gap_places_the_vertex_along_the_local_axis() -> TestResult {
        let system = one_mirror_return_path()?;
        // The stack writes a return gap, so it keeps its own axes.
        assert!(!system.folds_at_mirrors());
        let resolved = system.resolve()?;
        let vertices: Vec<Vec3> = resolved.surfaces().iter().map(ResolvedSurface::vertex).collect();
        assert_at(vertices[0], Vec3::new(0.0, 0.0, 0.0), "the first vertex");
        assert_at(vertices[1], Vec3::new(0.0, 0.0, 10.0), "the stop");
        assert_at(vertices[2], Vec3::new(0.0, 0.0, 40.0), "the mirror");
        assert_at(vertices[3], Vec3::new(0.0, 0.0, 40.0), "the return break");
        // 90° about x leaves the return leg's local +z at −y, so the −20 mm gap
        // runs 20 mm along +y: the cumulative z along the local axis, read back
        // through the frame.
        assert_at(vertices[4], Vec3::new(0.0, 20.0, 40.0), "the image");
        assert_at(
            resolved.surfaces()[4].frame().axis(),
            Vec3::new(0.0, -1.0, 0.0),
            "the return leg runs against local +z",
        );
        assert!(resolved.surfaces()[4].reversed, "the image is on a return leg");
        assert!(!resolved.surfaces()[2].reversed, "the mirror is not");
        assert_eq!(resolved.surfaces()[4].direction_sign(), -1.0);
        Ok(())
    }

    #[test]
    fn the_folded_spelling_still_turns_the_axis() -> TestResult {
        // The same 45° mirror with a positive gap: no return break, the axis
        // folds and the image sits 20 mm along the reflected beam. This is
        // `fold_mirror_90deg.zmx`, and it must keep its numbers.
        let air: Arc<dyn Material> = Arc::new(Vacuum);
        let mut system = SequentialSystem::vacuum();
        system.push(plane(Arc::new(Reflective::default()), Arc::clone(&air), 20.0).with_break(tilt_x(45.0)));
        system.push(plane(Arc::new(PassThrough), air, 0.0).with_role(SurfaceRole::Image));
        assert!(system.folds_at_mirrors());
        let resolved = system.resolve()?;
        assert_at(
            resolved.surfaces()[1].vertex(),
            Vec3::new(0.0, 20.0, 0.0),
            "the folded image",
        );
        assert!(resolved.surfaces().iter().all(|s| !s.reversed), "no return leg");
        Ok(())
    }

    #[test]
    fn a_negative_gap_before_any_mirror_is_refused() {
        let air: Arc<dyn Material> = Arc::new(Vacuum);
        let mut system = SequentialSystem::vacuum();
        system.push(plane(Arc::new(Refractive::default()), Arc::clone(&air), -1.0));
        system.push(plane(Arc::new(PassThrough), air, 0.0));
        match system.validate() {
            Err(SeqError::InvalidSurface { index: 0, reason }) => {
                assert!(reason.contains("negative"), "{reason}");
                assert!(reason.contains("after a reflection"), "{reason}");
            }
            other => panic!("expected a refusal at surface 0, got {other:?}"),
        }
        // The same stack with the light already turned around is legal.
        let air: Arc<dyn Material> = Arc::new(Vacuum);
        let mut system = SequentialSystem::vacuum();
        system.push(plane(Arc::new(Reflective::default()), Arc::clone(&air), 0.0));
        system.push(plane(Arc::new(Refractive::default()), Arc::clone(&air), -1.0));
        system.push(plane(Arc::new(PassThrough), air, 0.0));
        assert!(system.validate().is_ok(), "a return gap after a mirror is legal");
    }

    #[test]
    fn a_mirror_cannot_carry_a_forward_gap_in_a_return_path_stack() {
        // A stack with a negative gap keeps its own axes, so a mirror's own
        // positive gap would run the light straight through the back of it.
        let air: Arc<dyn Material> = Arc::new(Vacuum);
        let mut system = SequentialSystem::vacuum();
        system.push(plane(Arc::new(Reflective::default()), Arc::clone(&air), 20.0));
        system.push(plane(Arc::new(Refractive::default()), Arc::clone(&air), -5.0));
        system.push(plane(Arc::new(PassThrough), air, 0.0));
        match system.validate() {
            Err(SeqError::InvalidSurface { index: 0, reason }) => {
                assert!(
                    reason.contains("returns legs") || reason.contains("return legs"),
                    "{reason}"
                );
            }
            other => panic!("expected a refusal at surface 0, got {other:?}"),
        }
    }

    #[test]
    fn a_reversed_surface_reports_the_opposite_paraxial_power() -> TestResult {
        // The same convex face, met from its own +z side and from behind: the
        // sag bends the other way, so the power flips.
        let air: Arc<dyn Material> = Arc::new(Vacuum);
        let sphere = SeqSurface::new(
            Surface::new(
                Arc::new(taffeta_core::Conic::sphere(50.0)?),
                Arc::new(Refractive::default()),
            ),
            Arc::clone(&air),
            0.0,
        );
        let mut forward = SequentialSystem::vacuum();
        forward.push(sphere.clone());
        forward.push(plane(Arc::new(PassThrough), Arc::clone(&air), 0.0));
        let mut backwards = SequentialSystem::vacuum();
        backwards.push(plane(Arc::new(Reflective::default()), Arc::clone(&air), 0.0));
        // The return leg's gap is the negative one, so this stack keeps its axes
        // and the face is met from behind.
        let mut returning_sphere = sphere.clone();
        returning_sphere.thickness_mm = -1.0;
        backwards.push(returning_sphere);
        backwards.push(plane(Arc::new(PassThrough), air, 0.0));
        let forward = forward.resolve()?;
        let backwards = backwards.resolve()?;
        let descending = forward.surfaces()[0].paraxial_power(1.0, 1.5, 587.5618);
        let returning = backwards.surfaces()[1].paraxial_power(1.0, 1.5, 587.5618);
        // (1.5 − 1)·(1/50) = 0.01 descending, and the negative of it returning.
        assert!((descending - 0.01).abs() < 1e-15, "{descending}");
        assert!((returning + descending).abs() < 1e-15, "{returning}");
        Ok(())
    }
}
