//! The parts that put light *into* a waveguide, as parts of their own.
//!
//! A slab guides by total internal reflection, which means the angle the design
//! wants inside the plate is steeper than the ambient medium can deliver: air
//! carries `n sin θ ≤ 1`, and a reflective waveguide runs at `n sin θ ≈ 1.4`.
//! Something has to lift the launch past that, and for the reflective family it
//! is a prism of a higher index on the outside of one end face.
//!
//! # A part, not a builder option
//!
//! The prism's business is one shared refractive interface, prism on one side
//! and plate on the other, standing in the end face of the plate. That is a
//! property of the *part*: it knows which edge it goes on, what it is made of,
//! and where the beam is meant to go once inside. It is not a property of the
//! slab, which has four edges and no opinion about which of them carries the
//! light in. So a coupler is a value the caller builds
//! ([`IncouplingPrism::at_face`]) and hands to
//! [`FacetArray::attach`](crate::FacetArray::attach), which puts its face on that
//! edge and derives the launch directions with [`IncouplingPrism::launch`]. The
//! obstruction this replaces was a `CouplingFace` field inside
//! [`FacetArrayBuilder`](crate::FacetArrayBuilder): a second coupler would have
//! been a second branch in the slab builder, and nothing about a slab wanted to
//! know how a prism is cut.
//!
//! ```
//! use std::sync::Arc;
//!
//! use taffeta_core::material::Constant;
//! use taffeta_waveguide::{Edge, FacetArrayBuilder, GuidedBeam, IncouplingPrism};
//!
//! let plate = Arc::new(Constant::real("plate", 1.75));
//! let air = Arc::new(Constant::real("air", 1.0));
//! let mut array = FacetArrayBuilder::new(plate, air, 2.0)?.build()?;
//! let id = array.attach(IncouplingPrism::at_face(
//!     Edge::MinusX,
//!     Arc::new(Constant::real("prism", 1.70)),
//!     GuidedBeam::Momentum(1.40),
//!     0.0,
//!     532.0,
//! ))?;
//! assert_eq!(array.coupler, Some(id));
//! // The prism leans the launch over the ambient critical angle.
//! let input = array.input_direction.expect("a coupled array knows its launch");
//! assert!(input.x > 0.0 && input.z > 0.0);
//! # Ok::<(), taffeta_waveguide::Error>(())
//! ```
//!
//! # One interface, not two
//!
//! [`FacetArray::attach`](crate::FacetArray::attach) **replaces** the surface
//! that closes the edge it names: the wall the rim built there, or nothing at all
//! on an edge opened with [`EdgeWalls::open_edge`](crate::EdgeWalls::open_edge). It
//! does not add a face beside it. Two surfaces in the same plane a nanometre
//! apart is the kind of scene that answers with a double hit or a gap depending
//! on which side a ray grazes, and the interface is one physical surface: prism
//! on one side, plate on the other. Its local `+z` is the edge's outward normal,
//! so the surface's **front** — the local `−z` side a `Coating` means — is the
//! plate's inside and its back is the prism, which is the order the face carries
//! its two media in.
//!
//! # The direction the launch rays have
//!
//! The guided beam is the design's, not the prism's: it is quoted as an in-plane
//! momentum `n sin θ` ([`GuidedBeam::Momentum`]) or as an angle from the plate
//! normal ([`GuidedBeam::Angle`]), and [`IncouplingPrism::launch`] turns it into
//! the direction a launch ray must have inside the prism by refracting it
//! through the interface at the design wavelength. Both forms give the same
//! guided direction for the same beam, and the launch is what an eye-side bundle
//! is aimed along.
//!
//! A launch ray aimed along that direction arrives on the interface's **back**
//! (it comes from the prism) and the tracer refracts it into the plate there,
//! which is the same map [`IncouplingPrism::launch`] inverted, so the ray inside
//! the plate is the design's guided beam. §6 of `docs/coating-side-report.md` has
//! the measurement, and the numbers that moved when the two media were put the
//! right way round.

use std::sync::Arc;

use taffeta_core::geometry::Conic;
use taffeta_core::interaction::Refractive;
use taffeta_core::{Aperture, Frame, Material, Surface, Vec3};

use crate::error::{Error, Result};
use crate::plate::{Edge, FACET_EDGE_MARGIN_MM, Outline};
use crate::scene::SceneSurface;

/// The guided beam a coupler is designed for, in whichever form the design
/// quotes it.
///
/// The two are the same family: an in-plane momentum `n sin θ` and an angle from
/// the plate normal `θ` differ by the plate's index. The momentum is the shape
/// the waveguide literature uses, because the guided loop's period along the
/// plate is `λ / (n sin θ)` and does not move with the index; the angle is what
/// a drawing quotes and what
/// [`FacetArray::guided_angle_rad`](crate::FacetArray::guided_angle_rad)
/// reports.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum GuidedBeam {
    /// The guided beam's in-plane momentum `n sin θ` inside the plate,
    /// dimensionless and index-free.
    Momentum(f64),
    /// The guided beam's angle from the plate normal inside the plate, radians.
    Angle(f64),
}

impl GuidedBeam {
    /// The sine of the guided angle inside a plate of `plate_index`: the in-plane
    /// part of the guided direction, which is all the launch is built from.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the momentum does not fit the plate, or
    /// if the angle is not between the plate normal and the plate's face.
    pub fn sine(&self, plate_index: f64) -> Result<f64> {
        match *self {
            Self::Momentum(momentum) => {
                if !(0.0..1.0).contains(&(momentum / plate_index)) {
                    return Err(Error::InvalidParameter(format!(
                        "a guided momentum of {momentum} does not fit a plate of index {plate_index}"
                    )));
                }
                Ok(momentum / plate_index)
            }
            Self::Angle(angle) => {
                if !(0.0..core::f64::consts::FRAC_PI_2).contains(&angle) {
                    return Err(Error::InvalidParameter(format!(
                        "a guided angle of {angle} rad does not lie between the plate normal and its face"
                    )));
                }
                Ok(angle.sin())
            }
        }
    }

    /// The momentum this beam carries inside a plate of `plate_index`,
    /// `n sin θ`.
    ///
    /// # Errors
    /// As [`GuidedBeam::sine`].
    pub fn momentum(&self, plate_index: f64) -> Result<f64> {
        match *self {
            // The momentum is what the caller quoted, so it comes back as it
            // went in, after the fit check, and not as `(m / n) * n`.
            Self::Momentum(momentum) => {
                self.sine(plate_index)?;
                Ok(momentum)
            }
            Self::Angle(_) => Ok(plate_index * self.sine(plate_index)?),
        }
    }
}

/// The two directions a coupled waveguide is launched along.
///
/// [`Launch::input`] is inside the prism, where a source outside the part is
/// aimed, and [`Launch::guided`] is where that ray ends up inside the plate.
/// Both are unit and in the plate's frame.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Launch {
    /// The launch direction inside the prism: a ray along this meets the
    /// interface and refracts to [`Launch::guided`].
    pub input: Vec3,
    /// The guided beam's design direction inside the plate.
    pub guided: Vec3,
}

/// A prism on the outside of one end face of a plate: the in-coupler of a
/// reflective waveguide.
///
/// It is a medium of its own, which is what lets the guided beam exceed the
/// ambient critical angle. The one surface it contributes is the *shared*
/// refractive interface between prism and plate, standing in the end face and
/// spanning the plate's thickness: plate on the interface's front (the plate's
/// inside, since the face's local `+z` points out of it), prism on its back. The
/// prism's own entrance face is a flat window and is not modelled, because the
/// launch rays are quoted inside the prism ([`Launch::input`]).
///
/// A face that is not square-cut is a **wedge**: [`IncouplingPrism::tilt_deg`]
/// leans the interface's normal up out of the plate's mid-plane by that angle,
/// so the launch ray inside the prism makes a different angle with the face than
/// the guided ray does, which is how a part with a low-index prism still reaches
/// a high guided momentum. The face grows as it leans so that it goes on
/// spanning the thickness ([`FACET_EDGE_MARGIN_MM`] past it, so a grazing ray
/// cannot slip by).
#[derive(Debug, Clone)]
pub struct IncouplingPrism {
    /// The edge of the plate the prism sits on.
    edge: Edge,
    /// The prism's material, on the outside of that edge.
    prism: Arc<dyn Material>,
    /// The guided beam the launch is derived for.
    guided: GuidedBeam,
    /// Wedge tilt of the interface about the plate's mid-plane, degrees: 0 is a
    /// square-cut end, a positive tilt leans the face's normal up, towards the
    /// plate's top face.
    tilt_deg: f64,
    /// Design wavelength, nm: the index the launch direction is derived at.
    wavelength_nm: f64,
}

impl IncouplingPrism {
    /// A prism on `edge`, guiding the beam quoted by `guided`, with the
    /// interface tilted `tilt_deg` and the indices taken at `wavelength_nm`.
    ///
    /// Nothing is checked here: the prism is a description, and the two things
    /// that can be wrong with it — a momentum that does not fit the plate, a
    /// prism that cannot carry the refracted beam — are refused by
    /// [`FacetArray::attach`](crate::FacetArray::attach) (through
    /// [`IncouplingPrism::launch`]) with the message naming which of the two it
    /// was.
    #[must_use]
    pub fn at_face(
        edge: Edge,
        prism: Arc<dyn Material>,
        guided: GuidedBeam,
        tilt_deg: f64,
        wavelength_nm: f64,
    ) -> Self {
        Self {
            edge,
            prism,
            guided,
            tilt_deg,
            wavelength_nm,
        }
    }

    /// The edge of the plate the prism sits on.
    #[must_use]
    pub const fn edge(&self) -> Edge {
        self.edge
    }

    /// The prism's material.
    #[must_use]
    pub fn prism(&self) -> &Arc<dyn Material> {
        &self.prism
    }

    /// The guided beam the launch is derived for.
    #[must_use]
    pub const fn guided(&self) -> GuidedBeam {
        self.guided
    }

    /// Wedge tilt of the interface, degrees.
    #[must_use]
    pub const fn tilt_deg(&self) -> f64 {
        self.tilt_deg
    }

    /// The design wavelength, nm.
    #[must_use]
    pub const fn wavelength_nm(&self) -> f64 {
        self.wavelength_nm
    }

    /// The interface's outward normal in the plate's frame: the edge's own
    /// normal, leaned `tilt_deg` up out of the mid-plane.
    ///
    /// At zero tilt this is [`Edge::outward`], which is what makes a square-cut
    /// end face the plane of the end face itself.
    #[must_use]
    pub fn outward(&self) -> Vec3 {
        let tilt = self.tilt_deg.to_radians();
        self.edge.outward() * tilt.cos() + Vec3::z() * tilt.sin()
    }

    /// The launch directions for a plate of `plate_index`: the guided beam
    /// inside the plate, and the ray inside the prism that refracts to it.
    ///
    /// This is a pure function of the part and one index. It does not look at a
    /// scene and does not need one, so a caller can ask a design where it points
    /// before building anything.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the guided momentum does not fit the
    /// plate, the wedge does not form an outward end face, the guided direction
    /// does not enter the plate, or the prism cannot carry the refracted beam.
    pub fn launch(&self, plate_index: f64) -> Result<Launch> {
        let sine = self.guided.sine(plate_index)?;
        let cosine = (1.0 - sine * sine).sqrt();
        // Into the plate from the edge, and up the thickness: the guided beam
        // travels along the plate, so its in-plane part is the edge's inward
        // normal and its other part is the plate normal.
        let into = -self.edge.outward();
        let guided = into * sine + Vec3::z() * cosine;
        let n_prism = self.prism.nk(self.wavelength_nm).re;
        if self.tilt_deg.abs() >= 90.0 || !self.tilt_deg.is_finite() {
            return Err(Error::InvalidParameter(
                "the coupling face tilt must be between -90 and 90 degrees".into(),
            ));
        }
        let outward = self.outward();
        if guided.dot(&outward) >= -f64::EPSILON {
            return Err(Error::InvalidParameter(
                "the guided beam must cross the coupling face into the plate".into(),
            ));
        }
        let input = taffeta_core::snell::refract(&guided, &outward, plate_index, n_prism).ok_or_else(|| {
            Error::InvalidParameter(format!(
                "a prism of index {n_prism} cannot carry the beam the plate's {plate_index} refracts"
            ))
        })?;
        if input.dot(&outward) >= -f64::EPSILON {
            return Err(Error::InvalidParameter(
                "the launch beam must cross the coupling face from the prism".into(),
            ));
        }
        Ok(Launch { input, guided })
    }

    /// The shared prism|plate interface as a scene surface.
    ///
    /// The face stands in the plate's end face, centred on the mid-plane,
    /// spanning the thickness along its local x and the edge's length along its
    /// local y. Its local `+z` is [`IncouplingPrism::outward`], the edge's normal
    /// leaned by the wedge — out of the plate — so the local `−z` side is the
    /// plate's inside: that is the face's **front**, the side a
    /// [`Coating`](taffeta_core::Coating) means and the side
    /// [`Hit::front_face`](taffeta_core::Hit::front_face) is true for. The two
    /// media are therefore listed `(plate, prism)`: plate on the front, prism on
    /// the back. A launch ray arriving from inside the prism arrives on the
    /// face's **back**, and the tracer refracts it `plate → prism` reversed,
    /// which is the map [`IncouplingPrism::launch`] inverted, so a ray aimed
    /// along [`Launch::input`] comes out along [`Launch::guided`].
    ///
    /// This is the one place the sides matter and the one place they can be
    /// wrong: with the two media swapped the interface takes a launch ray for one
    /// arriving from the plate and a 1.40 design momentum reaches the plate as
    /// 1.35 (see `docs/coating-side-report.md` §6).
    ///
    /// # Errors
    /// Propagates frame construction errors.
    pub(crate) fn surface(&self, view: &PlateView<'_>) -> Result<SceneSurface> {
        let outline = view.outline;
        let tilt = self.tilt_deg.to_radians();
        let half_thickness = outline.thickness_mm / 2.0;
        let (origin, lateral) = match self.edge {
            Edge::MinusX => (
                Vec3::new(-outline.half_width_mm, 0.0, half_thickness),
                outline.half_height_mm,
            ),
            Edge::PlusX => (
                Vec3::new(outline.half_width_mm, 0.0, half_thickness),
                outline.half_height_mm,
            ),
            Edge::MinusY => (
                Vec3::new(0.0, -outline.half_height_mm, half_thickness),
                outline.half_width_mm,
            ),
            Edge::PlusY => (
                Vec3::new(0.0, outline.half_height_mm, half_thickness),
                outline.half_width_mm,
            ),
        };
        // A face leaning by the wedge has to reach past the thickness by `1/cos`
        // to go on spanning it corner to corner.
        let half_span = half_thickness / tilt.cos() + FACET_EDGE_MARGIN_MM;
        let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
            .with_frame(Frame::looking_along(origin, self.outward())?)
            .with_aperture(Aperture::rectangular(half_span, lateral));
        Ok(
            // Plate on the front (local `−z`, the plate's inside), prism on the
            // back: the face's local `+z` is the outward normal, so that is the
            // geometry the part is, and it is what makes a launch ray arrive on
            // the back and refract to the guided beam.
            SceneSurface::new(surface, view.plate_material.clone(), self.prism.clone())
                .named(format!("{}.coupler", view.name)),
        )
    }
}

/// What a coupler needs from the plate it is being attached to: the rectangle the
/// plate occupies, its material, and the name its surfaces carry.
#[derive(Debug, Clone, Copy)]
pub(crate) struct PlateView<'a> {
    /// The rectangle the plate occupies.
    pub(crate) outline: Outline,
    /// Material between the plate's faces.
    pub(crate) plate_material: &'a Arc<dyn Material>,
    /// Name prefix the plate's surfaces carry.
    pub(crate) name: &'a str,
}

/// A part that attaches to an edge of a plate and takes the light in.
///
/// One variant today, deliberately: the reflective family's prism is the only
/// in-coupler the engine paints as an object of its own, because a grating
/// in-coupler is a footprint on a face
/// ([`GratingSpec`](crate::GratingSpec)) rather than a part. The enum is what
/// leaves room for the next one — a grating coupler as a part, an index-matched
/// wedge, a butt-coupled fibre — without every caller changing shape:
/// [`FacetArray::attach`](crate::FacetArray::attach) takes anything that converts
/// into a `Coupler`.
///
/// A coupler answers three questions about itself, which is what attaching
/// needs: which edge it takes over ([`Coupler::edge`]), at what wavelength its
/// indices are read ([`Coupler::wavelength_nm`]), and what surface it puts there
/// (`Coupler::surface`, crate-internal). The launch it implies is
/// [`Coupler::launch`].
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum Coupler {
    /// A prism on one end face.
    Prism(IncouplingPrism),
}

impl Coupler {
    /// The edge of the plate this part takes over.
    #[must_use]
    pub const fn edge(&self) -> Edge {
        match self {
            Self::Prism(prism) => prism.edge(),
        }
    }

    /// The wavelength its indices are read at, nm.
    #[must_use]
    pub const fn wavelength_nm(&self) -> f64 {
        match self {
            Self::Prism(prism) => prism.wavelength_nm(),
        }
    }

    /// The launch directions for a plate of `plate_index`; see
    /// [`IncouplingPrism::launch`].
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the part cannot couple the beam it was
    /// asked for; see [`IncouplingPrism::launch`].
    pub fn launch(&self, plate_index: f64) -> Result<Launch> {
        match self {
            Self::Prism(prism) => prism.launch(plate_index),
        }
    }

    /// The surface this part contributes to the scene.
    ///
    /// # Errors
    /// Propagates frame construction errors.
    pub(crate) fn surface(&self, view: &PlateView<'_>) -> Result<SceneSurface> {
        match self {
            Self::Prism(prism) => prism.surface(view),
        }
    }
}

impl From<IncouplingPrism> for Coupler {
    fn from(prism: IncouplingPrism) -> Self {
        Self::Prism(prism)
    }
}

impl From<&IncouplingPrism> for Coupler {
    fn from(prism: &IncouplingPrism) -> Self {
        Self::Prism(prism.clone())
    }
}
