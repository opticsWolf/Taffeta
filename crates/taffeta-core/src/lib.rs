//! Taffeta core types shared by every engine.
//!
//! Units: lengths in mm, wavelengths in nm, angles in radians.
//!
//! Contents so far: rays ([`types`]), the vector laws of reflection,
//! refraction and diffraction ([`snell`]), single-interface Fresnel
//! coefficients ([`fresnel`]), apertures ([`aperture`]), the [`Geometry`]
//! trait with conics ([`geometry`]) and the error type ([`error`]).
//!
//! The [`geometry`] module also holds aspheres, biconics, XY polynomials,
//! Zernikes and Forbes surfaces, with a shared Newton intersection
//! ([`geometry::newton`]); [`frame`] places surfaces with frames and
//! coordinate breaks.
//!
//! A [`Surface`] composes a [`Geometry`], an [`Interaction`] (refractive,
//! reflective, diffractive, thin lens, pass-through, absorbing), an optional
//! [`Coating`] and [`Aperture`], and a [`Frame`], after Optiland's design.
//! Diffractive interactions carry a [`PhaseProfile`] ([`phase`]).
//!
//! Materials ([`material`]) are a [`material::Material`] trait answering a
//! complex index per wavelength, a [`material::MaterialLibrary`] registry and
//! the Fraunhofer [`material::lines`]. The dispersion formulas, tables, air,
//! thermal coefficients and catalog readers live in `taffeta-materials`, which
//! evaluates them through navette and adapts them to the trait.
//!
//! [`polarization`] is the complex-amplitude side of a hit: the s/p basis and
//! its sign convention, [`polarization::JonesVector`] and
//! [`polarization::JonesMatrix`] (with Chipman's diattenuation and retardance),
//! the 3×3 polarization ray-tracing matrix, [`polarization::Stokes`], and
//! [`polarization::branch_prt`] — the operator one [`Branch`] of an
//! [`Interaction`] applies to a field, which is what a polarization tracer
//! chains from surface to surface.
//!
//! [`sampling`] holds Owen-scrambled Sobol low-discrepancy sequences, a
//! unified [`sampling::Sequence`] helper, and stratification-preserving domain
//! maps (concentric disk, rectangle, field cone, wavelength band and tabulated
//! [`sampling::Spectrum`]).

pub use nalgebra;

pub mod aperture;
pub mod coating;
pub mod compensated;
pub mod differential;
pub mod error;
pub mod frame;
pub mod fresnel;
pub mod geometry;
pub mod interaction;
pub mod irradiance;
pub mod material;
pub mod phase;
pub mod polarization;
pub mod sampling;
pub mod snell;
pub mod surface;
pub mod surface_map;
pub mod types;

pub use aperture::Aperture;
pub use coating::{Coating, CoatingSide, Reversed};
pub use differential::{DifferentialKind, Footprint2D, RayDifferential, ReducedDifferential};
pub use error::{Error, Result};
pub use frame::{CoordinateBreak, Frame};
pub use geometry::{Conic, Geometry, SagDelta};
pub use interaction::{Answer, Branch, BranchKind, Coated, Interaction, InteractionKind};
pub use material::{Constant, Environment, Material, MaterialLibrary, ShiftedMaterial, Vacuum};
pub use phase::PhaseProfile;
pub use surface::{Outgoing, Surface, SurfaceHit};
pub use types::{Hit, Ray, Vec2, Vec3};
