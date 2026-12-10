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
//! Planned: materials, and the remaining composition traits after Optiland's
//! design: `Interaction`, `Coating` and `PhaseProfile`.

pub use nalgebra;

pub mod aperture;
pub mod error;
pub mod frame;
pub mod fresnel;
pub mod geometry;
pub mod snell;
pub mod types;

pub use aperture::Aperture;
pub use error::{Error, Result};
pub use frame::{CoordinateBreak, Frame};
pub use geometry::{Conic, Geometry};
pub use types::{Hit, Ray, Vec2, Vec3};
