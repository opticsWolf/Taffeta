//! Taffeta core types shared by every engine.
//!
//! Planned contents:
//! - vector math (re-exported `nalgebra`), rays, coordinate frames with
//!   tilts, decenters and coordinate breaks;
//! - materials (dispersion models, refractiveindex.info data);
//! - the composition traits every surface is built from, after Optiland's
//!   design: `Geometry` (sag, normal, intersection), `Interaction`
//!   (refract / reflect / diffract), `Coating` (R/T per angle, wavelength
//!   and polarization) and `PhaseProfile` (e.g. linear gratings).

pub use nalgebra;
