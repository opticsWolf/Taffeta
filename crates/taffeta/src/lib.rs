//! Taffeta: system builders for lens, waveguide and combined optical systems.
//!
//! This crate re-exports the engines and adds builders that assemble
//! complex systems quickly: lens and mirror systems, reflective and
//! diffractive waveguides, and lens + waveguide combinations.

pub use taffeta_coatings as coatings;
pub use taffeta_core as core;
pub use taffeta_seq as seq;
pub use taffeta_waveguide as waveguide;
