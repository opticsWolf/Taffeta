//! Writes Taffeta systems for viewing and for mechanical work.
//!
//! The analytic surfaces stay the source of truth for tracing. What this crate
//! writes is a picture or a mesh of them, never an input to a trace.

pub mod error;
pub mod gltf;
pub mod mesh;
pub mod model;
pub mod rays;
pub mod refine;
pub mod scene;

pub use error::{Error, Result};
pub use model::Model;
