//! Writes Taffeta systems for viewing and for mechanical work.
//!
//! The analytic surfaces stay the source of truth for tracing. What this crate
//! writes is a picture or a mesh of them, never an input to a trace.

pub mod curve;
pub mod dxf;
pub mod error;
pub mod gltf;
pub mod layout;
pub mod mesh;
pub mod model;
pub mod rays;
pub mod refine;
pub mod render;
pub mod scene;
pub mod stl;
pub mod svg;

pub use error::{Error, Result};
pub use model::Model;
