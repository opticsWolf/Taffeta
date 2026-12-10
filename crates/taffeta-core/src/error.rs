// Adapted from OpticsLab @ c17e08a, crates/optics-core/src/error.rs (MIT OR Apache-2.0).
//! Error type shared by the Taffeta engines.
//!
//! Changes from OpticsLab: total internal reflection is not an error (it is a
//! normal outcome of an interaction), and the parse/IO/serialization variants
//! live with the file-format crate instead of the core.

/// Errors raised by core geometry, ray and material operations.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// A computation hit a singularity or a non-finite value.
    #[error("numerical singularity: {0}")]
    NumericalSingularity(String),
    /// A surface was constructed with inconsistent parameters.
    #[error("invalid surface: {0}")]
    InvalidSurface(String),
    /// A function argument is out of range.
    #[error("invalid parameter: {0}")]
    InvalidParameter(String),
    /// The ray does not intersect the surface.
    #[error("ray missed surface: {0}")]
    RayMissedSurface(String),
    /// A point lies outside the domain where the surface is defined
    /// (beyond the turning point of a conic, for example).
    #[error("point lies outside the surface's domain of definition")]
    GeometryOutsideAperture,
    /// The ray hit the surface outside its clear aperture.
    #[error("ray vignetted at surface {surface_index}: r = {r} mm > {max_r} mm")]
    RayVignetted {
        /// Index of the surface in its system.
        surface_index: usize,
        /// Radial height of the hit in mm.
        r: f64,
        /// Clear semi-aperture in mm.
        max_r: f64,
    },
    /// A material name could not be resolved.
    #[error("material not found: {0}")]
    MaterialNotFound(String),
}

/// Result alias using [`Error`].
pub type Result<T> = core::result::Result<T, Error>;
