//! Errors raised by the waveguide engine.

/// Errors raised while building scenes and tracing through them.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// A scene, source or builder parameter is out of range.
    #[error("invalid parameter: {0}")]
    InvalidParameter(String),
    /// Two grids that must agree in shape do not.
    #[error("shape mismatch: {0}")]
    ShapeMismatch(String),
    /// A core geometry, ray, frame or material operation failed.
    #[error(transparent)]
    Core(#[from] taffeta_core::Error),
    /// A gain model or its scenario cannot be used, or the gain diverges.
    #[error(transparent)]
    Gain(#[from] taffeta_gain::GainError),
}

/// Result alias using [`Error`].
pub type Result<T> = core::result::Result<T, Error>;

/// Rejects a value that is not finite or not strictly positive.
pub(crate) fn positive(value: f64, what: &str) -> Result<f64> {
    if value.is_finite() && value > 0.0 {
        Ok(value)
    } else {
        Err(Error::InvalidParameter(format!(
            "{what} must be positive and finite, got {value}"
        )))
    }
}

/// Rejects a value that is not finite or negative.
pub(crate) fn non_negative(value: f64, what: &str) -> Result<f64> {
    if value.is_finite() && value >= 0.0 {
        Ok(value)
    } else {
        Err(Error::InvalidParameter(format!(
            "{what} must be non-negative and finite, got {value}"
        )))
    }
}
