//! Errors raised by the gain models.

/// Something a gain model cannot do.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
#[non_exhaustive]
pub enum GainError {
    /// A model, shape, table or scenario parameter is out of range.
    #[error("invalid gain parameter: {0}")]
    InvalidParameter(String),
    /// The model cannot be used where it was asked for.
    #[error("unsupported gain: {0}")]
    Unsupported(String),
    /// A scenario or an element was asked for under a name that is not there.
    #[error("no {what} is named '{name}'; there are: {known}")]
    Unknown {
        /// What was looked up, for the message.
        what: &'static str,
        /// The name as given.
        name: String,
        /// The names that exist.
        known: String,
    },
    /// Light keeps growing on a closed path, or was still growing where the
    /// trace had to stop. There is no finite answer to report.
    #[error("the gain does not converge: {0}")]
    Diverges(String),
    /// The work limit stopped a trace with amplified light still waiting, so its
    /// sum would miss an unknown amount.
    #[error("the trace with gain is not finished: {0}")]
    Unfinished(String),
    /// A core frame or vector operation failed.
    #[error(transparent)]
    Core(#[from] taffeta_core::Error),
}

/// Result alias using [`GainError`].
pub type Result<T> = core::result::Result<T, GainError>;

/// Rejects a value that is not finite or not strictly positive.
pub(crate) fn positive(value: f64, what: &str) -> Result<f64> {
    if value.is_finite() && value > 0.0 {
        Ok(value)
    } else {
        Err(GainError::InvalidParameter(format!(
            "{what} must be positive and finite, got {value}"
        )))
    }
}
