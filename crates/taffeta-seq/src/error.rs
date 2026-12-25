//! The error type of the sequential engine.

use taffeta_core::Error as CoreError;

/// Something a sequential prescription, trace, solve or analysis cannot do.
///
/// Trace-time outcomes that are physically normal — a vignetted ray, a total
/// internal reflection, a diffracted order that cannot propagate — are **not**
/// errors: they are recorded on the trace result. Only a malformed system, an
/// unresolvable input or a failed solve is.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
#[non_exhaustive]
pub enum SeqError {
    /// A core geometry, frame, ray or material operation failed.
    #[error(transparent)]
    Core(#[from] CoreError),
    /// A gain model or its scenario cannot be used, or the gain diverges.
    #[error(transparent)]
    Gain(#[from] taffeta_gain::GainError),
    /// The system has no surfaces.
    #[error("the sequential system has no surfaces")]
    NoSurfaces,
    /// A surface row or its placement is inconsistent.
    #[error("surface {index}: {reason}")]
    InvalidSurface {
        /// Index of the offending surface.
        index: usize,
        /// What is wrong with it.
        reason: String,
    },
    /// A glass name could not be resolved.
    #[error("glass '{name}' is not in the catalogue{suggestion}", suggestion = suggestion.as_ref().map(|s| format!(" (did you mean '{s}'?)")).unwrap_or_default())]
    UnknownGlass {
        /// The name as given.
        name: String,
        /// Closest catalogue name, when one is near enough.
        suggestion: Option<String>,
    },
    /// A surface index (stop, image, ...) is outside the system.
    #[error("surface index {index} is out of range; the system has {count} surfaces")]
    IndexOutOfRange {
        /// The index as given.
        index: usize,
        /// Number of surfaces in the system.
        count: usize,
    },
    /// The paraxial solve needs an aperture stop but none was declared.
    #[error("no aperture stop is declared; set one with `with_stop` or give a surface an aperture")]
    NoStop,
    /// The aperture stop has no finite clear radius.
    #[error("stop surface {index} has no aperture, so it cannot limit the beam")]
    StopWithoutAperture {
        /// Index of the would-be stop.
        index: usize,
    },
    /// A quantity exists only for a focusing system.
    #[error("the system is afocal: {what} is undefined")]
    Afocal {
        /// The quantity that was asked for.
        what: &'static str,
    },
    /// The field type does not fit the object conjugate.
    #[error(
        "a {field} field cannot be used with a {conjugate} conjugate; use an object height for a \
         finite object and an angle for an object at infinity"
    )]
    FieldConjugateMismatch {
        /// The field type, for the message.
        field: &'static str,
        /// The conjugate, for the message.
        conjugate: &'static str,
    },
    /// Real-ray aiming could not reach the stop surface.
    #[error("ray aiming failed: {0}")]
    Aiming(String),
    /// An analysis was asked for data the system does not produce.
    #[error("analysis input invalid: {0}")]
    Analysis(String),
}

/// Result alias for the sequential engine.
pub type Result<T> = core::result::Result<T, SeqError>;

impl SeqError {
    /// Builds [`SeqError::InvalidSurface`].
    pub(crate) fn surface(index: usize, reason: impl Into<String>) -> Self {
        Self::InvalidSurface {
            index,
            reason: reason.into(),
        }
    }
}
