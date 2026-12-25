//! The exception hierarchy: one class per Rust error enum.
//!
//! The rule is mechanical, so a Python caller can catch by engine and never has
//! to parse a message:
//!
//! ```text
//! Exception
//! └── TaffetaError            taffeta::Error            (the umbrella crate)
//!     ├── CoreError           taffeta::core::Error
//!     ├── SeqError            taffeta::seq::SeqError
//!     ├── WaveguideError      taffeta::waveguide::Error
//!     ├── CoatingError        taffeta::coatings::CoatingError
//!     ├── FormatError         taffeta::io::FormatParseError, DecodeError
//!     ├── GainError           taffeta::gain::GainError
//!     └── MaterialsError      taffeta::materials::Error, TableError
//! ```
//!
//! The message is the Rust `Display` text, unchanged: those messages name the
//! surface, line or path that failed, and reformatting them would lose the only
//! thing they are good for.

use pyo3::create_exception;
use pyo3::exceptions::{PyException, PyValueError};
use pyo3::prelude::*;

create_exception!(
    taffeta,
    TaffetaError,
    PyException,
    "A Taffeta build, import or trace step failed."
);
create_exception!(
    taffeta,
    CoreError,
    TaffetaError,
    "A geometry, frame or ray call failed."
);
create_exception!(
    taffeta,
    SeqError,
    TaffetaError,
    "The sequential engine refused a system, a launch or a trace."
);
create_exception!(
    taffeta,
    WaveguideError,
    TaffetaError,
    "The waveguide engine refused a scene, a source or a ledger."
);
create_exception!(
    taffeta,
    CoatingError,
    TaffetaError,
    "A layer stack could not be solved."
);
create_exception!(taffeta, FormatError, TaffetaError, "A design file could not be read.");
create_exception!(
    taffeta,
    MaterialsError,
    TaffetaError,
    "A glass catalogue or a sample table could not be read."
);

create_exception!(
    taffeta,
    GainError,
    TaffetaError,
    "A gain medium or a pump cannot be built from these numbers."
);

/// The umbrella crate's error.
pub fn taffeta(error: taffeta::Error) -> PyErr {
    TaffetaError::new_err(error.to_string())
}

/// A core geometry, frame or ray error.
pub fn core(error: taffeta::core::Error) -> PyErr {
    CoreError::new_err(error.to_string())
}

/// A sequential-engine error.
pub fn seq(error: impl std::fmt::Display) -> PyErr {
    SeqError::new_err(error.to_string())
}

/// A waveguide-engine error.
pub fn waveguide(error: impl std::fmt::Display) -> PyErr {
    WaveguideError::new_err(error.to_string())
}

/// A waveguide error whose `InvalidParameter` is a `ValueError`.
///
/// It is the split `convert` makes for arrays: an argument Python can see and
/// correct is a `ValueError`, and a scene, a source or a trace the engine
/// refuses stays a `WaveguideError`. The facet builders and the trace-to-target
/// loop are the callers.
pub fn parameter(error: taffeta::waveguide::Error) -> PyErr {
    match error {
        taffeta::waveguide::Error::InvalidParameter(message) => PyValueError::new_err(message),
        other => waveguide(other),
    }
}

/// A coating error.
pub fn coating(error: impl std::fmt::Display) -> PyErr {
    CoatingError::new_err(error.to_string())
}

/// A file-format error.
pub fn format(error: impl std::fmt::Display) -> PyErr {
    FormatError::new_err(error.to_string())
}

/// A gain-model error.
pub fn gain(error: taffeta::gain::GainError) -> PyErr {
    GainError::new_err(error.to_string())
}

/// A catalogue or table error.
pub fn materials(error: impl std::fmt::Display) -> PyErr {
    MaterialsError::new_err(error.to_string())
}

/// An argument Python passed that the Rust API would have refused.
pub fn argument(error: impl std::fmt::Display) -> PyErr {
    CoreError::new_err(error.to_string())
}
