//! Errors raised by the system builders.

use thiserror::Error;

/// A build step that could not be completed.
#[derive(Debug, Error)]
#[non_exhaustive]
pub enum Error {
    /// A design file could not be decoded from its bytes.
    ///
    /// `taffeta_io::DecodeError` is a plain `Display` type rather than an
    /// `std::error::Error`, so it is carried as a message.
    #[error("{0}")]
    Decode(#[from] taffeta_io::text::DecodeError),

    /// A `.zmx` file could not be read into the format-neutral model.
    #[error(transparent)]
    Format(#[from] taffeta_io::FormatParseError),

    /// A design file could not be opened or read.
    #[error("{path}: {message}")]
    Io {
        /// The path that failed.
        path: String,
        /// The operating-system error.
        message: String,
    },

    /// A sequential system could not be built or traced.
    #[error(transparent)]
    Seq(#[from] taffeta_seq::SeqError),

    /// The waveguide engine refused a scene, a source or a ledger.
    #[error(transparent)]
    Waveguide(#[from] taffeta_waveguide::Error),

    /// A core geometry, frame or ray call failed.
    #[error(transparent)]
    Core(#[from] taffeta_core::Error),

    /// A surface names a glass the catalogue does not hold and the file gives
    /// no index or Abbe number to model it from.
    #[error(
        "surface {surface}: the file names the glass `{name}`, which the catalogue does not hold{}",
        match suggestion {
            Some(name) => format!(" (did you mean \"{name}\"?)"),
            None => String::new(),
        }
    )]
    UnknownGlass {
        /// Index of the surface in the file's own numbering, or its position
        /// in the stack when the file does not number it.
        surface: usize,
        /// The glass name as the file writes it.
        name: String,
        /// A near name in the catalogue, if one is close enough.
        suggestion: Option<String>,
    },

    /// An argument, a design or a scene is not usable.
    #[error("{0}")]
    InvalidParameter(String),
}

/// Result alias using [`enum@Error`].
pub type Result<T> = core::result::Result<T, Error>;
