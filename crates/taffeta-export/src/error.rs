//! The error of this crate.

use std::path::PathBuf;

/// Why a system could not be exported.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// A surface could not be sampled or a frame could not be built.
    #[error(transparent)]
    Core(#[from] taffeta_core::Error),

    /// The sequential system could not be resolved or traced.
    #[error(transparent)]
    Seq(#[from] taffeta_seq::SeqError),

    /// The waveguide scene could not be traced.
    #[error(transparent)]
    Waveguide(#[from] taffeta_waveguide::Error),

    /// The document could not be read or built.
    #[error(transparent)]
    Taffeta(#[from] taffeta::Error),

    /// An argument that no export can use, or a system with nothing to write.
    #[error("{0}")]
    Invalid(String),

    /// The format is known, but this build does not carry its writer.
    #[error("this build cannot write {format}: it was compiled without the `{feature}` feature of taffeta-export")]
    MissingFeature {
        /// The format asked for.
        format: &'static str,
        /// The cargo feature that adds it.
        feature: &'static str,
    },

    /// The file exists and replacing it was not asked for.
    #[error("{}: the file exists; ask to overwrite it to replace it", .0.display())]
    Exists(PathBuf),

    /// The file could not be read or written.
    #[error("{}: {source}", .path.display())]
    Io {
        /// The file.
        path: PathBuf,
        /// The operating-system error.
        source: std::io::Error,
    },
}

/// Result alias using [`enum@Error`].
pub type Result<T> = core::result::Result<T, Error>;
