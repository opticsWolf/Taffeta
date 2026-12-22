//! Error types for the literature converter.

use std::path::PathBuf;

/// Everything that can go wrong while loading catalogs, parsing a prescription or exporting.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// File-system failure.
    #[error("{path}: {message}")]
    Io {
        /// Path involved.
        path: PathBuf,
        /// Operating-system error.
        message: String,
    },
    /// JSON parsing or serialization failure.
    #[error("{path}: {message}")]
    Json {
        /// Path involved.
        path: PathBuf,
        /// Serde error.
        message: String,
    },
    /// Taffeta's importer, builder or exporter refused the prescription.
    #[error(transparent)]
    Taffeta(#[from] taffeta::Error),
    /// The sequential model was refused.
    #[error(transparent)]
    Seq(#[from] taffeta_seq::SeqError),
    /// A material catalog file could not be read.
    #[error("{path}: {message}")]
    Materials {
        /// Path involved.
        path: PathBuf,
        /// Material error.
        message: String,
    },
    /// A source record does not match the subset this converter understands.
    #[error("{0}")]
    Unsupported(String),
    /// A value in a source file is malformed.
    #[error("{0}")]
    Invalid(String),
}

impl Error {
    /// An I/O error with context.
    pub fn io(path: impl AsRef<std::path::Path>, error: impl std::fmt::Display) -> Self {
        Self::Io {
            path: path.as_ref().to_path_buf(),
            message: error.to_string(),
        }
    }

    /// A JSON error with context.
    pub fn json(path: impl AsRef<std::path::Path>, error: impl std::fmt::Display) -> Self {
        Self::Json {
            path: path.as_ref().to_path_buf(),
            message: error.to_string(),
        }
    }
}

/// Convenience result alias.
pub type Result<T> = std::result::Result<T, Error>;
