// Adapted from OpticsLab @ c17e08a5, crates/optics-formats/src/error.rs (MIT OR Apache-2.0).
//! Errors raised while reading an optical design file.
//!
//! Every variant that can be blamed on one line carries the 1-based line
//! number and the operand mnemonic, which is what a user needs to find the
//! line in a 900-surface file. One policy applies to all formats: a record
//! that would change the traced geometry and that this crate does not model
//! is an error, never a silent drop.

use thiserror::Error;

use crate::text::DecodeError;

/// A file that could not be read into the format-neutral model.
#[derive(Debug, Error, PartialEq)]
pub enum FormatParseError {
    /// An operand was recognized but its expected value was missing.
    #[error("Line {line}: missing value for operand '{operand}'")]
    MissingOperandValue {
        /// Line number (1-based).
        line: usize,
        /// Format operand mnemonic.
        operand: &'static str,
    },

    /// An operand contained an invalid floating-point literal.
    #[error("Line {line}: invalid floating-point number '{token}' for operand '{operand}'")]
    InvalidFloat {
        /// Line number (1-based).
        line: usize,
        /// Format operand mnemonic.
        operand: &'static str,
        /// Unparseable token.
        token: String,
    },

    /// An operand contained an invalid integer literal.
    #[error("Line {line}: invalid integer '{token}' for operand '{operand}'")]
    InvalidInteger {
        /// Line number (1-based).
        line: usize,
        /// Format operand mnemonic.
        operand: &'static str,
        /// Unparseable token.
        token: String,
    },

    /// An operand carried a number that is not finite, such as `nan` or `inf`.
    #[error("Line {line}: '{token}' for operand '{operand}' is not a finite number")]
    NonFiniteNumber {
        /// Line number (1-based).
        line: usize,
        /// Format operand mnemonic.
        operand: &'static str,
        /// The rejected token.
        token: String,
    },

    /// A surface index was repeated or went backwards, so the surface order is
    /// not defined.
    #[error("Line {line}: surface index {index} does not increase")]
    InvalidSurfaceIndex {
        /// Line number (1-based).
        line: usize,
        /// Surface index parsed.
        index: usize,
    },

    /// The file is not a sequential-mode file.
    #[error("Line {line}: mode '{mode}' is not supported, only SEQ is")]
    UnsupportedMode {
        /// Line number (1-based).
        line: usize,
        /// The mode named by the file.
        mode: String,
    },

    /// A `UNIT` record appeared after the first surface.
    #[error(
        "Line {line}: UNIT must come before the first SURF, because the scale applies to every length in the file"
    )]
    UnitAfterSurface {
        /// Line number (1-based).
        line: usize,
    },

    /// A `UNIT` record named a length unit this crate does not know.
    #[error("Line {line}: length unit '{unit}' is not supported (MM, CM, M or IN)")]
    UnsupportedUnit {
        /// Line number (1-based).
        line: usize,
        /// The unit named by the file.
        unit: String,
    },

    /// A surface `TYPE` this crate does not model.
    #[error("Line {line}: surface type '{surface_type}' is not supported")]
    UnsupportedSurfaceType {
        /// Line number (1-based).
        line: usize,
        /// The type named by the file.
        surface_type: String,
    },

    /// A surface parameter this crate cannot place, or cannot rescale.
    #[error("Line {line}: {message}")]
    UnsupportedParameter {
        /// Line number (1-based).
        line: usize,
        /// What is wrong with the parameter.
        message: String,
    },

    /// An aperture operand this crate does not model.
    #[error("Line {line}: aperture '{operand}' is not supported")]
    UnsupportedAperture {
        /// Line number (1-based).
        line: usize,
        /// Format operand mnemonic.
        operand: &'static str,
    },

    /// A surface is flagged "ignore this surface", which removes it from the
    /// traced system.
    #[error("Line {line}: 'HIDE' makes this surface ignored, which is not supported")]
    IgnoredSurface {
        /// Line number (1-based).
        line: usize,
    },

    /// General line syntax or format error.
    #[error("Line {line}: syntax error on operand '{operand}': {message}")]
    SyntaxError {
        /// Line number (1-based).
        line: usize,
        /// Format operand mnemonic.
        operand: String,
        /// Error description.
        message: String,
    },

    /// The parsed file contains no optical surfaces.
    #[error("Parsed optical system contains no optical surfaces")]
    NoSurfaces,

    /// The bytes could not be decoded to text.
    #[error("Failed to decode text: {0}")]
    TextDecode(#[from] DecodeError),
}
