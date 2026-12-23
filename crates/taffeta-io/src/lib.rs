//! Taffeta file formats: readers and writers for optical design files
//! (Zemax `.zmx` first) into a format-neutral model.
//!
//! The boundary is in the file's own units, the model in millimetres and
//! nanometres:
//!
//! ```text
//! bytes --text::decode--> str --zmx::read--> FormatOpticalSystem --zmx::write--> str
//! ```
//!
//! [`text::decode`] handles the encodings Windows tools write (UTF-8 with or
//! without a byte-order mark, UTF-16 LE and BE, UTF-32 and Windows-1252).
//! [`zmx::read`] applies the file's `UNIT` scale to every length, curvature and
//! asphere coefficient, so the model is metric whatever the file declared, and
//! [`zmx::write`] always writes `UNIT MM`. Nothing is dropped in silence: data
//! the reader does not interpret is kept verbatim in the model for a round
//! trip, and anything that would change the traced geometry and is not modelled
//! is an error ([`FormatParseError`]) naming the 1-based line and the operand.
//!
//! The model in [`model`] is a serializer DTO only. It does not depend on
//! `taffeta-seq`; building a traceable system from it comes later.

pub mod document;
pub mod error;
pub mod model;
pub mod profile;
pub mod text;
pub mod zmx;

pub use error::FormatParseError;
pub use model::{
    CoordinateBreakOrder, FieldType, FormatCoordinateBreak, FormatDiffractionGrating, FormatField, FormatFieldType,
    FormatGlass, FormatOpticalSystem, FormatSurface, FormatWavelength, LengthUnit, SurfaceSolves, SurfaceType, Warning,
    WarningKind,
};
pub use profile::SurfaceProfile;
pub use text::DecodeError;
