//! Convert external photographic-lens prescription collections into Taffeta Format 1
//! documents.
//!
//! The crate reads the source repositories gathered under `literature/lens-designs/sources`:
//!
//! - `.zmx` files from `OpticsDatabase`, `ZemaxSims` and `LensLibrary`;
//! - `lensed` rig JSON files;
//! - `os-optics-lens` native `project.json` records;
//! - `OpticsDatabase` `.optc` and `LensLibrary` prescription `.txt` tables.
//!
//! Each readable prescription becomes one `taffeta.component/1` document or a
//! `taffeta.assembly/1` document with component files. Where a prescription fits one of
//! `taffeta::lenses`'s parametric generators it is rebuilt through that generator, with the
//! generated geometry checked against the parsed prescription before it is accepted. Every
//! design entry and every approximation or refusal is listed in `index.json`.
//!
//! The output directories are local generated data rather than tracked sources, so the
//! converter writes them beside the source collection (normally `literature/lens-designs/format1`).

pub mod error;
pub mod generator;
pub mod glass;
mod mapping;
pub mod matcher;
pub mod run;
pub mod source;

pub use error::{Error, Result};
pub use generator::{GeneratedMatch, GeneratorInfo, try_generate};
pub use glass::{CatalogueLoad, load_catalogue};
pub use matcher::{TemplateMatch, best_template_match};
pub use run::{ConvertOptions, IndexSummary, convert_overview};
pub use source::{
    Prescription, convert_design_file, parse_lensed, parse_lenslibrary_txt, parse_optc, parse_os_optics,
    parse_zmx_bytes,
};
