//! Taffeta: system builders for lens, waveguide and combined optical systems.
//!
//! This crate re-exports the engines and adds builders that assemble complex
//! systems quickly: lens and mirror systems, reflective and diffractive
//! waveguides, and lens + waveguide combinations.
//!
//! | Module | What it builds |
//! |---|---|
//! | [`import`] | a sequential system, its fields and its wavelengths from a `.zmx` (or any [`taffeta_io`]) design, with a report of everything the conversion approximated |
//! | [`document`] | a sequential system from the `taffeta.component/1` and `taffeta.assembly/1` documents, with a finding for everything a row cannot carry |
//! | [`format1`] | the reverse direction: one sequential system exported as a `taffeta.component/1` or `taffeta.assembly/1` plus component documents |
//! | [`lenses`] | a singlet, a cemented achromat and a fold mirror from focal length, bending, glass and thickness |
//! | [`catalogue`] | the named component/system catalogue: stable ids over the generators and presets, with built summaries and a JSON manifest |
//! | [`generators`] | lens designs from requirements: camera, zoom, eyepiece, achromat, telescope, endoscope, projection, anamorphic |
//! | [`waveguides`] | a diffractive slab (in-coupler and out-coupler from period, size and position) and a reflective slab (a cascade of partial mirrors) over [`taffeta_waveguide`] |
//! | [`projector`] | a sequential lens's exit pupil and field angles as a [`SourceGrid`](taffeta_waveguide::SourceGrid) at a waveguide in-coupler |
//! | [`tolerance`] | the ISO 10110 tolerances of a Format 1 document as random builds: sensitivities, percentiles and yield |
//!
//! # Units
//!
//! Millimetres for lengths, nanometres for wavelengths, degrees for the angles
//! the builders take, plain `f64`, and [`taffeta_core::Vec3`] for vectors — the
//! same conventions as every other crate in the workspace.
//!
//! # Example
//!
//! ```no_run
//! use taffeta::import;
//! use taffeta_materials::presets;
//! use taffeta_seq::paraxial::ParaxialSystem;
//!
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! let catalogue = presets();
//! let imported = import::from_zmx_file("cooke_triplet_f4_5.zmx", &catalogue)?;
//! let resolved = imported.system.resolve()?;
//! let paraxial = ParaxialSystem::new(&resolved, imported.primary_wavelength_nm().unwrap_or(587.5618))?;
//! println!("EFL {:?} mm with {} findings", paraxial.efl(), imported.report.len());
//! # Ok(())
//! # }
//! ```

pub use taffeta_coatings as coatings;
pub use taffeta_color as color;
pub use taffeta_core as core;
pub use taffeta_gain as gain;
pub use taffeta_io as io;
pub use taffeta_materials as materials;
pub use taffeta_seq as seq;
pub use taffeta_waveguide as waveguide;

pub mod anamorphic;
pub mod auxiliary;
pub mod catadioptric;
pub mod catalogue;
pub mod document;
pub mod error;
pub mod format1;
pub mod generators;
pub mod illumination;
pub mod import;
pub mod lenses;
pub mod prism_optics;
pub mod prism_pupil;
pub mod projector;
pub mod roof_systems;
pub mod scenario;
mod spec;
pub mod spectro;
pub mod tolerance;
pub mod waveguides;

pub use catalogue::{
    Built, CatalogueEntry, EntryKind, EntrySummary, Erector, Instrument, Microscope, PrismAssembly, PrismPart,
    Telescope,
};
pub use document::{AssemblyBuild, ComponentBuild, Finding, FindingKind, assembly_system, component_rows};
pub use error::{Error, Result};
pub use format1::{ExportOptions, Format1Export, NamedComponent, export_system};
pub use import::{ImportReport, ImportWarning, ImportWarningKind, ImportedAperture, ImportedSystem};
pub use lenses::{
    Achromat, AchromatSpec, AirSpacedDoublet, AirSpacedDoubletSpec, Apochromat, ApochromatCoupling, ApochromatSpec,
    AsphericSinglet, AsphericSingletSpec, MirrorSpec, Singlet, SingletSpec, fold_mirror, mirror_row, off_axis_parabola,
};
pub use projector::{ProjectorPlacement, ProjectorSource, projector_source};
pub use waveguides::{
    CouplerRegion, DiffractiveSlabSpec, MirrorPlane, ReflectiveSlabSpec, SlabMedia, diffractive_slab, reflective_slab,
};
