//! Generators: from what a lens has to do to designs that do it.
//!
//! | Function | Designs |
//! |---|---|
//! | [`camera_lenses`] | camera lenses for a sensor and a [`Purpose`]: reflex, telephoto, fisheye, macro, phone, … |
//! | [`zoom_lenses`] | zooms, one design for each printed position |
//! | [`eyepieces`] | eyepieces for a focal length, apparent field and exit pupil |
//! | [`objectives`] | achromats and apochromats, with a search of the glass catalogues |
//! | [`telescope`] | refractors, Newtonians and two-mirror telescopes, with matching eyepieces |
//! | [`endoscope`], [`relays`] | objectives for the tip, and rod-lens relays for the tube |
//! | [`projection_lenses`] | projection lenses for a panel, throw ratio and picture shift |
//! | [`anamorphic_lenses`] | scaled anamorphic lenses, and cylinder attachments for camera lenses |
//! | [`select`] | any lens type of the catalogue, with every requirement set by hand |
//!
//! # Two ways to a design
//!
//! **Scaled.** Multiplying every length of a lens by one factor changes its focal length and its blur
//! by that factor and nothing else. So a lens of the catalogue that is at least as fast and as wide
//! as wanted can be scaled and stopped down, and keeps the correction its designer gave it. Every
//! suitable lens is traced, and the ones with the smallest blur are returned.
//!
//! **Calculated.** Achromats, apochromats, telescopes, relays and cylinder attachments are solved from
//! their first-order conditions; the shapes those leave free are searched for the smallest blur.
//!
//! Neither way improves a catalogue lens beyond its design. Where no lens is fast or wide enough, a
//! [`Selection`] is empty and says what the catalogue offers instead.
//!
//! # Glass
//!
//! Glass comes from Schott and Hoya. Calculated designs take other makers only if those two reach no
//! blur near the diffraction limit and the others do clearly better. In scaled designs every glass of
//! another maker, or one the patent gives only by its numbers, is exchanged for the closest one of
//! Schott or Hoya as long as the traced blur hardly grows; the notes list each exchange.
//!
//! The blur of every design comes from real rays; diffraction, tolerances and coatings are not in it.
//!
//! # Patents
//!
//! Every generator that starts from the catalogue has a [`Patents`] choice. [`Patents::Expired`] leaves
//! out lenses that may still be protected, [`Patents::Modern`] takes only designs first patented in 2002
//! or later and prefers those from 2007 on. Calculated designs come from no patent and ignore it.
//!
//! # Example
//!
//! ```no_run
//! use std::path::Path;
//! use taffeta::generators::{CameraSpec, DesignLibrary, Format, Patents, Purpose, camera_lenses};
//!
//! # fn main() -> Result<(), taffeta::Error> {
//! let library = DesignLibrary::open(Path::new("data/lenses"), Path::new("crates/taffeta-materials/data/glass"))?;
//! let found = camera_lenses(
//!     &library,
//!     &CameraSpec {
//!         focal_length_mm: 35.0,
//!         f_number: 2.8,
//!         format: Format::FullFrame,
//!         purpose: Purpose::Reflex,
//!         patents: Patents::Expired,
//!     },
//! )?;
//! for design in &found.designs {
//!     println!("{}: {:.1} µm", design.name, 1000.0 * design.performance.mean_spot_mm());
//! }
//! # Ok(())
//! # }
//! ```

mod camera;
mod cinema;
mod clear;
mod design;
mod endoscope;
mod library;
mod makers;
mod objective;
mod patents;
mod performance;
mod scale;
mod solve;
mod visual;

pub use camera::{CameraSpec, Format, Purpose, ZoomDesign, ZoomSelection, ZoomSpec, camera_lenses, zoom_lenses};
pub use cinema::{AnamorphicDesigns, AnamorphicSpec, ProjectionSpec, anamorphic_lenses, projection_lenses};
pub use design::{Design, ObjectAt, Origin, Requirements, Selection, select};
pub use endoscope::{EndoscopeDesign, EndoscopeKind, EndoscopeSpec, Relay, RelaySpec, endoscope, relays};
pub use library::{DesignLibrary, Glass, LensEntry, LensLibrary};
pub use makers::PREFERRED_MAKERS;
pub use objective::{ObjectiveKind, ObjectiveSpec, objectives};
pub use patents::{Patent, PatentAge, Patents};
pub use performance::{FieldPerformance, Mapping, Performance, Probe, evaluate};
pub use scale::scale_assembly;
pub use visual::{
    Eyepiece, EyepieceSpec, TelescopeDesign, TelescopeKind, TelescopeSpec, Viewing, eyepieces, telescope,
};
