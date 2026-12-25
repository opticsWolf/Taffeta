//! Sequential ray tracing for lens, mirror and folded systems.
//!
//! A [`SequentialSystem`] is a stack of [`taffeta_core::Surface`]s in
//! propagation order, each with the medium after it, the distance to the next
//! vertex and an optional coordinate break. [`SequentialSystem::resolve`] places
//! them with one global frame per surface. A stack whose gaps are all positive
//! folds the axis at every mirror, so a thickness after a mirror runs along the
//! reflected axis — the geometry a Cassegrain, a periscope or a folded relay
//! needs. A stack that writes a *negative* gap instead is a double pass: it keeps
//! its own axes, the light runs backwards along them after a mirror, and the
//! surfaces it meets on the way back are [`ResolvedSurface::reversed`] — which is
//! how a Zemax file writes the return path of a mirror.
//!
//! What a surface does to a ray is its [`taffeta_core::Interaction`], and nothing
//! else: [`taffeta_core::InteractionKind`] is what a report or the trace reads.
//! What a row is *for* is its [`SurfaceRole`] — the stop, the image plane, a
//! dummy — which is what [`SequentialSystem::effective_stop`] and the analyses
//! use instead of "the last surface is the image".
//!
//! Two engines read the same resolved system:
//!
//! - [`paraxial`] — first-order y–nu tracing, ABCD composition, EFL/BFL/F/# and
//!   the entrance and exit pupils as the paraxial images of the declared stop;
//! - [`trace`] — the real-ray loop: intersect, record, check the aperture,
//!   interact, follow the primary branch, and accumulate `n·t`. Total internal
//!   reflection is a branch that reflects and is counted, a diffractive surface
//!   applies its phase kick, and a vignetted ray keeps its partial path.
//!
//! [`field`] and [`aiming`] turn a [`Field`] and a normalized [`Pupil`]
//! coordinate into a ray, paraxially or by solving a real-ray Newton iteration
//! against the real stop. [`analysis`] then reads spot diagrams, ray fans and
//! OPD/wavefront error off the trace's own optical path, and [`builder`] and
//! [`presets`] build systems from lens-table rows or from the published
//! prescriptions used as test cases.
//!
//! [`footprint`] closes the loop between a prescription and its clear apertures:
//! [`SequentialSystem::solve_semi_diameters`] traces the marginal and chief rays
//! of every field and wavelength and writes each [`ClearAperture::Solved`]
//! surface's semi-diameter from the largest ray height that lands on it, leaving
//! the stop and every [`ClearAperture::Fixed`] row exactly as the design pinned
//! them.
//!
//! # Units
//!
//! Millimetres for lengths, nanometres for wavelengths, `f64` throughout, and
//! `taffeta_core::{Vec3, Vec2}` for vectors. Every trace takes its wavelength as
//! an argument and evaluates each medium's index there, so one resolved system
//! serves any number of wavelengths.
//!
//! # Example
//!
//! ```no_run
//! use std::sync::Arc;
//! use taffeta_core::material::{MaterialLibrary, Vacuum};
//! use taffeta_seq::analysis::{PupilPattern, SpotDiagram};
//! use taffeta_seq::presets;
//!
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! let mut catalogue = MaterialLibrary::new();
//! catalogue.insert(Arc::new(Vacuum));
//! let system = presets::plano_convex(&catalogue, 51.68, 12.5, 4.0, "vacuum", 95.0)?;
//! let resolved = system.resolve()?;
//! let spot = SpotDiagram::compute(
//!     &resolved,
//!     taffeta_seq::field::Field::on_axis(),
//!     taffeta_core::types::lines::D,
//!     PupilPattern::hexapolar(3),
//!     taffeta_seq::aiming::AimingMode::Paraxial,
//! )?;
//! println!("RMS spot radius {:.6} mm", spot.rms_radius_mm);
//! # Ok(())
//! # }
//! ```

#![forbid(unsafe_code)]
#![warn(missing_docs)]

pub mod abcd;
pub mod aiming;
pub mod analysis;
mod approach;
pub mod builder;
pub mod differential;
pub mod error;
pub mod field;
pub mod footprint;
pub mod gain;
pub mod packet;
pub mod paraxial;
pub mod perturbation;
pub mod polarized;
pub mod presets;
pub mod pulse;
mod stop_edge;
pub mod system;
pub mod trace;

pub use error::{Result, SeqError};
pub use field::{Field, FieldGroup, Pupil};
pub use footprint::{FOOTPRINT_RING_SAMPLES, SemiDiameterSolve};
pub use gain::{
    GainPass, GainTrace, GapBody, SystemGain, trace_differential_with_gain, trace_polarized_with_gain, trace_with_gain,
};
pub use packet::{
    BundleOptions, BundleRay, PacketProgram, PolarizedBundleRay, PolarizedFieldRay, trace_bundle,
    trace_polarized_bundle, trace_polarized_field_bundle,
};
pub use perturbation::SurfacePerturbation;
pub use polarized::{PolarizedStep, PolarizedTrace, trace_polarized, trace_polarized_field, trace_polarized_recording};
pub use pulse::{AmplifiedPass, AmplifiedPulse, Pulse, amplify, pumped_stores};
pub use system::{
    AxisConvention, ClearAperture, Conjugate, ResolvedSurface, ResolvedSystem, SeqSurface, SequentialSystem,
    SurfaceRole,
};
pub use trace::{
    BlockReason, DifferentialTraceResult, SurfaceRecord, TraceBuffers, TraceResult, TraceSummary, trace_differential,
    trace_with_differential,
};
