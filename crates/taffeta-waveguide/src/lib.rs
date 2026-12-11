//! Waveguide engine for AR-style combiners.
//!
//! A diffractive or reflective waveguide is a slab with a grating or partial
//! mirror on it, and the image travels by total internal reflection. What
//! makes it different from a lens model is that a ray *splits*: at an
//! out-coupler hit one diffraction order leaves toward the eye, order 0 stays
//! guided, and a ghost may leave toward the world. This crate traces that
//! tree.
//!
//! ```text
//! source grid ──► Tracer ──► TraceResult (weighted branches, energy ledger)
//!       │                        │
//!  field × pupil × λ        Eyebox (detector bins, efficiency, uniformity)
//! ```
//!
//! # Modules
//!
//! - [`error`] — [`Error`](error::Error) and the crate result alias.
//! - [`rng`] — xoshiro256\*\* per-ray streams, so roulette traces reproduce.
//! - [`scene`] — [`Scene`](scene::Scene): surfaces with a medium on each side,
//!   nearest-hit search over all of them, and the [`BroadPhase`](scene::BroadPhase)
//!   seam a BVH slots into.
//! - [`trace`] — the branching tracer: a work stack of weighted rays, exact
//!   [`TraceMode::Deterministic`](trace::TraceMode::Deterministic) branching or
//!   [`TraceMode::RussianRoulette`](trace::TraceMode::RussianRoulette), with a
//!   closed energy ledger.
//! - [`path`] — [`PathRecord`](path::PathRecord): which surfaces, which branch
//!   kinds, how many TIRs, which orders.
//! - [`grating`] — [`Regional`](grating::Regional) footprints on a face,
//!   [`GuidedGrating`](grating::GuidedGrating) (order 0 guided, the rest out),
//!   and gradiented efficiency profiles.
//! - [`plate`] — the slab builder with in-coupler / fold / out-coupler
//!   regions, and the cascaded partial-mirror builder.
//! - [`source`] — collimated field × pupil × wavelength grids with radiometric
//!   flux weights.
//! - [`eyebox`] — detector-plane accumulation and the efficiency and
//!   uniformity metrics an eyebox study reports.
//!
//! # Units
//!
//! Millimetres for lengths, nanometres for vacuum wavelengths, radians for
//! angles, plain `f64`. Vectors are [`taffeta_core::Vec3`].
//!
//! # Provenance
//!
//! The non-sequential machinery follows the collected OpticsLab
//! `optics-nonseq` crate and the tpt-optics `nseq.rs` roulette scheme (both
//! `MIT OR Apache-2.0`); each adapted file carries its origin in a header
//! comment. The grating-region, graded out-coupler and eyebox models have no
//! source in the collection and follow the beam-tracing model of
//! *Optimizing the uniformity and efficiency of AR waveguide displays with an
//! open-source beam tracing method*, Opt. Express, doi 10.1364/OE.570463,
//! cited for the algorithm only.

#![warn(missing_docs)]

pub mod error;
pub mod eyebox;
pub mod grating;
pub mod path;
pub mod plate;
pub mod rng;
pub mod scene;
pub mod source;
pub mod trace;

pub use error::{Error, Result};
pub use eyebox::{Eyebox, Uniformity};
pub use grating::{GradeMode, GradedEfficiency, GradedProfile, GuidedGrating, LinearRamp, Regional, Table1D, UniformProfile};
pub use path::{PathRecord, PathStep};
pub use plate::{Cascade, CascadeBuilder, Face, GratingSpec, MirrorSpec, Plate, SlabBuilder, equal_output_reflectances};
pub use rng::Rng;
pub use scene::{BroadPhase, LinearScan, Scene, SceneSurface, SurfaceRole};
pub use source::{FieldGrid, PupilGrid, SourceGrid, SourceRay};
pub use trace::{DetectorHit, TraceConfig, TraceMode, TraceResult, Tracer};
