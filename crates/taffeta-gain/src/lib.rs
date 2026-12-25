//! Laser gain: light that crosses a pumped medium gets stronger.
//!
//! There is no amplifier element. Any element with a bulk can carry gain, and a
//! named [`Scenario`] says which ones do and how hard they are pumped. The
//! hardware stays in the design; the operating point lives here. An element
//! that no scenario names is passive.
//!
//! This crate knows the media and nothing about tracing. The two tracers ask it
//! for one [`Pass`] per straight run through a pumped element:
//! `taffeta_seq::gain` binds a scenario to the gaps of a lens table and
//! `taffeta_waveguide::gain` binds it to the faces of a scene.
//!
//! # Units
//!
//! Millimetres and nanometres. Gain and absorption coefficients are per mm of
//! *energy*, not of amplitude.

#![forbid(unsafe_code)]
#![warn(missing_docs)]

pub mod error;
pub mod medium;
pub mod pump;
pub mod saturation;
pub mod scenario;
pub mod spectral;

pub use error::{GainError, Result};
pub use medium::{Booked, GainMedium, GainModel, HostLoss, Pass, PlacedGain};
pub use pump::{Across, Along, ChordIntegral, Pump, VoxelGrid};
pub use saturation::{Amplifier, PassReport, Saturation, TubePath};
pub use scenario::{Scenario, Scenarios};
pub use spectral::{CrossSection, CrossSections, McCumber};
