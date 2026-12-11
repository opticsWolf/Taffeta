//! Analysis of a traced system: pupil sampling, spot diagrams, ray fans, OPD.
//!
//! Every diagnostic here follows the same recipe: build a
//! [`Launcher`](crate::aiming::Launcher) for the system and wavelength, sample
//! the pupil with a [`PupilPattern`], launch a ray per sample, trace it once,
//! and read the image surface's local coordinates and the trace's optical path.
//! Nothing here re-derives an optical path length, so the spot diagram, the ray
//! fan and the OPD map all share one number per ray.
//!
//! Blocked rays are kept in the result with their
//! [`BlockReason`](crate::trace::BlockReason) rather than dropped, so a
//! vignetted pupil edge is visible as such.
//!
//! Out of scope for this milestone: PSF, MTF, Seidel sums and Zernike fitting.

pub mod opd;
pub mod polarized;
pub mod sampling;
pub mod spot;

pub use opd::{OpdFan, PupilSample, Wavefront};
pub use polarized::{PolarizedPupilMap, PolarizedPupilPoint};
pub use sampling::{FanAxis, PupilPattern};
pub use spot::{FanPoint, RayFan, SpotDiagram, SpotPoint, statistics};
