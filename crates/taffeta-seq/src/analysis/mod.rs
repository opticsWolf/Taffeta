//! Analysis of a traced system: pupil sampling, spot diagrams, ray fans, OPD,
//! third-order (Seidel) sums and the Zernike fit of the wavefront.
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
//! [`seidel`] and [`zernike`] are the two exceptions to that recipe: they are
//! *paraxial* diagnostics, so [`SeidelSums`] traces its own marginal and chief
//! rays with [`ParaxialSystem`](crate::paraxial::ParaxialSystem) instead of
//! launching real ones, while [`ZernikeFit`] consumes the samples
//! [`Wavefront`] already produced.
//!
//! Out of scope for this milestone: PSF and MTF.

pub mod opd;
pub mod polarized;
pub mod sampling;
pub mod seidel;
pub mod spot;
pub mod zernike;

pub use opd::{OpdFan, PupilSample, Wavefront};
pub use polarized::{PolarizedPupilMap, PolarizedPupilPoint};
pub use sampling::{FanAxis, PupilPattern};
pub use seidel::{
    C_LINE_NM, F_LINE_NM, SeidelOptions, SeidelSums, SeidelTotal, SurfaceSeidel,
};
pub use spot::{FanPoint, RayFan, SpotDiagram, SpotPoint, statistics};
pub use zernike::{ZernikeBasis, ZernikeFit, ZernikeOrdering, ZernikeTerm};
