//! Analysis of a traced system: pupil sampling, spot diagrams, ray fans, OPD,
//! third-order (Seidel) sums, the Zernike fit of the wavefront, and the PSF and
//! MTF built from them.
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
//! [`psf`] and [`mtf`] build on all of that: the geometric curves come from the
//! spot diagram, the diffraction ones from the [`Wavefront`]'s OPD samples as a
//! complex pupil function, and the frequency scale from the traced marginal
//! rays.

pub mod ghost;
pub mod irradiance;
pub mod mtf;
pub mod opd;
pub mod polarized;
pub mod psf;
pub mod sampling;
pub mod seidel;
pub mod spot;
pub mod tangent;
pub mod zernike;

pub use ghost::{
    GhostAnalysis, GhostFinding, GhostFocus, GhostLeg, GhostLight, GhostOptions, GhostPath, GhostRoute, GhostScreen,
    GhostSite, GhostStation, RouteAnalysis, RouteEvent, RouteFinding, RouteFocus, RouteKind, RouteSite, RouteSpot,
    RouteStation, RouteStep, ScreenedGhost, ScreenedRoute, TracedGhost, TracedRoute, fourth_order_ghost_system,
    ghost_system, route_system,
};
pub use irradiance::{
    DEFAULT_AUTO_GRID_PADDING, DifferentialSamples, IrradianceAnalysis, IrradianceSamples, IrradianceSurface,
    surface_cell_areas_mm2,
};
pub use mtf::{Mtf, MtfCurve, MtfErrorTarget, MtfKind, SampledMtf, SampledMtfResult, diffraction_limited_mtf};
pub use opd::{OpdFan, PupilSample, Wavefront};
pub use polarized::{PolarizedPupilMap, PolarizedPupilPoint};
pub use psf::{DiffractionPsf, GeometricPsf, JonesPupil, PupilFunction};
pub use sampling::{FanAxis, MtfFieldPatch, MtfSampleDomain, MtfWavelengths, PupilPattern, Sequence};
pub use seidel::{C_LINE_NM, F_LINE_NM, SeidelOptions, SeidelSums, SeidelTotal, SurfaceSeidel};
pub use spot::{FanPoint, RayFan, SpotDiagram, SpotPoint, SurfaceSpot, statistics};
pub use tangent::TangentPlane;
pub use zernike::{ZernikeBasis, ZernikeFit, ZernikeOrdering, ZernikeTerm};
