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
//! - [`error`] — [`Error`] and the crate result alias.
//! - [`rng`] — xoshiro256\*\* per-ray streams, so roulette traces reproduce.
//! - [`scene`] — [`Scene`]: surfaces with a medium on each side,
//!   nearest-hit search over them, and the [`BroadPhase`]
//!   seam the search sits behind: a [`LinearScan`] reference
//!   and a real [`Bvh`].
//! - `cwbvh` — the same seam over the `obvhs` crate's eight-wide compressed
//!   BVH (`ObvhsBroadPhase`), behind the `obvhs` cargo feature: the measuring
//!   stick of `docs/obvhs-broadphase-report.md`, not the default.
//! - [`wide`] — the same seam over a tree with several boxes at a node, walked
//!   nearest box first ([`WideBvh`]), the default; see `docs/wide-bvh-report.md`.
//! - [`trace`] — the branching tracer: a work stack of weighted rays, exact
//!   [`TraceMode::Deterministic`] branching or
//!   [`TraceMode::RussianRoulette`] (with unbiased [`CutoffPolicy::Roulette`]
//!   by default, or opt-in [`CutoffPolicy::Truncate`]), with a
//!   closed energy ledger. It traces power, and — opt-in — the complex **field**
//!   too: [`Tracer::trace_one_polarized`](trace::Tracer::trace_one_polarized)
//!   carries a 3-vector `E` per branch and takes each branch's energy from
//!   `|E|²`, so a coated or bare interface answers with `r_s` and `r_p` instead
//!   of one weight.
//! - [`eyebox`] — detector-plane accumulation, with optional cloud-in-cell
//!   sub-bin deposition ([`SubBin`]), **Stokes parameters**
//!   ([`Eyebox::with_stokes`](eyebox::Eyebox::with_stokes)) and the efficiency
//!   and uniformity metrics an eyebox study reports, plus the estimators that say
//!   how far a map still is from where it is going ([`MapSpread`],
//!   [`MapError`]) and the loop that traces until it gets there
//!   ([`Tracer::trace_to_target`](trace::Tracer::trace_to_target),
//!   [`TargetError`]).
//! - [`path`] — [`PathRecord`]: which surfaces, which branch
//!   kinds, how many TIRs, which orders.
//! - [`grating`] — [`Regional`] footprints on a face,
//!   [`GuidedGrating`] (order 0 guided, the rest out),
//!   and graded efficiency profiles in one dimension ([`Table1D`]) or two
//!   ([`Table2D`], [`SeparableProfile`]).
//! - [`plate`] — the slab builder with in-coupler / fold / out-coupler
//!   regions and its four edge walls ([`EdgeWalls`]), the cascaded
//!   partial-mirror builder, which takes the same rim ([`CascadeBuilder::walls`]),
//!   and the reflective facet array ([`FacetArrayBuilder`]): tilted embedded
//!   partial mirrors a guided beam crosses from both sides.
//! - [`coupler`] — the parts that put light *into* a plate, as parts of their
//!   own: [`IncouplingPrism`], a prism on one end face with its wedge
//!   ([`IncouplingPrism::tilt_deg`]) and the launch it implies
//!   ([`IncouplingPrism::launch`]), attached to a built array with
//!   [`FacetArray::attach`]. [`Coupler`] is the enum that leaves room for the
//!   next one.
//! - [`prism`] — classical prisms as closed solids of plane facets:
//!   [`PrismSection`] (equilateral, right-angle, Dove, or any counter-clockwise
//!   polygon) extruded along z, with real Snell refraction and total internal
//!   reflection at every face ([`PrismBuilder`]).
//! - [`assembly`] — compound prisms: convex solids joined at declared faces,
//!   one surface per cemented interface ([`AssemblyBuilder`]).
//! - [`sensor`] — an opt-in sensor, flat or curved, that reads the field
//!   projected on its surface, with its own interface and analyzers
//!   ([`SensorMap`]).
//! - [`sensor_surface`] — the axes, map coordinates and cell areas of a curved
//!   detector ([`SensorCoordinates`]).
//! - [`source`] — collimated field × pupil × wavelength grids with radiometric
//!   flux weights.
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

pub mod assembly;
pub mod beam;
pub mod bvh;
pub mod colour;
pub mod coupler;
pub mod cv;
#[cfg(feature = "obvhs")]
pub mod cwbvh;
pub mod error;
pub mod eyebox;
pub mod gain;
pub mod grating;
pub mod guide;
pub mod hero;
pub mod path;
pub mod plate;
pub mod prism;
pub mod rng;
pub mod roof;
pub mod scene;
pub mod sensor;
pub mod sensor_surface;
pub mod solid;
pub mod source;
pub mod trace;
mod trace_diff;
mod trace_gain;
pub mod weight_window;
pub mod wide;

pub use assembly::{AssembledPart, Assembly, AssemblyBuilder, FaceRef, Joint, PartFace};
pub use beam::{
    Beam, BeamConfig, BeamLaunch, BeamPolarization, BeamResult, BeamTracer, CoatingDesign, CoherenceDetector,
    CoherenceLedger, CoherenceMode, DetectorBeam, DetectorBeamPhase, EventKey, LaunchPolarization, MergePolicy,
    PathSignature, PhasedBeamResult, PolarizedReweightResult, PolarizedReweightStats, PolarizedReweightTable,
    PolarizedReweightWorkspace, RegionKey, ScalarDesign, ScalarReweightResult, ScalarReweightStats,
    ScalarReweightTable, SourcePolarization, SpectralPolarizedReweightTable, SpectralReweightResult,
    gaussian_coherence_length_mm, gaussian_coherence_weight,
};
pub use bvh::{Aabb, BoundKind, Bvh, DEFAULT_MIN_SURFACES, SurfaceBound, surface_bounds};
pub use colour::{
    ColourCellUncertainty, ColourEstimator, ColourMap, ColourReportConfig, ColourSummary, ColourSummaryUncertainty,
    ColourWhite, ConfidenceInterval, PhotometricCalibration, PhotometricUnit,
};
pub use coupler::{Coupler, GuidedBeam, IncouplingPrism, Launch};
pub use cv::{ControlMap, CvCoefficient, CvDetectorHit, CvRayResult, CvTrace, CvVarianceRatio};
#[cfg(feature = "obvhs")]
pub use cwbvh::ObvhsBroadPhase;
pub use error::{Error, Result};
pub use eyebox::{
    Eyebox, MIN_UNIFORMITY_BATCHES, MapError, MapSpread, REPORT_THRESHOLD, SubBin, Uniformity, UniformityEstimate,
    UniformityMetric, UniformitySpread, pupil_power_from_map, pupil_sweep_from_map,
};
pub use gain::{GainBody, SceneGain, Side};
pub use grating::{
    GradeMode, GradedEfficiency, GradedProfile, GuidedGrating, LinearRamp, Regional, SeparableProfile, Table1D,
    Table2D, UniformProfile,
};
pub use guide::RouletteGuide;
pub use hero::{
    BeamSpectralXyz, DEFAULT_DISPERSION_TOL, DispersionPolicy, HeroConfig, HeroDensity, HeroDetectorHit,
    HeroImportance, HeroRay, HeroTraceResult,
};
pub use path::{PATH_KEY_SEED, PathRecord, PathStep, mix_path_key, mix_path_key_with_region};
pub use plate::{
    Cascade, CascadeBuilder, Edge, EdgeWalls, FACET_EDGE_MARGIN_MM, Face, FacetArray, FacetArrayBuilder, FacetRow,
    FacetSpec, GratingSpec, MirrorSpec, OutCouplingFacet, Plate, SlabBuilder, WallBehaviour, equal_output_reflectances,
    out_coupling_facet, turning_normal,
};
pub use prism::{Pentaprism, PentaprismFace, Prism, PrismBuilder, PrismSection};
pub use rng::Rng;
pub use roof::{
    RoofCoating, RoofPrism, RoofPrismBuilder, RoofedFace, amici_roof, amici_roof_at, amici_roof_in,
    amici_roof_with_coating, roof_pentaprism, roof_pentaprism_in,
};
pub use scene::{BroadPhase, LinearScan, Rehit, Scene, SceneSurface, SurfaceRole};
pub use sensor::{
    Analyzer, Obliquity, ProjectingSensor, SensorExposure, SensorLedger, SensorMap, SensorResponse,
    recover_linear_stokes, recover_stokes,
};
pub use sensor_surface::{SensorCoordinates, sensor_cell_areas_mm2};
pub use solid::{HalfSpace, Polyhedron, PolyhedronBuilder};
pub use source::{
    FieldDomain, FieldGrid, PupilDomain, PupilGrid, PupilTopology, SourceGrid, SourceRay, StochasticSource,
    WavelengthDomain,
};
pub use taffeta_core::sampling::{
    DEFAULT_HERO_WAVELENGTHS, DEFAULT_LINE_CUTOFF_FWHM, DiscreteSpacing, HeroWavelengths, LineShape, SampleAllocation,
    Sequence, SpacingAxis, SpectralLine, SpectralSource, Spectrum, VISIBLE_LAMBDA_MAX_NM, VISIBLE_LAMBDA_MIN_NM,
    sample_shifted, sample_visible_wavelengths, visible_wavelengths_cdf, visible_wavelengths_pdf,
};
pub use trace::{
    CutoffPolicy, CutoffReference, DetectorHit, PolarizedTraceResult, RouletteSampling, SampledPosition, SampledTrace,
    StopMetric, StopRule, TargetError, TargetOutcome, TargetedTrace, TraceConfig, TraceMode, TraceResult, Tracer,
    launch_basis,
};
pub use weight_window::{
    AdjointImportance, BeamAdjointImportance, BeamImportanceEntry, DEFAULT_DIRECTION_COS_TOL, DEFAULT_MAX_SPLITS,
    DEFAULT_MIN_SURVIVAL, DEFAULT_TARGET_FRACTION, DEFAULT_WINDOW_SIZE, GuideAdjointImportance, ImportanceQuery,
    SplitStats, WeightWindowConfig,
};
pub use wide::WideBvh;
