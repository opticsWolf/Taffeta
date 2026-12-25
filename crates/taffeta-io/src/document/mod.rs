//! The two document formats, as serde DTOs.
//!
//! `taffeta.component/1` describes one manufactured part; `taffeta.assembly/1`
//! describes placed instances of parts and the joints between them. Both are
//! defined by the JSON Schemas in `crates/taffeta-io/schemas/`, and these types
//! are their Rust mirror: field names and units match the schema exactly, so a
//! document that validates against the schema deserializes here without a
//! translation layer.
//!
//! Three rules are load-bearing:
//!
//! 1. **One source of truth for placement.** A relation decides where an
//!    instance sits; a frame beside it is a hint that is checked, not obeyed.
//!    See [`assembly`].
//! 2. **Absorption is an interaction.** A baffle or a beam dump is
//!    [`component::InteractionSpec::Absorbing`], not a coating with zero
//!    reflectance, so no tracer evaluates a stack to kill a ray.
//! 3. **Tolerances are numbers.** ISO 10110 callouts are stored as structured
//!    fields ([`tolerances`]); formatting a drawing string is an exporter's
//!    job, and parsing one is nobody's.
//!
//! Strictness: every plain struct rejects unknown keys, so `raduis_mm` is an
//! error rather than a silent omission. Two escape hatches exist on purpose —
//! `meta` on documents, surfaces and instances, and the `fabrication` block —
//! and the tracer ignores both. Tagged unions (`geometry`, `interaction`,
//! `shape`, `datum`) rely on the JSON Schema for unknown-key rejection, because
//! serde cannot apply `deny_unknown_fields` to a tagged enum.

pub mod assembly;
pub mod common;
pub mod component;
pub mod placement;
pub mod scenarios;
pub mod tolerances;
pub mod validate;

pub use assembly::{
    AssemblyDocument, AssemblyFormat, CoatingPolicy, ComponentRef, FrameSpec, GroupSpec, ImageSpec, InstanceSpec,
    InstanceTolerances, InterfaceCoatings, InterfaceKind, InterfaceSpec, InterfaceTolerances, ObjectSpec, RelationKind,
    RelationSpec, SurfaceAddress, SurfaceSelector,
};
pub use common::{
    AngleUnits, Bubbles, BulkTolerances, Chamfer, CoatingFallback, CoatingLayer, CoatingRef, Conventions, Datum,
    Datums, EdgeProfile, EdgeTexture, Fabrication, GeneralTolerance, HENE_TEST_WAVELENGTH_NM, ISO_TEST_WAVELENGTH_NM,
    InlineMedium, MaterialImperfections, MediumRef, Meta, NoRequirementCode, PlusMinus, RefractiveFallback,
    StriaeDirection,
};
pub use component::{
    ApertureSpec, ComponentDocument, ComponentFormat, ComponentKind, GeometrySpec, GradientFormSpec, GradientSpec,
    GratingSide, GratingSpec, InteractionSpec, OrderEfficiency, OutlineSpec, RadialProfileSpec, ShapeSpec, SurfaceSpec,
    XyTermSpec, ZernikeCoefficient,
};
pub use placement::{Resolved, resolve_placements};
pub use scenarios::{
    CrossSectionSpec, GainSpec, McCumberSpec, PumpAbsorption, PumpAcross, PumpGrid, PumpSpec, PumpedPart,
    SaturationSpec, ScenarioSpec,
};
pub use tolerances::{
    AssemblyTolerances, BandPerMm, Centering, CoatingFunction, CoatingLimit, CoatingQuantity, CoatingRequirement,
    CoatingSpec, ComponentTolerances, FieldAngle, FormInNanometres, FormTolerances, ImagePoint, ImperfectionAllowance,
    Imperfections, Lay, Lidt, LidtMode, LidtUnit, ObjectPoint, Polarization, PsdKind, PsdLimit, RmsSlope, Roughness,
    RoughnessParameter, SlopeEvaluation, SlopeInMicroradians, SlopeTolerances, SlopeUnit, SurfaceTolerances,
    TargetZernikeNm, TestArea, Texture, TextureGrade, TolerancingStandard, UntolerancedStandard, WavefrontPass,
    WavefrontTolerances, Waviness,
};
pub use validate::{Diagnostic, Severity, validate_assembly, validate_assembly_with, validate_component};
