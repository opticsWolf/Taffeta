//! Shared pieces of the two document formats: media, coatings, datums,
//! house conventions, tolerances and the reserved escape hatches.
//!
//! Every struct here rejects unknown keys, so a misspelled field is an error at
//! the API edge rather than a silently ignored intent. The two escape hatches
//! are deliberate: `meta` on any document, surface, instance or interface, and
//! the `fabrication` block, which the tracer never reads.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

/// Free-form data kept verbatim and ignored by the tracer.
pub type Meta = serde_json::Map<String, serde_json::Value>;

/// The mercury e-line, ISO 10110-5's default test wavelength, in nm.
pub const ISO_TEST_WAVELENGTH_NM: f64 = 546.07;

/// The HeNe line some shops test at instead, in nm.
pub const HENE_TEST_WAVELENGTH_NM: f64 = 632.8;

fn default_test_wavelength_nm() -> f64 {
    ISO_TEST_WAVELENGTH_NM
}

fn default_frame_agreement_mm() -> f64 {
    0.001
}

fn default_frame_agreement_arcsec() -> f64 {
    // 1e-6 rad, roughly the angle a 0.1 um step subtends across a 100 mm part: tight
    // enough to catch a swapped or missing rotation, loose enough that rounding in an
    // importer cannot trip it.
    0.2
}

/// `skip_serializing_if` for a flag that is only worth writing when it is set.
pub(crate) fn is_false(value: &bool) -> bool {
    !*value
}

/// Angular unit of every angle in these documents.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AngleUnits {
    /// Degrees.
    #[default]
    Deg,
}

/// House rules for a document.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Conventions {
    /// Wavelength that ISO 10110-5 fringe counts refer to, in nm.
    ///
    /// The standard's default is the mercury e-line, 546.07 nm. A shop that
    /// tests at the HeNe line must say so, or every fringe-to-sag conversion is
    /// wrong by the wavelength ratio.
    pub test_wavelength_nm: f64,
    /// The design wavelength the drawing states, in nm, when it states one.
    ///
    /// ISO 10110-1:2019 requires the drawing to carry it: it is the wavelength
    /// the document's nominal indices, radii and focal lengths are quoted at.
    /// It is not the fringe test wavelength — that is [`Self::test_wavelength_nm`],
    /// and a shop routinely tests figure at another line. Absent means unstated,
    /// so there is no default: reading an absent field as the e-line would invent
    /// a design wavelength the drawing never gave.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reference_wavelength_nm: Option<f64>,
    /// Assembly only: how far a relation may move an instance away from its
    /// authored frame before the loader warns, in mm.
    pub frame_agreement_tolerance_mm: f64,
    /// Assembly only: how far a relation may turn an instance away from its
    /// authored frame before the loader warns, in arcseconds.
    pub frame_agreement_tolerance_arcsec: f64,
    /// Angular unit; only degrees exist in format version 1.
    pub angle_units: AngleUnits,
}

impl Default for Conventions {
    fn default() -> Self {
        Self {
            test_wavelength_nm: default_test_wavelength_nm(),
            reference_wavelength_nm: None,
            frame_agreement_tolerance_mm: default_frame_agreement_mm(),
            frame_agreement_tolerance_arcsec: default_frame_agreement_arcsec(),
            angle_units: AngleUnits::default(),
        }
    }
}

impl Conventions {
    /// The test wavelength to use for a surface whose tolerances override it.
    #[must_use]
    pub fn test_wavelength_or(self, surface_override: Option<f64>) -> f64 {
        surface_override.unwrap_or(self.test_wavelength_nm)
    }
}

/// Index and dispersion to use when a catalog name is not found.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RefractiveFallback {
    /// Refractive index at the d-line.
    pub nd: f64,
    /// Abbe number.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub vd: Option<f64>,
}

/// A medium defined in the document itself rather than by catalog name.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InlineMedium {
    /// Name, used in diagnostics and for deduplication.
    pub name: String,
    /// Refractive index at the d-line.
    pub nd: f64,
    /// Abbe number.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub vd: Option<f64>,
}

/// A bulk medium: a catalog name with an optional fallback, or an inline one.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(untagged, deny_unknown_fields)]
pub enum MediumRef {
    /// A catalog name, resolved by the loader, with a fallback if it is absent.
    Ref {
        /// Catalog name, for example `N-BK7`.
        r#ref: String,
        /// Used when the catalog has no entry for `ref`.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        fallback: Option<RefractiveFallback>,
        /// Material-level tolerances.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        tolerances: Option<BulkTolerances>,
    },
    /// A reference restricted to a single catalogue.
    ScopedRef {
        /// Glass name.
        r#ref: String,
        /// The only catalogue to search.
        catalogue: String,
        /// Used on a miss in this catalogue.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        fallback: Option<RefractiveFallback>,
        /// Material-level tolerances.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        tolerances: Option<BulkTolerances>,
    },
    /// A medium stated in the document.
    Inline {
        /// The definition.
        inline: InlineMedium,
        /// Material-level tolerances.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        tolerances: Option<BulkTolerances>,
    },
}

impl MediumRef {
    /// The name this medium is addressed by, catalog or inline.
    #[must_use]
    pub fn name(&self) -> &str {
        match self {
            Self::Ref { r#ref, .. } => r#ref,
            Self::ScopedRef { r#ref, .. } => r#ref,
            Self::Inline { inline, .. } => &inline.name,
        }
    }

    /// The material tolerances attached to this medium, if any.
    #[must_use]
    pub fn tolerances(&self) -> Option<&BulkTolerances> {
        match self {
            Self::Ref { tolerances, .. } | Self::ScopedRef { tolerances, .. } | Self::Inline { tolerances, .. } => {
                tolerances.as_ref()
            }
        }
    }
}

/// The material imperfections of one ISO 10110-18 scope: codes `0/`, `1/` and
/// `2/`, with the striae and "no requirement" forms Part 18 gives them.
///
/// Part 18 states the same codes at three scopes: the finished part
/// (`0/ 1/ 2/`), the raw blank (`00/ 01/ 02/`) and the finished cemented
/// assembly (`10/ 11/ 12/`). [`BulkTolerances`] carries the finished part's
/// block inline, flattening this type, and takes the raw blank's as
/// [`BulkTolerances::blank`];
/// [`ComponentTolerances::assembly_material`](super::tolerances::ComponentTolerances::assembly_material)
/// is the assembly scope. Index and dispersion tolerances are not here: they are
/// melt properties of one delivery lot, not imperfections of a scope.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MaterialImperfections {
    /// ISO 10110-2 stress birefringence in nm/cm, code `0/`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stress_birefringence_nm_per_cm: Option<f64>,
    /// ISO 10110-3 bubbles and inclusions, code `1/`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bubbles: Option<Bubbles>,
    /// ISO 10110-4 inhomogeneity class, 0–5, code `2/`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inhomogeneity_class: Option<u8>,
    /// Striae density class, 1–5: one of the two methods Part 18 allows for one
    /// striae requirement.
    ///
    /// It is the density of striae, which is what a glass catalogue quotes.
    /// Stating it next to [`Self::striae_wavefront_class`] is error `E030`: the
    /// two are ways of saying one thing, not two requirements.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub striae_class: Option<u8>,
    /// Striae wavefront-deviation class: the second method, for a requirement
    /// stated as the wavefront it may disturb.
    ///
    /// The class table is ISO 10110-18 §7.4.3, so Format 1 stores the class
    /// number and never its limits: the table belongs to the standard, and a
    /// copy of it here would be a second source of truth. Stating it next to
    /// [`Self::striae_class`] is error `E030`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub striae_wavefront_class: Option<u8>,
    /// The directions along which the striae requirement is tested, ISO 10110-18
    /// §7.4.5, in the component frame. Empty means unstated.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub striae_directions: Vec<StriaeDirection>,
    /// The codes this block explicitly exempts, ISO 10110-18 §8: the drawing
    /// says "no requirement" for them.
    ///
    /// That is a statement, and it is not the same as leaving the code's field
    /// absent, which says nothing. Naming a code that also has a value is error
    /// `E031`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub no_requirement: Vec<NoRequirementCode>,
}

impl MaterialImperfections {
    /// Whether one striae requirement is stated by both methods, error `E030`.
    #[must_use]
    pub fn states_both_striae_methods(&self) -> bool {
        self.striae_class.is_some() && self.striae_wavefront_class.is_some()
    }

    /// The codes this block both exempts and states a value for, error `E031`.
    #[must_use]
    pub fn exemptions_with_a_value(&self) -> Vec<NoRequirementCode> {
        self.no_requirement
            .iter()
            .copied()
            .filter(|code| match code {
                NoRequirementCode::StressBirefringence => self.stress_birefringence_nm_per_cm.is_some(),
                NoRequirementCode::Bubbles => self.bubbles.is_some(),
                NoRequirementCode::Inhomogeneity => self.inhomogeneity_class.is_some(),
                NoRequirementCode::Striae => {
                    self.striae_class.is_some()
                        || self.striae_wavefront_class.is_some()
                        || !self.striae_directions.is_empty()
                }
            })
            .collect()
    }
}

/// A direction in the component frame, ISO 10110-18 §7.4.5.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum StriaeDirection {
    /// Across the aperture, in the component frame.
    X,
    /// Across the aperture, in the component frame.
    Y,
    /// Along the optical axis, which is the component frame's +z.
    Z,
}

/// A code ISO 10110-18 states per scope, for an explicit "no requirement" (§8).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NoRequirementCode {
    /// Code `0/`, stress birefringence.
    StressBirefringence,
    /// Code `1/`, bubbles and inclusions.
    Bubbles,
    /// Code `2/`, inhomogeneity.
    Inhomogeneity,
    /// Code `2/`, striae: the class, the wavefront class and the directions
    /// together, because they state one requirement.
    Striae,
}

/// Material-level tolerances: ISO 10110-2, -3, -4 and ISO 12123, plus
/// ISO 10110-18's raw-blank scope.
///
/// The imperfection fields of this block are the **finished part** scope, codes
/// `0/ 1/ 2/`, and they stay the finished part's when Part 18's other scopes are
/// stated. The raw blank is [`Self::blank`], codes `00/ 01/ 02/`; the finished
/// assembly is
/// [`ComponentTolerances::assembly_material`](super::tolerances::ComponentTolerances::assembly_material),
/// codes `10/ 11/ 12/`, and it exists at component level only.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BulkTolerances {
    /// The finished part's imperfections, flattened so their keys stay where
    /// they have always been: this block's JSON carries
    /// `stress_birefringence_nm_per_cm`, `bubbles`, `inhomogeneity_class`,
    /// `striae_class` and their Part 18 companions at its own level, not nested.
    #[serde(flatten)]
    pub imperfections: MaterialImperfections,
    /// Signed index melt tolerance, ISO 12123.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub delta_n: Option<f64>,
    /// Signed Abbe-number melt tolerance in percent, ISO 12123.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub delta_vd_pct: Option<f64>,
    /// Maximum spread of n_d within one delivery lot, dimensionless.
    ///
    /// It is a homogeneity of the delivery rather than of one part: a batch
    /// whose melts differ by more than this may not be mixed in one design. A
    /// catalogue tolerance step is a different way of stating it and is not
    /// modelled, because the step tables are manufacturer-specific.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lot_variation_n: Option<f64>,
    /// The same spread for the Abbe number, in percent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lot_variation_vd_pct: Option<f64>,
    /// The raw blank's imperfections, ISO 10110-18 codes `00/ 01/ 02/`.
    ///
    /// The blank is ground into the finished part, so the two scopes are two
    /// statements and neither overrides the other: a bubble allowed in the blank
    /// may be ground away, and a bubble allowed in the part is measured after.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub blank: Option<MaterialImperfections>,
}

/// Bubbles and inclusions class, ISO 10110-3, code 1/ N × A.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Bubbles {
    /// The number of maximum-grade bubbles permitted in the part, code 1/ N.
    ///
    /// A glass catalogue's bubbles-and-inclusions class counts bubbles per
    /// 100 cm³ of melt; that is a different measure, and it is not this field.
    pub count: u32,
    /// The grade number A, code 1/ A.
    ///
    /// Its square is the permitted area of one bubble in mm², so A is the square
    /// root of that area in mm. It is not a bubble diameter and not a maximum
    /// size: a grade of 0.1 permits 0.01 mm², about a 0.11 mm circle.
    pub grade_mm: f64,
}

/// One layer of an explicit coating stack.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CoatingLayer {
    /// Layer material.
    pub material: MediumRef,
    /// Physical thickness in nm.
    pub thickness_nm: f64,
}

/// A coating: a catalog name with an optional explicit fallback, or an
/// explicit stack.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(untagged, deny_unknown_fields)]
pub enum CoatingRef {
    /// A catalog name, with a stack to use if the catalog does not have it.
    Ref {
        /// Catalog name, for example `ar_bbar`.
        r#ref: String,
        /// Used when the catalog has no entry for `ref`.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        fallback: Option<CoatingFallback>,
    },
    /// A named stack with a catalogue restriction or permission to omit it.
    ExtendedRef {
        /// Coating name.
        r#ref: String,
        /// Restricts the search to this catalogue when present.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        catalogue: Option<String>,
        /// Used when the named stack cannot be found.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        fallback: Option<CoatingFallback>,
        /// Whether a miss without fallback can be traced as a bare surface.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        optional: Option<bool>,
    },
    /// An explicit stack.
    Stack {
        /// Layers, from the incident side.
        layers: Vec<CoatingLayer>,
    },
}

/// An explicit stack used when the catalog lacks the named coating.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CoatingFallback {
    /// Layers, from the incident side.
    pub layers: Vec<CoatingLayer>,
}

impl CoatingRef {
    /// The catalog name, if this coating is named.
    #[must_use]
    pub fn name(&self) -> Option<&str> {
        match self {
            Self::Ref { r#ref, .. } => Some(r#ref),
            Self::ExtendedRef { r#ref, .. } => Some(r#ref),
            Self::Stack { .. } => None,
        }
    }
}

/// A named reference feature. A centering tolerance is meaningless without one.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Datum {
    /// The axis of one surface of the component.
    SurfaceAxis {
        /// 0-based surface index.
        surface: usize,
    },
    /// The axis of the outer ground cylinder.
    OuterCylinder,
    /// The mechanical axis of a mount or cell.
    MechanicalAxis,
    /// The face the part seats against in its mount.
    MountFlange,
}

/// Named datums.
pub type Datums = BTreeMap<String, Datum>;

/// Manufacturing geometry the tracer never reads.
///
/// Tolerances live in [`ComponentTolerances`](super::tolerances::ComponentTolerances) and
/// [`SurfaceTolerances`](super::tolerances::SurfaceTolerances), so a diameter has exactly one
/// home. This block holds only what carries no tolerance meaning: the edge and the chamfer the
/// shop grinds, and the notes a drawing needs.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Fabrication {
    /// Edge profile after centering.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub edge: Option<EdgeProfile>,
    /// Edge chamfer.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub chamfer: Option<Chamfer>,
    /// Manufacturing notes for a drawing.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub notes: Vec<String>,
    /// Reserved escape hatch, kept verbatim.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub meta: Option<Meta>,
}

/// ISO 2768 general tolerance class.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum GeneralTolerance {
    /// Fine.
    #[serde(rename = "ISO 2768-f")]
    F,
    /// Medium.
    #[serde(rename = "ISO 2768-m")]
    M,
    /// Coarse.
    #[serde(rename = "ISO 2768-c")]
    C,
    /// Very coarse.
    #[serde(rename = "ISO 2768-v")]
    V,
}

/// How the cylindrical edge surface is finished, ISO 10110-1 and -9.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EdgeTexture {
    /// As the grinder leaves it.
    Ground,
    /// Ground on a finer wheel than [`Self::Ground`].
    FineGround,
    /// Polished, which is what a drawing calls out when the edge carries light.
    Polished,
}

/// Edge thickness of a finite part, with the finish and treatment a drawing
/// calls out for the cylindrical surface, ISO 10110-1 and -9.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EdgeProfile {
    /// Minimum edge thickness in mm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thickness_mm: Option<f64>,
    /// How the cylindrical edge surface is finished.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub texture: Option<EdgeTexture>,
    /// Whether the edge is blackened.
    #[serde(default, skip_serializing_if = "is_false")]
    pub blackened: bool,
    /// Free-text protective treatment of the edge, for example an oxide or a
    /// lacquer.
    ///
    /// This is a fabrication note, not a tolerance, so free text is right here:
    /// a shop writes "edge lacquer" or "chemically strengthened" and no number
    /// says the same thing.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub protective_treatment: Option<String>,
}

/// Chamfer of a finite part, ISO 10110-1.
///
/// The width is stated one way or the other: as the single number
/// [`Self::face_width_mm`], or as the range [`Self::face_width_range_mm`] that a
/// protective chamfer is drawn with. Exactly one of the two belongs here;
/// stating both, or neither, is error `E034`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Chamfer {
    /// Face width in mm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub face_width_mm: Option<f64>,
    /// The face width as `[min, max]` in mm, which is how a protective chamfer
    /// is drawn: a shop removes at least `min` and at most `max`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub face_width_range_mm: Option<[f64; 2]>,
    /// Angle in degrees; 45 when omitted.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub angle_deg: Option<f64>,
    /// Marks the chamfer as the protective one, which is the chamfer that keeps
    /// an edge from chipping, rather than a cosmetic break.
    #[serde(default, skip_serializing_if = "is_false")]
    pub protective: bool,
}

impl Chamfer {
    /// The width in mm: the stated one, or the low end of a stated range.
    ///
    /// A range says any width in it is acceptable, so the low end is what a
    /// geometric check may count on. `None` when neither form is stated, which
    /// is what `E034` reports.
    #[must_use]
    pub fn width_mm(&self) -> Option<f64> {
        self.face_width_mm.or(self.face_width_range_mm.map(|[min, _]| min))
    }

    /// Whether the width is stated exactly once, in one of its two forms.
    #[must_use]
    pub fn states_one_width(&self) -> bool {
        self.face_width_mm.is_some() ^ self.face_width_range_mm.is_some()
    }
}

/// A dimensional tolerance, symmetric when `minus` is absent.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PlusMinus {
    /// Upper deviation.
    pub plus: f64,
    /// Lower deviation; absent means `-plus`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub minus: Option<f64>,
    /// Free-text comment for a drawing.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub comment: Option<String>,
}

impl PlusMinus {
    /// The lower deviation, defaulting to `-plus`.
    #[must_use]
    pub fn minus_or_symmetric(&self) -> f64 {
        self.minus.unwrap_or(-self.plus)
    }
}

#[cfg(test)]
#[allow(clippy::expect_used, clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn conventions_default_to_the_mercury_e_line() {
        let c = Conventions::default();
        assert!((c.test_wavelength_nm - ISO_TEST_WAVELENGTH_NM).abs() < f64::EPSILON);
        assert!(c.test_wavelength_nm < HENE_TEST_WAVELENGTH_NM);
    }

    #[test]
    fn medium_ref_round_trips_a_catalog_name_with_tolerances() {
        let json = r#"{"ref":"N-BK7","tolerances":{"delta_n":0.00002}}"#;
        let medium: MediumRef = serde_json::from_str(json).expect("parses");
        assert_eq!(medium.name(), "N-BK7");
        match &medium {
            MediumRef::Ref { tolerances, .. } => {
                assert!(tolerances.is_some());
            }
            _ => panic!("expected a bare catalog reference"),
        }
        let again = serde_json::to_string(&medium).expect("serializes");
        let reparsed: MediumRef = serde_json::from_str(&again).expect("reparses");
        assert_eq!(reparsed, medium);
    }

    #[test]
    fn plus_minus_defaults_to_symmetric() {
        let t: PlusMinus = serde_json::from_str(r#"{"plus":0.05}"#).expect("parses");
        assert!((t.minus_or_symmetric() + 0.05).abs() < f64::EPSILON);
    }

    #[test]
    fn unknown_key_in_a_plain_struct_is_rejected() {
        let err = serde_json::from_str::<Fabrication>(r#"{"edge":{"thickness_mm":2},"edgez":1}"#)
            .expect_err("unknown keys must not be ignored");
        assert!(err.to_string().contains("unknown field"), "{err}");
    }

    #[test]
    fn the_material_scopes_keep_their_keys_flat() {
        let json = r#"{"ref":"N-BK7","tolerances":{
            "delta_n":0.00002,
            "stress_birefringence_nm_per_cm":10,
            "bubbles":{"count":2,"grade_mm":0.25},
            "striae_wavefront_class":2,
            "no_requirement":["inhomogeneity"],
            "lot_variation_n":0.00001,
            "blank":{"striae_class":3,"striae_directions":["z"]}}}"#;
        let medium: MediumRef = serde_json::from_str(json).expect("parses");
        let tolerances = medium.tolerances().expect("tolerances");
        assert_eq!(tolerances.imperfections.striae_wavefront_class, Some(2));
        assert_eq!(tolerances.lot_variation_n, Some(0.00001));
        let blank = tolerances.blank.as_ref().expect("the raw blank is stated");
        assert_eq!(blank.striae_class, Some(3));
        assert_eq!(blank.striae_directions, [StriaeDirection::Z]);

        // The finished part's codes stay at the block's own level: they are not nested under
        // the field that carries them, so a document written before the split still reads.
        let again = serde_json::to_string(&medium).expect("serializes");
        assert!(!again.contains("imperfections"), "{again}");
        assert!(again.contains(r#""stress_birefringence_nm_per_cm":10.0"#), "{again}");
        assert!(again.contains(r#""delta_n":0.00002"#), "{again}");
        // A flattened field is written where it is declared, so the keys keep the order they
        // had before the block was shared.
        let stress = again
            .find("stress_birefringence_nm_per_cm")
            .expect("the code is written");
        let delta = again.find("delta_n").expect("the melt tolerance is written");
        assert!(stress < delta, "{again}");
        let reparsed: MediumRef = serde_json::from_str(&again).expect("reparses");
        assert_eq!(reparsed, medium);
    }

    #[test]
    fn an_unknown_key_beside_a_flattened_material_block_is_rejected() {
        // A flattened struct is deserialized from whatever the outer one did not consume, so
        // unknown-key rejection has to cover both halves: this key belongs to neither.
        let err = serde_json::from_str::<BulkTolerances>(r#"{"delta_n":1.0,"edgez":2}"#)
            .expect_err("unknown keys must not be ignored");
        assert!(err.to_string().contains("unknown field"), "{err}");
        // Through a medium reference the untagged wrapper reports the miss in its own words,
        // because an untagged enum has no field of its own to name.
        assert!(
            serde_json::from_str::<MediumRef>(r#"{"ref":"N-BK7","tolerances":{"delta_n":1.0,"edgez":2}}"#).is_err()
        );
        // The part 18 additions reach the finished part's own level, because that is the scope
        // this block has always been.
        let stated: MediumRef =
            serde_json::from_str(r#"{"ref":"N-BK7","tolerances":{"striae_wavefront_class":2}}"#).expect("parses");
        assert_eq!(
            stated
                .tolerances()
                .expect("tolerances")
                .imperfections
                .striae_wavefront_class,
            Some(2)
        );
    }

    #[test]
    fn a_chamfer_states_its_width_once() {
        let fixed: Chamfer = serde_json::from_str(r#"{"face_width_mm":0.3,"angle_deg":45}"#).expect("parses");
        assert!(fixed.states_one_width());
        assert_eq!(fixed.width_mm(), Some(0.3));

        let range: Chamfer =
            serde_json::from_str(r#"{"face_width_range_mm":[0.2,0.5],"protective":true}"#).expect("parses");
        assert!(range.states_one_width());
        // A range means any width in it, so the low end is what a check may count on.
        assert_eq!(range.width_mm(), Some(0.2));
        assert!(range.protective);
        // Neither width is written as a null: the absent one is absent.
        let json = serde_json::to_string(&range).expect("serializes");
        assert!(!json.contains("face_width_mm"), "{json}");
        assert!(!json.contains("null"), "{json}");

        // Both or neither parses, and the loader is what reports E034.
        let both: Chamfer =
            serde_json::from_str(r#"{"face_width_mm":0.3,"face_width_range_mm":[0.2,0.5]}"#).expect("parses");
        assert!(!both.states_one_width());
        let neither: Chamfer = serde_json::from_str(r#"{"angle_deg":45}"#).expect("parses");
        assert!(!neither.states_one_width());
        assert_eq!(neither.width_mm(), None);
    }

    #[test]
    fn an_edge_carries_its_finish_and_treatment() {
        let edge: EdgeProfile = serde_json::from_str(
            r#"{"thickness_mm":2.5,"texture":"fine_ground","blackened":true,"protective_treatment":"edge lacquer"}"#,
        )
        .expect("parses");
        assert_eq!(edge.texture, Some(EdgeTexture::FineGround));
        assert!(edge.blackened);
        // An unset flag is not written at all, so no reader has to tell false from absent.
        let plain = EdgeProfile::default();
        let json = serde_json::to_string(&plain).expect("serializes");
        assert_eq!(json, "{}");
        assert!(serde_json::from_str::<EdgeProfile>(r#"{"texture":"satin"}"#).is_err());
    }
}
