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
}

/// Material-level tolerances: ISO 10110-2, -3, -4 and ISO 12123.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BulkTolerances {
    /// ISO 10110-2 stress birefringence in nm/cm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stress_birefringence_nm_per_cm: Option<f64>,
    /// ISO 10110-3 bubbles and inclusions.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bubbles: Option<Bubbles>,
    /// ISO 10110-4 inhomogeneity class, 0–5.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inhomogeneity_class: Option<u8>,
    /// ISO 10110-4 striae class, 1–5.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub striae_class: Option<u8>,
    /// Signed index melt tolerance, ISO 12123.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub delta_n: Option<f64>,
    /// Signed Abbe-number melt tolerance in percent, ISO 12123.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub delta_vd_pct: Option<f64>,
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

/// Edge thickness of a finite part.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EdgeProfile {
    /// Minimum edge thickness in mm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thickness_mm: Option<f64>,
}

/// Chamfer of a finite part.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Chamfer {
    /// Face width in mm.
    pub face_width_mm: f64,
    /// Angle in degrees; 45 when omitted.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub angle_deg: Option<f64>,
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
}
