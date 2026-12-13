//! ISO 10110 tolerances as structured numbers.
//!
//! A drawing exporter formats the canonical callouts (`3/3(0.5)`, `4/2'`,
//! `5/3x0.16`) from these fields; a tolerancing engine perturbs geometry from
//! the same fields. Storing the drawing string instead would leave the engine
//! parsing free text, which is why none of these types has a `callout` field.

use serde::{Deserialize, Serialize};

use super::common::PlusMinus;

/// The standard a tolerance block follows.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum TolerancingStandard {
    /// ISO 10110.
    #[serde(rename = "ISO 10110")]
    Iso10110,
}

/// Whether the ISO 10110-11 defaults apply to values the document leaves
/// untoleranced.
///
/// ISO 10110-1:2019 no longer applies the general tolerances implicitly, so
/// absent means "no requirement" and a tolerancing engine must not fill the gap
/// with the Part 11 table. This is the value that says it may.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum UntolerancedStandard {
    /// The ISO 10110-11 default tolerances apply to every untoleranced value.
    #[serde(rename = "ISO 10110-11")]
    Iso10110Part11,
}

/// Surface figure tolerances, ISO 10110-5.
///
/// Each code is stated either in fringes at a test wavelength or as a
/// peak-to-valley surface height in nm, never both; the loader reports a pair as
/// `E029`. Nanometres are the preferred unit from the 2015 edition on, and
/// fringes are admissible only when a wavelength is stated.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FormTolerances {
    /// Code A: peak-to-valley power in fringes at the test wavelength.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub power_fringes: Option<f64>,
    /// Code B: irregularity in fringes.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub irregularity_fringes: Option<f64>,
    /// Code C: rotational-symmetric irregularity in fringes.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rot_sym_fringes: Option<f64>,
    /// Code A: peak-to-valley power as a surface height in nm.
    ///
    /// One fringe of surface height is half a wavelength, so this is
    /// [`Self::power_fringes`] times half the test wavelength. Forbidden next to
    /// a [`SurfaceTolerances::radius_mm`] tolerance exactly as the fringe count
    /// is, because both count the same radius error.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub power_nm: Option<f64>,
    /// Code B: peak-to-valley irregularity as a surface height in nm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub irregularity_nm: Option<f64>,
    /// Code C: peak-to-valley rotational-symmetric irregularity, in nm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rot_sym_nm: Option<f64>,
    /// RMS total in nm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rms_t_nm: Option<f64>,
    /// RMS irregularity in nm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rms_i_nm: Option<f64>,
    /// RMS asymmetry in nm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rms_a_nm: Option<f64>,
    /// Test wavelength for these fringes in nm; overrides the document's.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub test_wavelength_nm: Option<f64>,
}

/// Each ISO 10110-5 code as a peak-to-valley surface height in nm.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct FormInNanometres {
    /// Code A, power, in nm.
    pub power_nm: Option<f64>,
    /// Code B, irregularity, in nm.
    pub irregularity_nm: Option<f64>,
    /// Code C, rotational-symmetric irregularity, in nm.
    pub rot_sym_nm: Option<f64>,
}

impl FormTolerances {
    /// Each code as a peak-to-valley surface height in nm.
    ///
    /// A field already in nm is returned as written. A fringe count is converted
    /// with `fringes × test_wavelength_nm / 2`, because one fringe of surface
    /// height is half a wavelength — pass the wavelength that governs this
    /// surface, which is [`Self::test_wavelength_nm`] when set and the document's
    /// [`Conventions::test_wavelength_nm`](super::common::Conventions::test_wavelength_nm)
    /// otherwise. A code the tolerances leave unstated stays `None`; a mixed form
    /// (one code in fringes, another in nm) converts only the fringe codes.
    #[must_use]
    pub fn in_nanometres(&self, test_wavelength_nm: f64) -> FormInNanometres {
        let fringe_nm = |fringes: Option<f64>| fringes.map(|fringes| fringes * test_wavelength_nm / 2.0);
        FormInNanometres {
            power_nm: self.power_nm.or_else(|| fringe_nm(self.power_fringes)),
            irregularity_nm: self.irregularity_nm.or_else(|| fringe_nm(self.irregularity_fringes)),
            rot_sym_nm: self.rot_sym_nm.or_else(|| fringe_nm(self.rot_sym_fringes)),
        }
    }
}

/// Centering tolerance, ISO 10110-6. Always referenced to a named datum.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Centering {
    /// Code `4/α`: angular error in arcminutes.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tilt_arcmin: Option<f64>,
    /// Code `4/L`: lateral error in mm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub decenter_mm: Option<f64>,
    /// Key into the document's datums map.
    pub datum_ref: String,
}

/// One imperfection allowance, ISO 10110-7 codes `5/C` and `5/L`.
///
/// A drawing states these as a count and a grade, like `5/ N × A` itself, so the
/// structured form is what a tolerance engine reads. The free-text form predates
/// it: it loads for one release and the validator reports warning `W012`, after
/// which it is an error.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum ImperfectionAllowance {
    /// A count and a grade, as structured numbers.
    Graded {
        /// How many of the maximum grade are permitted.
        count: u32,
        /// The grade in mm. For a coating blemish (`5/C`) it is the grade number
        /// A, the square root of the permitted blemish area; for a long scratch
        /// (`5/L`) it is the maximum scratch width.
        grade_mm: f64,
    },
    /// The free-text form. Deprecated: reported as `W012` and removed next release.
    Legacy(String),
}

/// Surface imperfections, ISO 10110-7, code `5/`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Imperfections {
    /// Code `5/N`: the maximum number of permitted imperfections.
    pub count: u32,
    /// Code `5/` grade: the grade number A.
    ///
    /// A² is the permitted imperfection area in mm², so A is the square root of
    /// that area in mm. It is not a maximum imperfection size and not a
    /// diameter.
    pub grade_mm: f64,
    /// Code `5/C`: coating blemish allowance.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coating_blemish: Option<ImperfectionAllowance>,
    /// Code `5/L`: long-scratch allowance.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub long_scratches: Option<ImperfectionAllowance>,
    /// Code `5/E`: permitted edge chips in mm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub edge_chips_mm: Option<f64>,
}

/// Surface texture grade, ISO 10110-8.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum TextureGrade {
    /// P1.
    #[serde(rename = "P1")]
    P1,
    /// P2.
    #[serde(rename = "P2")]
    P2,
    /// P3.
    #[serde(rename = "P3")]
    P3,
    /// P4.
    #[serde(rename = "P4")]
    P4,
    /// G, ground only.
    #[serde(rename = "G")]
    G,
}

/// Surface texture, ISO 10110-8.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Texture {
    /// Grade, when the shop states one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub grade: Option<TextureGrade>,
    /// RMS roughness Rq in nm, when the shop states a number.
    ///
    /// Rq is the root-mean-square surface height; Ra, the arithmetic mean
    /// roughness, is a different quantity and the two are not interchangeable.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rq_nm: Option<f64>,
}

/// Laser-induced damage threshold, ISO 10110-17.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Lidt {
    /// Continuous-wave or pulsed.
    pub mode: LidtMode,
    /// Threshold value, in `unit`.
    pub value: f64,
    /// Unit of `value`.
    pub unit: LidtUnit,
    /// Wavelength the threshold was measured at, in nm.
    pub wavelength_nm: f64,
    /// Pulse duration in ns; required for `pulsed`, forbidden for `cw`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pulse_ns: Option<f64>,
}

/// Continuous-wave or pulsed LIDT.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LidtMode {
    /// Continuous wave.
    Cw,
    /// Pulsed.
    Pulsed,
}

/// Unit of a LIDT value.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum LidtUnit {
    /// Watts per square centimetre.
    #[serde(rename = "W/cm2")]
    WattPerCm2,
    /// Joules per square centimetre.
    #[serde(rename = "J/cm2")]
    JoulePerCm2,
    /// Milliwatts.
    #[serde(rename = "mW")]
    Milliwatt,
    /// Millijoules.
    #[serde(rename = "mJ")]
    Millijoule,
}

/// Everything ISO 10110 says about one surface.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SurfaceTolerances {
    /// The standard followed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub standard: Option<TolerancingStandard>,
    /// Axial distance to the next surface.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub to_next_mm: Option<PlusMinus>,
    /// Radius tolerance. Mutually exclusive with a power fringe count.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radius_mm: Option<PlusMinus>,
    /// Figure tolerance.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub form: Option<FormTolerances>,
    /// Centering tolerance.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub centering: Option<Centering>,
    /// Imperfections.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub imperfections: Option<Imperfections>,
    /// Texture.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub texture: Option<Texture>,
    /// Laser damage threshold.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lidt: Option<Lidt>,
}

impl SurfaceTolerances {
    /// Whether a power specification and a dimensional radius tolerance are both
    /// present, which ISO 10110-5 forbids because it double-counts radius error.
    ///
    /// Either unit counts: a peak-to-valley power in nm states the same radius
    /// error as the fringe count does.
    #[must_use]
    pub fn double_counts_radius(&self) -> bool {
        let power = self
            .form
            .is_some_and(|form| form.power_fringes.is_some() || form.power_nm.is_some());
        self.radius_mm.is_some() && power
    }
}

/// Component-level mechanical tolerances: ISO 10110-11 plus ISO 2768.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ComponentTolerances {
    /// The standard followed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub standard: Option<TolerancingStandard>,
    /// ISO 2768 general class for untoleranced features.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub general_mechanical: Option<super::common::GeneralTolerance>,
    /// States that the ISO 10110-11 defaults apply to every value this document
    /// leaves untoleranced.
    ///
    /// Absent means they do not: since ISO 10110-1:2019 the defaults hold only
    /// when the drawing invokes them, so a tolerancing engine must read a missing
    /// value as "no requirement" rather than fill it from the Part 11 table.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub untoleranced: Option<UntolerancedStandard>,
    /// Outer diameter tolerance. It applies to the component's
    /// [`outline`](super::component::ComponentDocument::outline), which is the
    /// nominal value it tolerances.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub diameter_mm: Option<PlusMinus>,
    /// Center thickness tolerance.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub center_thickness_mm: Option<PlusMinus>,
}

#[cfg(test)]
#[allow(clippy::expect_used, clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn power_fringes_and_radius_tolerance_are_detected_as_double_counting() {
        let t: SurfaceTolerances =
            serde_json::from_str(r#"{"radius_mm":{"plus":0.5},"form":{"power_fringes":3.0}}"#).expect("parses");
        assert!(t.double_counts_radius());
        let ok: SurfaceTolerances =
            serde_json::from_str(r#"{"radius_mm":{"plus":0.5},"form":{"irregularity_fringes":0.5}}"#).expect("parses");
        assert!(!ok.double_counts_radius());
        // A power stated in nm is the same radius error as a fringe count, so it
        // double-counts the radius tolerance too.
        let nm: SurfaceTolerances =
            serde_json::from_str(r#"{"radius_mm":{"plus":0.5},"form":{"power_nm":820.0}}"#).expect("parses");
        assert!(nm.double_counts_radius());
        let other: SurfaceTolerances =
            serde_json::from_str(r#"{"radius_mm":{"plus":0.5},"form":{"irregularity_nm":6.3}}"#).expect("parses");
        assert!(!other.double_counts_radius());
    }

    #[test]
    fn a_form_tolerance_reports_each_code_in_nanometres() {
        let fringes: FormTolerances =
            serde_json::from_str(r#"{"power_fringes":3.0,"irregularity_fringes":0.5,"rot_sym_fringes":0.25}"#)
                .expect("parses");
        let nm = fringes.in_nanometres(546.07);
        // One fringe of surface height is half a wavelength.
        assert!((nm.power_nm.expect("code A") - 3.0 * 546.07 / 2.0).abs() < 1e-9);
        assert!((nm.irregularity_nm.expect("code B") - 0.5 * 546.07 / 2.0).abs() < 1e-9);
        assert!((nm.rot_sym_nm.expect("code C") - 0.25 * 546.07 / 2.0).abs() < 1e-9);

        let stated: FormTolerances =
            serde_json::from_str(r#"{"power_nm":819.105,"irregularity_nm":136.5175,"rot_sym_nm":68.25875}"#)
                .expect("parses");
        let nm = stated.in_nanometres(632.8);
        // A value already in nm does not depend on the test wavelength.
        assert!((nm.power_nm.expect("code A") - 819.105).abs() < 1e-9);
        assert!((nm.irregularity_nm.expect("code B") - 136.5175).abs() < 1e-9);
        assert!((nm.rot_sym_nm.expect("code C") - 68.25875).abs() < 1e-9);

        let unstated = FormTolerances::default().in_nanometres(546.07);
        assert_eq!(unstated, FormInNanometres::default());
    }

    #[test]
    fn an_imperfection_allowance_takes_a_grade_or_the_legacy_string() {
        let structured: Imperfections =
            serde_json::from_str(r#"{"count":3,"grade_mm":0.16,"long_scratches":{"count":2,"grade_mm":0.25}}"#)
                .expect("parses");
        assert_eq!(
            structured.long_scratches,
            Some(ImperfectionAllowance::Graded {
                count: 2,
                grade_mm: 0.25
            })
        );
        let legacy: Imperfections =
            serde_json::from_str(r#"{"count":3,"grade_mm":0.16,"coating_blemish":"4 x 0.1"}"#).expect("parses");
        assert_eq!(
            legacy.coating_blemish,
            Some(ImperfectionAllowance::Legacy("4 x 0.1".to_owned()))
        );
        // The structured form is what serializes back out.
        let again = serde_json::to_string(&structured).expect("serializes");
        assert!(
            again.contains(r#""long_scratches":{"count":2,"grade_mm":0.25}"#),
            "{again}"
        );
    }

    #[test]
    fn a_centering_tolerance_requires_a_datum() {
        let err = serde_json::from_str::<Centering>(r#"{"tilt_arcmin":2.0}"#).expect_err("datum_ref is required");
        assert!(err.to_string().contains("datum_ref"), "{err}");
    }

    #[test]
    fn the_untoleranced_field_has_one_accepted_value() {
        let t: ComponentTolerances = serde_json::from_str(r#"{"untoleranced":"ISO 10110-11"}"#).expect("parses");
        assert_eq!(t.untoleranced, Some(UntolerancedStandard::Iso10110Part11));
        assert!(serde_json::from_str::<ComponentTolerances>(r#"{"untoleranced":"ISO 2768-m"}"#).is_err());
    }
}
