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

/// Surface figure tolerances, ISO 10110-5.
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

/// Surface imperfections, ISO 10110-7.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Imperfections {
    /// Code `5/N`: maximum permitted count.
    pub count: u32,
    /// Code `5/` grade: maximum imperfection size in mm.
    pub grade_mm: f64,
    /// Code `5/C`: coating blemish allowance.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coating_blemish: Option<String>,
    /// Code `5/L`: long-scratch allowance.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub long_scratches: Option<String>,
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
    /// RMS roughness Ra in nm, when the shop states a number.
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
    /// Whether a power fringe count and a dimensional radius tolerance are both
    /// present, which ISO 10110-5 forbids because it double-counts radius error.
    #[must_use]
    pub fn double_counts_radius(&self) -> bool {
        self.radius_mm.is_some() && self.form.as_ref().and_then(|f| f.power_fringes).is_some()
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
    /// Outer diameter tolerance.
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
            serde_json::from_str(r#"{"radius_mm":{"plus":0.5},"form":{"power_fringes":3.0}}"#)
                .expect("parses");
        assert!(t.double_counts_radius());
        let ok: SurfaceTolerances = serde_json::from_str(
            r#"{"radius_mm":{"plus":0.5},"form":{"irregularity_fringes":0.5}}"#,
        )
        .expect("parses");
        assert!(!ok.double_counts_radius());
    }

    #[test]
    fn a_centering_tolerance_requires_a_datum() {
        let err = serde_json::from_str::<Centering>(r#"{"tilt_arcmin":2.0}"#)
            .expect_err("datum_ref is required");
        assert!(err.to_string().contains("datum_ref"), "{err}");
    }
}
