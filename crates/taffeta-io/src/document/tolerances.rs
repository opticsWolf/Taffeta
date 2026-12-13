//! ISO 10110 tolerances as structured numbers.
//!
//! A drawing exporter formats the canonical callouts (`3/3(0.5)`, `4/2'`,
//! `5/3x0.16`) from these fields; a tolerancing engine perturbs geometry from
//! the same fields. Storing the drawing string instead would leave the engine
//! parsing free text, which is why none of these types has a `callout` field.

use serde::{Deserialize, Serialize};

use super::common::{MaterialImperfections, PlusMinus, is_false};
use super::component::ShapeSpec;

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

/// The area a tolerance applies over, when that is not the surface's clear
/// aperture, ISO 10110-1 §5.6, -5 §5.2.6 and §5.2.7, -7, and -14 §5.3 and §5.4.
///
/// A drawing states one of two forms and never both:
///
/// - an explicit `shape` in surface-local x/y, optionally moved by
///   `decenter_mm` — "the tolerance holds within this region";
/// - a `subaperture_diameter_mm`, a circular patch of that diameter. With
///   `all_subapertures: true` the tolerance holds in every subaperture of that
///   size inside Ø_e ("any 10 mm"); with it false or absent it holds in one
///   patch, centred on the surface axis unless `decenter_mm` moves it.
///
/// Both forms are fields of one struct rather than variants of an enum, because
/// the loader has to be able to *report* a document that states both or
/// neither: an untagged enum would refuse it at parse time with no code and no
/// message. `states_one_form` is the rule, and error `E036` is what reports it.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TestArea {
    /// An explicit region in surface-local x/y.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub shape: Option<ShapeSpec>,
    /// The diameter of a circular subaperture in mm; greater than zero.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub subaperture_diameter_mm: Option<f64>,
    /// Whether the subaperture form holds in every subaperture of that size
    /// inside Ø_e. It belongs to the subaperture form only, so it is meaningless
    /// beside `shape`.
    #[serde(default, skip_serializing_if = "is_false")]
    pub all_subapertures: bool,
    /// Where the region sits, as `[x, y]` in mm, for either form. Absent means
    /// the surface axis.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub decenter_mm: Option<[f64; 2]>,
}

impl TestArea {
    /// Whether the block states exactly one of its two forms, as ISO 10110
    /// requires: a `shape` or a `subaperture_diameter_mm`, not both and not
    /// neither.
    #[must_use]
    pub fn states_one_form(&self) -> bool {
        self.shape.is_some() != self.subaperture_diameter_mm.is_some()
    }

    /// The `[diameter, centre]` of the subaperture form, in mm, so a caller can
    /// treat it as a circle without knowing which form the document used.
    #[must_use]
    pub fn subaperture(&self) -> Option<(f64, [f64; 2])> {
        self.subaperture_diameter_mm
            .map(|diameter| (diameter, self.decenter_mm.unwrap_or([0.0, 0.0])))
    }
}

/// Surface figure tolerances, ISO 10110-5.
///
/// Each code is stated either in fringes at a test wavelength or as a
/// peak-to-valley surface height in nm, never both; the loader reports a pair as
/// `E029`. Nanometres are the preferred unit from the 2015 edition on, and
/// fringes are admissible only when a wavelength is stated.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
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
    /// The area the figure tolerance applies over, when it is not Ø_e.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub area: Option<TestArea>,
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
    /// The area the allowance is inspected over, when it is not Ø_e.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub area: Option<TestArea>,
}

/// Unit of a slope deviation, ISO 10110-5.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SlopeUnit {
    /// Microradians.
    #[serde(rename = "urad")]
    Microradian,
    /// Milliradians.
    #[serde(rename = "mrad")]
    Milliradian,
    /// Arcminutes.
    #[serde(rename = "arcmin")]
    Arcminute,
    /// Arcseconds.
    #[serde(rename = "arcsec")]
    Arcsecond,
}

impl SlopeUnit {
    /// The unit as a drawing or a message writes it: `urad`, `mrad`, `arcmin` or
    /// `arcsec`, which is also the JSON spelling.
    #[must_use]
    pub fn symbol(self) -> &'static str {
        match self {
            Self::Microradian => "urad",
            Self::Milliradian => "mrad",
            Self::Arcminute => "arcmin",
            Self::Arcsecond => "arcsec",
        }
    }

    /// How many microradians one of this unit is.
    #[must_use]
    pub fn microradians(self) -> f64 {
        match self {
            Self::Microradian => 1.0,
            Self::Milliradian => 1_000.0,
            // 1 rad = 180/pi degrees, so a minute is pi/180/60 rad.
            Self::Arcminute => std::f64::consts::PI / 180.0 / 60.0 * 1e6,
            Self::Arcsecond => std::f64::consts::PI / 180.0 / 3600.0 * 1e6,
        }
    }
}

/// How a slope tolerance is evaluated, ISO 10110-5.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum SlopeEvaluation {
    /// A 1-D profile scan, the form the 2015 edition states.
    #[default]
    #[serde(rename = "1d")]
    Profile,
    /// Circular subpupils, the 2-D form the 2026 edition adds.
    #[serde(rename = "2d")]
    CircularSubpupils,
}

/// A slope tolerance, ISO 10110-5: how steeply the surface may deviate from its
/// nominal figure over a stated sampling length.
///
/// It is a separate callout from `form`, not another way of stating one: `3/`
/// bounds the height error and this bounds its gradient. At least one of `peak`
/// and `rms` is stated, both in `unit`; the sampling length, and the interval
/// when the drawing gives one, say how the figure was taken.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SlopeTolerances {
    /// Maximum slope deviation, in `unit`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub peak: Option<f64>,
    /// rms slope deviation, in `unit`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rms: Option<f64>,
    /// The unit `peak` and `rms` are stated in.
    pub unit: SlopeUnit,
    /// The length one slope value is taken over, in mm; greater than zero.
    pub sampling_length_mm: f64,
    /// The spacing between samples, in mm, when the drawing states one: greater
    /// than zero and shorter than the sampling length.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sampling_interval_mm: Option<f64>,
    /// A profile scan or the 2026 edition's circular subpupils.
    #[serde(default)]
    pub evaluation: SlopeEvaluation,
    /// The area the tolerance applies over, when it is not Ø_e.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub area: Option<TestArea>,
}

/// A slope tolerance with both values in microradians.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct SlopeInMicroradians {
    /// Maximum slope deviation in µrad.
    pub peak_urad: Option<f64>,
    /// rms slope deviation in µrad.
    pub rms_urad: Option<f64>,
}

impl SlopeTolerances {
    /// `peak` and `rms` in µrad, whatever unit the block states.
    ///
    /// A value the tolerance leaves unstated stays `None`. This is the form an
    /// analysis compares a measured slope against, because a slope in arcseconds
    /// and a ray-trace slope in radians are otherwise two numbers that look
    /// alike.
    #[must_use]
    pub fn in_microradians(&self) -> SlopeInMicroradians {
        let scale = self.unit.microradians();
        SlopeInMicroradians {
            peak_urad: self.peak.map(|peak| peak * scale),
            rms_urad: self.rms.map(|rms| rms * scale),
        }
    }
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

/// How a roughness value was taken, ISO 10110-8.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum RoughnessParameter {
    /// Root-mean-square profile height Rq: the default for an optical surface,
    /// and the quantity the deprecated `texture.rq_nm` aliases.
    Rq,
    /// Arithmetic mean profile height Ra.
    Ra,
    /// Root-mean-square area height Sq.
    Sq,
    /// Arithmetic mean area height Sa.
    Sa,
}

/// The spatial-frequency limits a texture value covers, in 1/mm.
///
/// `[f_min, f_max]` with `0 ≤ f_min < f_max`; the loader reports anything else
/// as `E032`. Two roughness values taken over different bands are not
/// comparable, which is why the band exists and why a value without one is
/// readable but not checkable.
pub type BandPerMm = [f64; 2];

/// Whether a band is `0 ≤ f_min < f_max`, as ISO 10110-8 states it, so that
/// `E032` reports the rest.
#[must_use]
pub(crate) fn band_is_ordered(band: BandPerMm) -> bool {
    band[0] >= 0.0 && band[0] < band[1]
}

/// A roughness limit, ISO 10110-8.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Roughness {
    /// Which roughness the value is.
    pub parameter: RoughnessParameter,
    /// The limit in nm.
    pub value_nm: f64,
    /// The band the limit is measured over, in 1/mm.
    ///
    /// Optional, and recommended: a roughness without a band cannot be checked
    /// against a measurement taken over another.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub band_per_mm: Option<BandPerMm>,
}

/// An rms waviness limit, ISO 10110-8: the mid-spatial-frequency counterpart of
/// a roughness, over its own band.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Waviness {
    /// The rms limit in nm.
    pub value_nm: f64,
    /// The band the limit is measured over, in 1/mm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub band_per_mm: Option<BandPerMm>,
}

/// Whether a PSD limit is for a profile or an area, ISO 10110-8.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PsdKind {
    /// A line profile, whose PSD is in nm²·mm.
    Line,
    /// An area, whose PSD is in nm²·mm².
    Area,
}

/// A power-spectral-density limit, ISO 10110-8: `PSD(f) < a / f^b` over a band.
///
/// `f` is in 1/mm. The PSD is in nm²·mm for a [`PsdKind::Line`] profile and
/// nm²·mm² for an [`PsdKind::Area`], so the unit of `a` follows from the stated
/// kind and `b`: it is the PSD's unit times `(1/mm)^b`, which is
/// `nm²·mm^(1-b)` for a line and `nm²·mm^(2-b)` for an area.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PsdLimit {
    /// Line profile or area.
    pub kind: PsdKind,
    /// The coefficient A of the limit.
    pub a: f64,
    /// The exponent B of the limit.
    pub b: f64,
    /// The band the limit is stated over, in 1/mm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub band_per_mm: Option<BandPerMm>,
}

/// An rms slope limit, ISO 10110-8.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RmsSlope {
    /// The limit in µrad.
    pub value: f64,
    /// Whether the limit is the areal SΔq: an area measurement rather than the
    /// profile Rdq, which is what an absent or `false` flag means.
    #[serde(default, skip_serializing_if = "is_false")]
    pub areal: bool,
    /// The band the limit is stated over, in 1/mm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub band_per_mm: Option<BandPerMm>,
}

/// Lay of the tool marks, ISO 10110-8, which reuses the ISO 1302 symbols.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Lay {
    /// Marks parallel to the plane of projection of the surface.
    Parallel,
    /// Marks perpendicular to it.
    Perpendicular,
    /// Crossed in two directions.
    Crossed,
    /// Crossed in several directions.
    Multidirectional,
    /// Roughly circular about the surface centre.
    Circular,
    /// Roughly radial from the surface centre.
    Radial,
    /// Particulate, non-directional.
    Particulate,
}

/// Surface texture, ISO 10110-8.
///
/// A grade is a callout on its own — `P1`–`P4` for a polished surface, `G` for a
/// matt one — and a shop that states numbers instead states a
/// [`Roughness`]. Both may be present: `G` with a roughness is how a ground
/// surface with a stated limit is drawn.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Texture {
    /// Grade, when the shop states one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub grade: Option<TextureGrade>,
    /// RMS roughness Rq in nm.
    ///
    /// Deprecated alias of `roughness: {"parameter": "Rq", "value_nm": …}`, kept
    /// for one release so documents written before the roughness block keep
    /// reading. It states no band, which is what makes it weaker than the block
    /// it aliases. Using it is warning `W013`; using it together with
    /// [`Self::roughness`] is error `E033`. Rq is the root-mean-square surface
    /// height, not Ra, the arithmetic mean.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rq_nm: Option<f64>,
    /// The roughness limit and the band it holds over.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub roughness: Option<Roughness>,
    /// The rms waviness limit and its band.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub waviness: Option<Waviness>,
    /// The PSD limit and its band.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub psd: Option<PsdLimit>,
    /// The rms slope limit, profile or areal.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rms_slope_urad: Option<RmsSlope>,
    /// The lay of the tool marks.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lay: Option<Lay>,
}

impl Texture {
    /// The Rq roughness in nm, from the structured block or from the deprecated
    /// alias, so a caller need not know which form the document uses.
    ///
    /// A `roughness` block that states Ra, Sq or Sa is a different quantity and
    /// is not returned here: this reads Rq, and `E033` keeps a document from
    /// stating both forms at once.
    #[must_use]
    pub fn roughness_rq_nm(&self) -> Option<f64> {
        let stated = self
            .roughness
            .filter(|roughness| roughness.parameter == RoughnessParameter::Rq)
            .map(|roughness| roughness.value_nm);
        stated.or(self.rq_nm)
    }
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

/// Whether a wavefront test is single or double pass, ISO 10110-14.
///
/// A shop often tests a mirror in autocollimation, which passes the wavefront
/// through the system twice. Format 1 stores the value the drawing specifies and
/// never converts between the two: `pass` says which one that is.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum WavefrontPass {
    /// One pass, the default.
    #[default]
    Single,
    /// Two passes, so the measured deformation is twice the specified one.
    Double,
}

/// A field angle in degrees, for an object point at infinity.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FieldAngle {
    /// The angle `[x, y]` in degrees.
    pub field_angle_deg: [f64; 2],
}

/// Where the test wavefront comes from, ISO 10110-14 §5.3: exactly one of a
/// collimated input and a finite object point.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum ObjectPoint {
    /// A collimated input, stated as the field angle it arrives at.
    AtInfinity {
        /// The field angle.
        at_infinity: FieldAngle,
    },
    /// A finite object point `[x, y, z]` in mm, in the component or assembly
    /// frame.
    Position {
        /// The point in mm.
        position_mm: [f64; 3],
    },
}

/// Where the test wavefront is evaluated, ISO 10110-14 §5.3.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ImagePoint {
    /// The point `[x, y, z]` in mm, in the component or assembly frame.
    pub position_mm: [f64; 3],
}

/// One target Zernike coefficient, in nm of wavefront.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TargetZernikeNm {
    /// 1-based Noll index.
    pub noll: usize,
    /// The design coefficient in nm of wavefront.
    pub coefficient_nm: f64,
}

/// Wavefront deformation, ISO 10110-14, code `13/`.
///
/// The values are **wavefront**, not surface height. One reflection doubles the
/// surface error it sees, so a 100 nm surface irregularity shows as 200 nm of
/// wavefront and [`FormTolerances`] would state the 100. Keep the two apart:
/// `form` describes the surface, this describes the wave that leaves it.
///
/// At least one of the six value codes is stated: `power_nm` (A),
/// `irregularity_nm` (B), `rot_sym_nm` (C), and the RMS forms `rms_t_nm`,
/// `rms_i_nm` and `rms_a_nm`. Everything else here says how the figure is
/// measured, not how large it may be.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct WavefrontTolerances {
    /// The test wavelength in nm; greater than zero.
    pub wavelength_nm: f64,
    /// Whether the requirement is for a single or a double pass.
    #[serde(default)]
    pub pass: WavefrontPass,
    /// Code A: peak-to-valley power, in nm of wavefront.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub power_nm: Option<f64>,
    /// Code B: peak-to-valley irregularity, in nm of wavefront.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub irregularity_nm: Option<f64>,
    /// Code C: peak-to-valley rotational-symmetric irregularity, in nm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rot_sym_nm: Option<f64>,
    /// RMS total, in nm of wavefront.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rms_t_nm: Option<f64>,
    /// RMS irregularity, in nm of wavefront.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rms_i_nm: Option<f64>,
    /// RMS asymmetry, in nm of wavefront.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rms_a_nm: Option<f64>,
    /// The area the requirement holds over, when it is not Ø_e.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub area: Option<TestArea>,
    /// The object point the test uses.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub object_point: Option<ObjectPoint>,
    /// The image point the test evaluates at.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub image_point: Option<ImagePoint>,
    /// The design's own Zernike residual, in nm of wavefront, which the
    /// measurement subtracts before the numbers above are compared with it.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub target_zernike_nm: Vec<TargetZernikeNm>,
}

impl WavefrontTolerances {
    /// Whether any of the six value codes is stated.
    #[must_use]
    pub fn states_a_value(&self) -> bool {
        self.power_nm.is_some()
            || self.irregularity_nm.is_some()
            || self.rot_sym_nm.is_some()
            || self.rms_t_nm.is_some()
            || self.rms_i_nm.is_some()
            || self.rms_a_nm.is_some()
    }

    /// The first Noll index stated more than once, if any.
    ///
    /// A coefficient table names each term once: two coefficients for one term
    /// are two values for one number. The schema cannot express that —
    /// `uniqueItems` compares whole objects — so this is the loader's check, and
    /// error `E040` reports it.
    #[must_use]
    pub fn duplicate_noll(&self) -> Option<usize> {
        let mut seen = std::collections::BTreeSet::new();
        self.target_zernike_nm
            .iter()
            .map(|term| term.noll)
            .find(|noll| !seen.insert(*noll))
    }
}

/// What a coating is for, ISO 10110-9.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CoatingFunction {
    /// Antireflection.
    Antireflection,
    /// High reflection.
    HighReflection,
    /// A beam splitter.
    BeamSplitter,
    /// A filter.
    Filter,
    /// A polarizer.
    Polarizer,
    /// A protective coating.
    Protective,
    /// Something the list does not name.
    Other,
}

/// The quantity a coating requirement limits, ISO 10110-9.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CoatingQuantity {
    /// Reflectance.
    #[serde(rename = "R")]
    Reflectance,
    /// Transmittance.
    #[serde(rename = "T")]
    Transmittance,
    /// Absorptance.
    #[serde(rename = "A")]
    Absorptance,
}

/// How a coating requirement limits its quantity, ISO 10110-9.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CoatingLimit {
    /// No value in the band may exceed it.
    Max,
    /// No value in the band may fall below it.
    Min,
    /// The mean over the band must not exceed it.
    AverageMax,
    /// The mean over the band must not fall below it.
    AverageMin,
}

/// The polarization a coating requirement is stated for, ISO 10110-9.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Polarization {
    /// Perpendicular to the plane of incidence.
    #[serde(rename = "s")]
    S,
    /// Parallel to the plane of incidence.
    #[serde(rename = "p")]
    P,
    /// Unpolarized, or the mean of the two.
    #[default]
    #[serde(rename = "average")]
    Average,
}

/// One numeric requirement of a coating, ISO 10110-9.
///
/// `value_pct` is a percentage, which is how a drawing states `R < 0.5 %`, over
/// `band_nm` at `aoi_deg`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CoatingRequirement {
    /// Reflectance, transmittance or absorptance.
    pub quantity: CoatingQuantity,
    /// Whether the limit is a maximum, a minimum or one of their averages.
    pub limit: CoatingLimit,
    /// The limit in percent, from 0 to 100.
    pub value_pct: f64,
    /// The wavelength band `[min, max]` in nm, both above zero. Equal ends mean a
    /// single line.
    pub band_nm: [f64; 2],
    /// The angle of incidence in degrees, from 0 up to but not including 90.
    #[serde(default)]
    pub aoi_deg: f64,
    /// The polarization the requirement holds for.
    #[serde(default)]
    pub polarization: Polarization,
}

impl CoatingRequirement {
    /// Whether a band is `0 < min ≤ max`, which is what ISO 10110-9 allows; equal
    /// ends are a single line rather than an empty band.
    #[must_use]
    pub fn band_is_ordered(band: [f64; 2]) -> bool {
        band[0] > 0.0 && band[0] <= band[1]
    }
}

/// What a drawing requires of a coating, ISO 10110-9:2016.
///
/// It is not the stack. `coating` names the design that is to be deposited; this
/// says what the drawing holds it to, so a catalogue stack and a requirement can
/// be checked against each other without either being derived from the other. No
/// code evaluates a stack against this block in version 1; the coating LUT is
/// where that check goes.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CoatingSpec {
    /// What the coating is for.
    pub function: CoatingFunction,
    /// The numeric requirements; at least one.
    pub requirements: Vec<CoatingRequirement>,
    /// The area the coating covers, when it is not all of Ø_e.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub area: Option<TestArea>,
    /// The coating's own imperfections. Part 9 §6 refers to Part 7, so this is
    /// the surface imperfection block and not a copy of it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub imperfections: Option<Imperfections>,
}

/// Tolerances of a whole assembly document.
///
/// ISO 10110-14 states wavefront deformation for an assembly exactly as it does
/// for a component, so the block is [`WavefrontTolerances`] again rather than a
/// second definition of it. The struct exists so that later assembly-level
/// tolerances join it instead of the document root.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AssemblyTolerances {
    /// Wavefront deformation, ISO 10110-14 code `13/`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wavefront: Option<WavefrontTolerances>,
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
    /// Slope tolerance, ISO 10110-5: the gradient of the same figure.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub slope: Option<SlopeTolerances>,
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
            .as_ref()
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
    /// The material imperfections of the finished cemented assembly, ISO 10110-18
    /// codes `10/ 11/ 12/`.
    ///
    /// It is component-level because the codes describe the joint as a whole:
    /// the material a cemented component is made of is one thing, and its
    /// imperfections are checked after cementing. It does not repeat the index
    /// and dispersion tolerances, which stay in the glass references.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub assembly_material: Option<MaterialImperfections>,
    /// Wavefront deformation of the finished part, ISO 10110-14 code `13/`.
    ///
    /// A cemented doublet, a window or a prism is specified by the wavefront it
    /// delivers rather than by the figure of each face, which is why this sits
    /// at component level. The values are wavefront, so a reflective surface's
    /// figure enters twice.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wavefront: Option<WavefrontTolerances>,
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

    #[test]
    fn the_rq_helper_reads_the_block_and_the_alias() {
        let block: Texture =
            serde_json::from_str(r#"{"roughness":{"parameter":"Rq","value_nm":2.0,"band_per_mm":[2.5,100.0]}}"#)
                .expect("parses");
        assert_eq!(block.roughness_rq_nm(), Some(2.0));

        let alias: Texture = serde_json::from_str(r#"{"rq_nm":3.0}"#).expect("parses");
        assert_eq!(alias.roughness_rq_nm(), Some(3.0));

        // A stated Ra is a different quantity, so the helper does not return it as Rq.
        let ra: Texture = serde_json::from_str(r#"{"roughness":{"parameter":"Ra","value_nm":1.0}}"#).expect("parses");
        assert_eq!(ra.roughness_rq_nm(), None);

        // E033 keeps a document from stating both, so the precedence only matters for one that
        // was built through the API: the structured block is the current form and wins.
        let mut both = alias;
        both.roughness = ra.roughness;
        assert_eq!(both.roughness_rq_nm(), Some(3.0));
        assert_eq!(Texture::default().roughness_rq_nm(), None);
    }

    #[test]
    fn a_texture_block_round_trips_without_nulls() {
        let texture: Texture = serde_json::from_str(
            r#"{"grade":"G",
                "roughness":{"parameter":"Sq","value_nm":0.3},
                "waviness":{"value_nm":0.8,"band_per_mm":[0.2,2.5]},
                "psd":{"kind":"line","a":2.0,"b":2.0,"band_per_mm":[0.5,20.0]},
                "rms_slope_urad":{"value":1.5,"band_per_mm":[5.0,200.0]},
                "lay":"crossed"}"#,
        )
        .expect("parses");
        assert_eq!(texture.lay, Some(Lay::Crossed));
        // An areal flag that is not set is not written, and an absent block is not written as
        // a null: the schema has no null in either place.
        let json = serde_json::to_string(&texture).expect("serializes");
        assert!(!json.contains("null"), "{json}");
        assert!(!json.contains("areal"), "{json}");
        assert!(!json.contains("rq_nm"), "{json}");
        let reparsed: Texture = serde_json::from_str(&json).expect("reparses");
        assert_eq!(reparsed, texture);
        assert!(serde_json::from_str::<Texture>(r#"{"roughness":{"parameter":"Rt","value_nm":1.0}}"#).is_err());
    }

    #[test]
    fn a_test_area_states_one_form_and_rejects_an_unknown_key() {
        let explicit: TestArea =
            serde_json::from_str(r#"{"shape":{"type":"circle","radius_mm":10.0},"decenter_mm":[-1.0,0.0]}"#)
                .expect("parses");
        assert!(explicit.states_one_form());
        assert_eq!(explicit.subaperture(), None);

        let subapertures: TestArea =
            serde_json::from_str(r#"{"subaperture_diameter_mm":10.0,"all_subapertures":true}"#).expect("parses");
        assert!(subapertures.states_one_form());
        assert_eq!(subapertures.subaperture(), Some((10.0, [0.0, 0.0])));

        // A decentred single subaperture carries its centre through.
        let one: TestArea =
            serde_json::from_str(r#"{"subaperture_diameter_mm":8.0,"decenter_mm":[4.0,-2.0]}"#).expect("parses");
        assert_eq!(one.subaperture(), Some((8.0, [4.0, -2.0])));

        // The two forms are representable together and representable as neither, so the loader
        // can report either with E036 rather than serde refusing without a code.
        let mixed: TestArea =
            serde_json::from_str(r#"{"shape":{"type":"circle","radius_mm":10.0},"subaperture_diameter_mm":10.0}"#)
                .expect("parses");
        assert!(!mixed.states_one_form());
        assert!(!TestArea::default().states_one_form());

        // The struct is closed: a misspelled key is an error, not a silent default.
        assert!(
            serde_json::from_str::<TestArea>(r#"{"shape":{"type":"circle","radius_mm":10.0},"off_axis":true}"#)
                .is_err()
        );
        let json = serde_json::to_string(&subapertures).expect("serializes");
        assert!(!json.contains("null"), "{json}");
        assert!(!json.contains("shape"), "{json}");
    }

    #[test]
    fn a_slope_tolerance_reports_each_unit_in_microradians() {
        // One unit in each, so the four scales are checked against each other: 1 mrad is
        // 1000 urad, 1 arcmin is 1/60 of a degree, 1 arcsec is 1/3600.
        let cases = [
            (SlopeUnit::Microradian, 1.0),
            (SlopeUnit::Milliradian, 1_000.0),
            (SlopeUnit::Arcminute, 290.888_208_665_721_6),
            (SlopeUnit::Arcsecond, 4.848_136_811_095_36),
        ];
        for (unit, expected) in cases {
            let slope = SlopeTolerances {
                peak: Some(1.0),
                rms: Some(0.5),
                unit,
                sampling_length_mm: 1.0,
                sampling_interval_mm: None,
                evaluation: SlopeEvaluation::Profile,
                area: None,
            };
            let converted = slope.in_microradians();
            assert!(
                (converted.peak_urad.expect("peak") - expected).abs() < 1e-9,
                "{unit:?}: {:?}",
                converted.peak_urad
            );
            assert!((converted.rms_urad.expect("rms") - expected / 2.0).abs() < 1e-9);
            assert!((unit.microradians() - expected).abs() < 1e-9, "{unit:?}");
        }

        // An unstated value stays unstated.
        let peak_only: SlopeTolerances =
            serde_json::from_str(r#"{"peak":50.0,"unit":"urad","sampling_length_mm":1.0}"#).expect("parses");
        let converted = peak_only.in_microradians();
        assert_eq!(converted.peak_urad, Some(50.0));
        assert_eq!(converted.rms_urad, None);

        // The block is closed and its two units are the ones ISO 10110-5 names.
        assert!(
            serde_json::from_str::<SlopeTolerances>(r#"{"peak":1.0,"unit":"deg","sampling_length_mm":1.0}"#).is_err()
        );
        assert!(
            serde_json::from_str::<SlopeTolerances>(
                r#"{"peak":1.0,"unit":"urad","sampling_length_mm":1.0,"grating":1}"#
            )
            .is_err()
        );
    }

    #[test]
    fn a_wavefront_block_states_a_value_and_names_a_repeated_noll_index() {
        let empty = WavefrontTolerances {
            wavelength_nm: 632.8,
            pass: WavefrontPass::Single,
            power_nm: None,
            irregularity_nm: None,
            rot_sym_nm: None,
            rms_t_nm: None,
            rms_i_nm: None,
            rms_a_nm: None,
            area: None,
            object_point: None,
            image_point: None,
            target_zernike_nm: Vec::new(),
        };
        assert!(!empty.states_a_value());
        assert_eq!(empty.duplicate_noll(), None);

        let stated: WavefrontTolerances = serde_json::from_str(
            r#"{"wavelength_nm":632.8,"pass":"double","irregularity_nm":63.3,
                "object_point":{"at_infinity":{"field_angle_deg":[0.0,0.5]}},
                "image_point":{"position_mm":[0.0,0.0,150.0]},
                "target_zernike_nm":[{"noll":4,"coefficient_nm":12.0},{"noll":11,"coefficient_nm":-3.0}]}"#,
        )
        .expect("parses");
        assert!(stated.states_a_value());
        assert_eq!(stated.pass, WavefrontPass::Double);
        assert_eq!(stated.duplicate_noll(), None);
        assert_eq!(
            stated.object_point,
            Some(ObjectPoint::AtInfinity {
                at_infinity: FieldAngle {
                    field_angle_deg: [0.0, 0.5]
                }
            })
        );

        // A finite object point is the other form, and a repeated Noll index is one term with
        // two coefficients.
        let finite: WavefrontTolerances = serde_json::from_str(
            r#"{"wavelength_nm":546.07,"power_nm":150.0,"object_point":{"position_mm":[0.0,0.0,-500.0]}}"#,
        )
        .expect("parses");
        assert_eq!(
            finite.object_point,
            Some(ObjectPoint::Position {
                position_mm: [0.0, 0.0, -500.0]
            })
        );

        let repeated: WavefrontTolerances = serde_json::from_str(
            r#"{"wavelength_nm":632.8,"rms_t_nm":20.0,
                "target_zernike_nm":[{"noll":4,"coefficient_nm":12.0},{"noll":4,"coefficient_nm":8.0}]}"#,
        )
        .expect("parses; the loader is what reports it");
        assert_eq!(repeated.duplicate_noll(), Some(4));

        // Unknown keys are rejected, and the six value codes are not nulls when unstated.
        assert!(serde_json::from_str::<WavefrontTolerances>(r#"{"wavelength_nm":632.8,"pv_nm":10.0}"#).is_err());
        let json = serde_json::to_string(&stated).expect("serializes");
        assert!(!json.contains("null"), "{json}");
        assert!(!json.contains("power_nm"), "{json}");
    }

    #[test]
    fn a_coating_requirement_states_a_percentage_over_a_band() {
        let spec: CoatingSpec = serde_json::from_str(
            r#"{"function":"antireflection",
                "requirements":[
                  {"quantity":"R","limit":"max","value_pct":0.5,"band_nm":[450.0,650.0],"aoi_deg":0.0,"polarization":"s"},
                  {"quantity":"T","limit":"average_min","value_pct":99.0,"band_nm":[632.8,632.8]}
                ],
                "imperfections":{"count":4,"grade_mm":0.1}}"#,
        )
        .expect("parses");
        assert_eq!(spec.function, CoatingFunction::Antireflection);
        assert_eq!(spec.requirements[0].quantity, CoatingQuantity::Reflectance);
        assert_eq!(spec.requirements[0].limit, CoatingLimit::Max);
        assert_eq!(spec.requirements[0].polarization, Polarization::S);
        // The defaults the drawing may leave out.
        assert_eq!(spec.requirements[1].aoi_deg, 0.0);
        assert_eq!(spec.requirements[1].polarization, Polarization::Average);
        assert_eq!(spec.requirements[1].limit, CoatingLimit::AverageMin);
        assert!(CoatingRequirement::band_is_ordered([632.8, 632.8]));
        assert!(!CoatingRequirement::band_is_ordered([650.0, 450.0]));
        // A band starts above zero: 0 nm is not a wavelength.
        assert!(!CoatingRequirement::band_is_ordered([0.0, 650.0]));
        // An empty requirement list parses, so error E042 can report it, and the block is
        // closed against a key no drawing has.
        assert!(serde_json::from_str::<CoatingSpec>(r#"{"function":"antireflection","requirements":[]}"#).is_ok());
        assert!(
            serde_json::from_str::<CoatingSpec>(r#"{"function":"antireflection","requirements":[],"extra":1}"#)
                .is_err()
        );
    }
}
