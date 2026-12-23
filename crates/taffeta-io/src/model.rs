// Adapted from OpticsLab @ c17e08a5, crates/optics-formats/src/model.rs (MIT OR Apache-2.0).
//! A format-neutral description of a sequential optical system.
//!
//! This is the serializer DTO: what a `.zmx` (and, later, a `.seq` or `.len`)
//! file says, with the file's own units converted once, at the API edge. Every
//! length here is in millimetres and every wavelength in nanometres, whatever
//! the file declared; angles stay in degrees and conic constants stay
//! dimensionless. The model deliberately knows nothing about `taffeta-seq`:
//! conversion into a traceable system, through `taffeta-core`'s geometry,
//! interaction and aperture types, is a later step.
//!
//! What a file says but this crate does not interpret is not thrown away.
//! Records whose meaning is only known to Zemax are kept verbatim in
//! `extra_lines` (at system or surface level, in the order they appeared), the
//! solve and pickup fields trailing a surface operand are kept in
//! [`SurfaceSolves`], and the reader records a [`Warning`] for every
//! uninterpreted solve, pickup or geometry operand it met.

use std::collections::BTreeMap;
use std::fmt;

use taffeta_core::Aperture;

/// A length unit a file can declare on its `UNIT` record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LengthUnit {
    /// `MM`, the unit of the model.
    Millimetre,
    /// `CM`.
    Centimetre,
    /// `M`.
    Metre,
    /// `IN`, also `INCH` and `INCHES`.
    Inch,
}

impl LengthUnit {
    /// The unit named by a `UNIT` argument, or `None` when it is not known.
    #[must_use]
    pub fn parse(token: &str) -> Option<Self> {
        match token.trim().to_ascii_uppercase().as_str() {
            "MM" => Some(Self::Millimetre),
            "CM" => Some(Self::Centimetre),
            "M" => Some(Self::Metre),
            "IN" | "INCH" | "INCHES" => Some(Self::Inch),
            _ => None,
        }
    }

    /// How many millimetres one unit of the file is.
    #[must_use]
    pub const fn mm_per_unit(self) -> f64 {
        match self {
            Self::Millimetre => 1.0,
            Self::Centimetre => 10.0,
            Self::Metre => 1000.0,
            Self::Inch => 25.4,
        }
    }
}

/// The kind of coordinate a file's field points are given in.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FieldType {
    /// Fields are angles in degrees (`FTYP 0`, `ANGLE`).
    Angle,
    /// Fields are heights on the object surface, in file units (`FTYP 1`).
    ObjectHeight,
    /// Fields are paraxial image heights (`FTYP 2`).
    ParaxialImageHeight,
    /// Fields are real ray heights on the image surface (`FTYP 3`).
    RealImageHeight,
    /// Fields are theodolite angles (`FTYP 4`).
    TheodoliteAngle,
    /// A code or mnemonic this crate does not name, kept verbatim.
    Other(String),
}

impl FieldType {
    /// The kind named by an `FTYP` argument.
    ///
    /// Both the integer codes Zemax writes (`0` to `4`) and the mnemonics
    /// older authors typed (`ANGLE`, `OBJ_HEIGHT`, …) are accepted.
    #[must_use]
    pub fn from_token(token: &str) -> Self {
        match token.trim().to_ascii_uppercase().as_str() {
            "0" | "ANGLE" => Self::Angle,
            "1" | "OBJ_HEIGHT" | "OBJECT_HEIGHT" => Self::ObjectHeight,
            "2" | "PARAXIAL_IMAGE_HEIGHT" => Self::ParaxialImageHeight,
            "3" | "REAL_IMAGE_HEIGHT" => Self::RealImageHeight,
            "4" | "THEODOLITE_ANGLE" => Self::TheodoliteAngle,
            other => Self::Other(other.to_string()),
        }
    }

    /// The token an `FTYP` record is written with, or `None` when the kind has
    /// no `.zmx` form.
    #[must_use]
    pub fn token(&self) -> Option<&str> {
        match self {
            Self::Angle => Some("0"),
            Self::ObjectHeight => Some("1"),
            Self::ParaxialImageHeight => Some("2"),
            Self::RealImageHeight => Some("3"),
            Self::TheodoliteAngle => Some("4"),
            Self::Other(token) => Some(token),
        }
    }

    /// Whether the field coordinates are angles rather than lengths.
    #[must_use]
    pub const fn is_angular(&self) -> bool {
        matches!(self, Self::Angle | Self::TheodoliteAngle)
    }
}

/// The field declaration of a file (`FTYP`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FormatFieldType {
    /// What the field coordinates mean.
    pub kind: FieldType,
    /// The arguments after the field type, verbatim.
    ///
    /// They carry the "object space telecentric" flag and the number of active
    /// fields and wavelengths, which the reader applies and the writer
    /// reproduces.
    pub arguments: Vec<String>,
}

/// One field point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FormatField {
    /// Field coordinate along x: degrees when the field type is angular, file
    /// units converted to mm otherwise.
    pub x: f64,
    /// Field coordinate along y, in the same unit as [`FormatField::x`].
    pub y: f64,
}

/// One wavelength and its relative weight.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FormatWavelength {
    /// Vacuum wavelength in nanometres.
    pub nanometres: f64,
    /// Relative weight used by multi-wavelength operands.
    pub weight: f64,
}

/// The profile of a surface, as far as this crate parses it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SurfaceType {
    /// Spherical or conic surface of revolution (`STANDARD`).
    #[default]
    Standard,
    /// Even polynomial asphere (`EVENASPH`), parameters `PARM 1` to `PARM 8`
    /// being the coefficients of r² to r¹⁶.
    EvenAsphere,
    /// Extended polynomial asphere (`XOSPHERE` or `XASPHERE`), whose even and
    /// odd coefficients after normalisation are in
    /// [`FormatSurface::extended_asphere`].
    ExtendedAsphere,
    /// Toroidal surface (`TOROIDAL`).
    Toroidal,
    /// Biconic surface with independent curvatures (`BICONIC`, written by
    /// Zemax as `BICONICX`).
    Biconic,
    /// Asphere with every power from r¹ to r⁸ (`ODDASPHE`).
    OddAsphere,
    /// Polynomial in even powers of `x` and `y` (`POLYNOMI`).
    Polynomial,
    /// Conic with polynomial terms in `x` and `y` (`XPOLYNOM`).
    ExtendedPolynomial,
    /// Plane with a slope but untilted axes (`TILTSURF`).
    Tilted,
    /// Conic asphere with Zernike Standard terms (`SZERNSAG`).
    ZernikeStandardSag,
    /// Conic asphere with Zernike Fringe terms (`FZERNSAG`).
    ZernikeFringeSag,
    /// Forbes Q-bfs or Q-con asphere (`QED_TYPE`).
    QType,
    /// Flat Fresnel lens (`FRESNELS`).
    Fresnel,
    /// Fresnel lens on an aspheric substrate (`XFRESNEL`).
    ExtendedFresnel,
    /// Ideal lens (`PARAXIAL`).
    Paraxial,
    /// Even asphere with a radial diffractive phase (`BINARY_2`).
    Binary2,
    /// Grating on a toroidal surface (`TOROGRAT`).
    ToroidalGrating,
    /// Radial gradient index (`GRINSUR1`).
    Gradient1,
    /// Radial gradient of the squared index (`GRINSUR2`).
    Gradient2,
    /// Radial and axial gradient index (`GRINSUR3`).
    Gradient3,
    /// Gradient index along `x`, `y` and `z` (`GRINSUR4`).
    Gradient4,
    /// Radial and axial gradient index with a tilted face (`GRINSUR5`).
    Gradient5,
    /// Coordinate break: a tilt and decenter with no optical power
    /// (`COORDBRK`).
    CoordinateBreak,
    /// Plane or conic diffraction grating (`DGRATING`), whose line density and
    /// order are in [`FormatSurface::diffraction_grating`].
    DiffractionGrating,
}

impl SurfaceType {
    /// The type named by a `TYPE` argument, or `None` when this crate does not
    /// model it.
    #[must_use]
    pub fn from_mnemonic(mnemonic: &str) -> Option<Self> {
        match mnemonic.trim().to_ascii_uppercase().as_str() {
            "STANDARD" => Some(Self::Standard),
            "EVENASPH" | "EVEN_ASPHERE" | "ASPH" => Some(Self::EvenAsphere),
            "XOSPHERE" | "XASPHERE" => Some(Self::ExtendedAsphere),
            "TOROIDAL" => Some(Self::Toroidal),
            "BICONIC" | "BICONICX" => Some(Self::Biconic),
            "ODDASPHE" => Some(Self::OddAsphere),
            "POLYNOMI" => Some(Self::Polynomial),
            "XPOLYNOM" => Some(Self::ExtendedPolynomial),
            "TILTSURF" => Some(Self::Tilted),
            "SZERNSAG" => Some(Self::ZernikeStandardSag),
            "FZERNSAG" => Some(Self::ZernikeFringeSag),
            "QED_TYPE" => Some(Self::QType),
            "FRESNELS" => Some(Self::Fresnel),
            "XFRESNEL" => Some(Self::ExtendedFresnel),
            "PARAXIAL" => Some(Self::Paraxial),
            "BINARY_2" => Some(Self::Binary2),
            "TOROGRAT" => Some(Self::ToroidalGrating),
            "GRINSUR1" => Some(Self::Gradient1),
            "GRINSUR2" => Some(Self::Gradient2),
            "GRINSUR3" => Some(Self::Gradient3),
            "GRINSUR4" => Some(Self::Gradient4),
            "GRINSUR5" => Some(Self::Gradient5),
            "COORDBRK" | "COORDINATE_BREAK" => Some(Self::CoordinateBreak),
            "DGRATING" | "DIFFRACTION_GRATING" => Some(Self::DiffractionGrating),
            _ => None,
        }
    }

    /// The `.zmx` mnemonic this type is written with.
    #[must_use]
    pub const fn mnemonic(self) -> &'static str {
        match self {
            Self::Standard => "STANDARD",
            Self::EvenAsphere => "EVENASPH",
            Self::ExtendedAsphere => "XOSPHERE",
            Self::Toroidal => "TOROIDAL",
            Self::Biconic => "BICONICX",
            Self::OddAsphere => "ODDASPHE",
            Self::Polynomial => "POLYNOMI",
            Self::ExtendedPolynomial => "XPOLYNOM",
            Self::Tilted => "TILTSURF",
            Self::ZernikeStandardSag => "SZERNSAG",
            Self::ZernikeFringeSag => "FZERNSAG",
            Self::QType => "QED_TYPE",
            Self::Fresnel => "FRESNELS",
            Self::ExtendedFresnel => "XFRESNEL",
            Self::Paraxial => "PARAXIAL",
            Self::Binary2 => "BINARY_2",
            Self::ToroidalGrating => "TOROGRAT",
            Self::Gradient1 => "GRINSUR1",
            Self::Gradient2 => "GRINSUR2",
            Self::Gradient3 => "GRINSUR3",
            Self::Gradient4 => "GRINSUR4",
            Self::Gradient5 => "GRINSUR5",
            Self::CoordinateBreak => "COORDBRK",
            Self::DiffractionGrating => "DGRATING",
        }
    }
}

impl fmt::Display for SurfaceType {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.mnemonic())
    }
}

/// The glass a surface is made of (`GLAS`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FormatGlass {
    /// Glass name as written, with the surrounding quotes removed. `MIRROR`
    /// marks a mirror.
    pub name: String,
    /// The `GLAS` arguments after the name, verbatim.
    pub arguments: Vec<String>,
}

impl FormatGlass {
    /// A glass with the given name and no hint arguments.
    #[must_use]
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            arguments: Vec::new(),
        }
    }

    /// Whether the surface is a mirror (`GLAS MIRROR`).
    #[must_use]
    pub fn is_mirror(&self) -> bool {
        self.name.eq_ignore_ascii_case("MIRROR")
    }

    /// The refractive index hint on the record (the `nd` field), if any.
    ///
    /// Some non-English Zemax exports write a decimal comma (`1,5168`); the
    /// hint is parsed as the decimal number it denotes, while the arguments
    /// stay verbatim for a round trip.
    #[must_use]
    pub fn index_hint(&self) -> Option<f64> {
        self.arguments.get(2).and_then(|token| parse_hint(token))
    }

    /// The Abbe-number hint on the record (the `vd` field), if any.
    #[must_use]
    pub fn abbe_hint(&self) -> Option<f64> {
        self.arguments.get(3).and_then(|token| parse_hint(token))
    }
}

/// Parses a numeric hint, accepting a decimal comma when there is no dot.
fn parse_hint(token: &str) -> Option<f64> {
    token.parse().ok().or_else(|| {
        if token.contains(',') && !token.contains('.') {
            token.replace(',', ".").parse().ok()
        } else {
            None
        }
    })
}

/// Solve and pickup fields attached to a surface's operand records, verbatim.
///
/// Zemax writes solvers and pickups as extra numbers on the record they act
/// on, for instance `CURV 0.01 0 0 1 0 0`; their meaning depends on the solve
/// type and on the `SOLVES` data in the file, which this crate does not
/// interpret. They are kept here so that a round trip writes them back
/// unchanged, and the reader warns about each one.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SurfaceSolves {
    /// Fields after the value on the `CURV` record.
    pub curvature: Vec<String>,
    /// Fields after the value on the `DISZ` record.
    pub thickness: Vec<String>,
    /// Fields after the value on the `CONI` record.
    pub conic: Vec<String>,
    /// Fields after the value on the `DIAM` record.
    pub semi_diameter: Vec<String>,
    /// Fields after the value on each `PARM` record, by parameter index.
    pub parameters: BTreeMap<usize, Vec<String>>,
}

impl SurfaceSolves {
    /// Whether the surface carries no solve and no pickup field.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.curvature.is_empty()
            && self.thickness.is_empty()
            && self.conic.is_empty()
            && self.semi_diameter.is_empty()
            && self.parameters.is_empty()
    }

    /// The solve fields of the `PARM` record for `index`, if it has any.
    #[must_use]
    pub fn parameter(&self, index: usize) -> Option<&[String]> {
        self.parameters.get(&index).map(Vec::as_slice)
    }
}

/// The order a coordinate break applies its tilt and decenter in.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum CoordinateBreakOrder {
    /// Decenter first, then tilt (`PARM 6` zero).
    #[default]
    DecenterThenTilt,
    /// Tilt first, then decenter (`PARM 6` non-zero).
    TiltThenDecenter,
}

/// A coordinate break: the tilt and decenter of a `COORDBRK` surface.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct FormatCoordinateBreak {
    /// Decenter along x in mm.
    pub decenter_x_mm: f64,
    /// Decenter along y in mm.
    pub decenter_y_mm: f64,
    /// Tilt about x in degrees.
    pub tilt_x_deg: f64,
    /// Tilt about y in degrees.
    pub tilt_y_deg: f64,
    /// Tilt about z in degrees.
    pub tilt_z_deg: f64,
    /// Whether the tilt is applied before the decenter.
    pub order: CoordinateBreakOrder,
}

/// The line density and diffraction order of a `DGRATING` surface.
///
/// Zemax gives the density in **lines per micrometre** (`PARM 1`) whatever the
/// file's `UNIT`, since a density is per micrometre and not per file unit, and
/// the order in `PARM 2`. The trace wants the period, which is the inverse:
/// [`FormatDiffractionGrating::period_mm`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FormatDiffractionGrating {
    /// Grating line density in lines per micrometre (`PARM 1`).
    pub lines_per_um: f64,
    /// The diffraction order the trace follows (`PARM 2`).
    pub order: i32,
}

impl FormatDiffractionGrating {
    /// The grating period in mm, i.e. the distance between two lines.
    #[must_use]
    pub fn period_mm(&self) -> f64 {
        1.0e-3 / self.lines_per_um
    }
}

/// The polynomial terms of an extended asphere after its `XDAT` normalisation
/// has been resolved in millimetres.
///
/// The even coefficients are those of r², r⁴, …, and the odd coefficients
/// those of r¹, r³, …, the same ordering as
/// [`taffeta_core::geometry::Asphere`] (whose even and odd vectors are exposed
/// by the sequential row model). `XOSPHERE` `XDAT` terms 3, 4, … are the powers
/// r¹, r², …; `XASPHERE` `XDAT` terms 3, 4, … are the even powers r², r⁴, ….
/// A `PARM`-based `XASPHERE` without `XDAT` has only even terms, `PARM 1` being
/// r².
#[derive(Debug, Clone, Default, PartialEq)]
pub struct FormatExtendedAsphere {
    /// Even coefficients `[A₂, A₄, …]` in 1/mm^(2i−1).
    pub even_coefficients: Vec<f64>,
    /// Odd coefficients `[B₁, B₃, …]` in 1/mm^(2j−2).
    pub odd_coefficients: Vec<f64>,
}

/// The two meridians of a `BICONIC`/`BICONICX` surface, in millimetres.
///
/// In a `.zmx` file the `y` meridian rides in the surface's `CURV`/`CONI`
/// records and the `x` meridian in `PARM 1` (the `x` radius, 0 = infinite)
/// and `PARM 2` (the `x` conic); the reader resolves both into this struct
/// (see the reader's biconic arm). An infinite radius is a flat meridian —
/// a cylinder.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FormatBiconic {
    /// Radius along `x` in mm; infinite for a flat `x` meridian.
    pub radius_x_mm: f64,
    /// Conic constant along `x`.
    pub conic_x: f64,
    /// Radius along `y` in mm; infinite for a flat `y` meridian.
    pub radius_y_mm: f64,
    /// Conic constant along `y`.
    pub conic_y: f64,
}

/// A `TOROIDAL` surface, in millimetres.
///
/// In a `.zmx` file `CURV`/`CONI` are the base curve in the `y`–`z` plane and
/// `PARM 1` is the radius of rotation (0 = infinite); `PARM 2` to `PARM 8` are
/// the coefficients of y², y⁴, … on the base curve. Zernike terms, when the
/// file gives any, stay in [`FormatSurface::extra_data`].
#[derive(Debug, Clone, PartialEq)]
pub struct FormatToroidal {
    /// Radius of the rotation in mm; infinite for a cylinder, flat along the
    /// sweep.
    pub rotation_radius_mm: f64,
    /// Base-curve radius in the `y`–`z` plane in mm; infinite for a flat
    /// base curve.
    pub base_radius_mm: f64,
    /// Base-curve conic constant.
    pub base_conic: f64,
    /// Coefficients of y², y⁴, … in 1/mm^(2i−1); empty when the file carries
    /// none.
    pub y_polynomial: Vec<f64>,
}

/// One surface of a sequential system.
#[derive(Debug, Clone, PartialEq)]
pub struct FormatSurface {
    /// The index written on the `SURF` record, if the file numbered it.
    pub index: Option<usize>,
    /// Surface note (`COMM`).
    pub comment: Option<String>,
    /// Surface name (`NAME` inside the surface's block).
    pub name: Option<String>,
    /// The profile of the surface.
    pub surface_type: SurfaceType,
    /// Curvature in 1/mm; zero for a plane. Use
    /// [`FormatSurface::radius_mm`] for the radius.
    pub curvature_per_mm: f64,
    /// Axial separation to the next surface in mm; infinite for the object
    /// surface of an object at infinity. Zero when the file omits `DISZ`.
    pub thickness_mm: f64,
    /// Conic constant.
    pub conic_constant: f64,
    /// Clear semi-diameter in mm; zero when the file omits `DIAM`.
    pub semi_diameter_mm: f64,
    /// Glass (`GLAS`); `None` when the surface borders air.
    pub glass: Option<FormatGlass>,
    /// Coating name (`COAT`), as written.
    pub coating: Option<String>,
    /// Whether the surface is the aperture stop (`STOP`).
    pub is_stop: bool,
    /// Shape parameters (`PARM`), by 1-based index, in mm-based units.
    ///
    /// An even asphere's `PARM k` is the coefficient of r^(2k) — `PARM 1` is
    /// the r² term — rescaled from the file's unit so that the sag keeps its
    /// meaning in mm. The special types keep theirs the same way, and
    /// [`FormatSurface::profile`] says what they mean. A standard surface takes
    /// no parameter, a
    /// coordinate break keeps its tilt and decenter in
    /// [`FormatSurface::coordinate_break`], a grating its density and order in
    /// [`FormatSurface::diffraction_grating`], a biconic its two meridians in
    /// [`FormatSurface::biconic`], a toroid its sweep in
    /// [`FormatSurface::toroidal`], and an extended asphere its terms in
    /// [`FormatSurface::extended_asphere`], so all of them leave this empty
    /// apart from records this crate does not interpret (a biconic's
    /// aperture parameters, for instance), which stay here verbatim.
    pub parameters: BTreeMap<usize, f64>,
    /// Extra data (`XDAT`), by 1-based term, in mm-based units: the term
    /// counts, normalisation radii and coefficients of the special types. An
    /// extended asphere keeps its terms in [`FormatSurface::extended_asphere`]
    /// instead.
    pub extra_data: BTreeMap<usize, f64>,
    /// The normalised even and odd terms of an `XOSPHERE` or `XASPHERE`
    /// surface, in mm-based units.
    pub extended_asphere: Option<FormatExtendedAsphere>,
    /// The tilt and decenter of a `COORDBRK` surface.
    pub coordinate_break: Option<FormatCoordinateBreak>,
    /// The line density and order of a `DGRATING` surface.
    pub diffraction_grating: Option<FormatDiffractionGrating>,
    /// The two meridians of a `BICONIC`/`BICONICX` surface.
    pub biconic: Option<FormatBiconic>,
    /// The sweep of a `TOROIDAL` surface.
    pub toroidal: Option<FormatToroidal>,
    /// Clear aperture, `None` when the surface is bounded by its
    /// semi-diameter only.
    ///
    /// `CLAP <r_min> <r_max>` keeps both of the file's radii: as
    /// [`Aperture::circular`] when the minimum is zero, and as
    /// [`Aperture::annular`] otherwise. Note that `taffeta_core`'s
    /// `Aperture::contains` transmits a ray inside the ring and blocks one
    /// outside it, so a record with a non-zero minimum radius — a central hole
    /// in Zemax terms — is data a conversion into a trace has to decide about,
    /// not a plain ring.
    pub aperture: Option<Aperture>,
    /// Whether the clear aperture floats with the ray footprint (`FLAP`).
    pub aperture_is_floating: bool,
    /// Solve and pickup fields, preserved verbatim.
    pub solves: SurfaceSolves,
    /// Records this crate does not read, kept in order for a round trip.
    pub extra_lines: Vec<String>,
}

impl Default for FormatSurface {
    fn default() -> Self {
        Self {
            index: None,
            comment: None,
            name: None,
            surface_type: SurfaceType::Standard,
            curvature_per_mm: 0.0,
            thickness_mm: 0.0,
            conic_constant: 0.0,
            semi_diameter_mm: 0.0,
            glass: None,
            coating: None,
            is_stop: false,
            parameters: BTreeMap::new(),
            extra_data: BTreeMap::new(),
            extended_asphere: None,
            coordinate_break: None,
            diffraction_grating: None,
            biconic: None,
            toroidal: None,
            aperture: None,
            aperture_is_floating: false,
            solves: SurfaceSolves::default(),
            extra_lines: Vec::new(),
        }
    }
}

impl FormatSurface {
    /// A standard surface with the given `SURF` index and default data.
    #[must_use]
    pub fn new(index: usize) -> Self {
        Self {
            index: Some(index),
            ..Self::default()
        }
    }

    /// Radius of curvature in mm, infinite for a plane.
    #[must_use]
    pub fn radius_mm(&self) -> f64 {
        if self.curvature_per_mm == 0.0 {
            f64::INFINITY
        } else {
            1.0 / self.curvature_per_mm
        }
    }

    /// Sets the curvature from a radius in mm, where an infinite radius is a
    /// plane.
    pub fn set_radius_mm(&mut self, radius_mm: f64) {
        self.curvature_per_mm = if radius_mm.is_finite() && radius_mm != 0.0 {
            1.0 / radius_mm
        } else {
            0.0
        };
    }

    /// Whether the surface is a mirror, that is `GLAS MIRROR`.
    #[must_use]
    pub fn is_mirror(&self) -> bool {
        self.glass.as_ref().is_some_and(FormatGlass::is_mirror)
    }

    /// The even-asphere coefficients of r² to r¹⁶, zero where the file gives
    /// none.
    #[must_use]
    pub fn even_asphere_coefficients(&self) -> [f64; 8] {
        let mut coefficients = [0.0; 8];
        for (i, coefficient) in coefficients.iter_mut().enumerate() {
            *coefficient = self.parameters.get(&(i + 1)).copied().unwrap_or(0.0);
        }
        coefficients
    }
}

/// A sequential optical system as a file describes it.
///
/// Compared field by field except for [`FormatOpticalSystem::warnings`], which
/// is diagnostic: a file written from a model and read back gives the same
/// data but not necessarily the same notes about it.
#[derive(Debug, Clone, Default)]
pub struct FormatOpticalSystem {
    /// Design name (`NAME`); empty when the file gives none.
    pub name: String,
    /// Entrance pupil diameter in mm (`ENPD`).
    pub entrance_pupil_diameter_mm: Option<f64>,
    /// Working f-number (`FNUM`).
    pub f_number: Option<f64>,
    /// Field declaration (`FTYP`).
    pub field_type: Option<FormatFieldType>,
    /// Field points, in the order the file gives them.
    pub fields: Vec<FormatField>,
    /// Wavelengths and their weights, in the order the file gives them.
    pub wavelengths: Vec<FormatWavelength>,
    /// 0-based index into [`FormatOpticalSystem::wavelengths`] of the primary
    /// wavelength (`PWAV`).
    pub primary_wavelength: Option<usize>,
    /// Glass catalogs (`GCAT`), in the order the file gives them.
    pub glass_catalogs: Vec<String>,
    /// Surfaces from the object to the image, in order.
    pub surfaces: Vec<FormatSurface>,
    /// System-level records this crate does not read, kept in order.
    pub extra_lines: Vec<String>,
    /// Notes about data that was preserved rather than interpreted.
    pub warnings: Vec<Warning>,
}

impl PartialEq for FormatOpticalSystem {
    fn eq(&self, other: &Self) -> bool {
        self.name == other.name
            && self.entrance_pupil_diameter_mm == other.entrance_pupil_diameter_mm
            && self.f_number == other.f_number
            && self.field_type == other.field_type
            && self.fields == other.fields
            && self.wavelengths == other.wavelengths
            && self.primary_wavelength == other.primary_wavelength
            && self.glass_catalogs == other.glass_catalogs
            && self.surfaces == other.surfaces
            && self.extra_lines == other.extra_lines
    }
}

impl FormatOpticalSystem {
    /// The wavelength marked primary, or the first one when the file marks
    /// none.
    #[must_use]
    pub fn primary_wavelength(&self) -> Option<&FormatWavelength> {
        let index = self
            .primary_wavelength
            .filter(|&i| i < self.wavelengths.len())
            .unwrap_or(0);
        self.wavelengths.get(index)
    }

    /// The surface flagged as the aperture stop.
    #[must_use]
    pub fn stop(&self) -> Option<&FormatSurface> {
        self.surfaces.iter().find(|s| s.is_stop)
    }
}

/// What kind of data a [`Warning`] is about.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WarningKind {
    /// A solve was preserved verbatim but not interpreted.
    SolveNotInterpreted,
    /// A pickup was preserved verbatim but not interpreted.
    PickupNotInterpreted,
    /// An operand that can change the ray path was preserved but not applied.
    UnmodelledOperand,
    /// Data the file declared inactive was not read.
    InactiveDataDropped,
    /// Part of a record was ignored.
    IgnoredTokens,
    /// A record names a wavelength or surface the file does not define.
    DanglingIndex,
}

impl fmt::Display for WarningKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::SolveNotInterpreted => "solve not interpreted",
            Self::PickupNotInterpreted => "pickup not interpreted",
            Self::UnmodelledOperand => "operand not applied",
            Self::InactiveDataDropped => "inactive data dropped",
            Self::IgnoredTokens => "tokens ignored",
            Self::DanglingIndex => "index does not resolve",
        })
    }
}

/// A non-fatal finding: data that was preserved or dropped instead of being
/// interpreted.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Warning {
    /// 1-based line the finding is about.
    pub line: usize,
    /// What kind of data it is about.
    pub kind: WarningKind,
    /// Which record and what is wrong with it.
    pub detail: String,
}

impl Warning {
    /// A warning about `line` with the given kind and detail.
    #[must_use]
    pub fn new(line: usize, kind: WarningKind, detail: impl Into<String>) -> Self {
        Self {
            line,
            kind,
            detail: detail.into(),
        }
    }
}

impl fmt::Display for Warning {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Line {}: {} ({})", self.line, self.detail, self.kind)
    }
}
