// Adapted from OpticsLab @ c17e08a5, crates/optics-formats/src/parser.rs and tpt-optics @ 2169dbe7,
// crates/tpt-optics-io/src/zmx.rs (MIT OR Apache-2.0).
//! Zemax `.zmx` sequential files: reading and writing.
//!
//! [`read`] turns the text of a `.zmx` file into a
//! [`FormatOpticalSystem`] in millimetres and nanometres, and [`write()`] turns
//! such a system back into text.
//!
//! # What is read
//!
//! System records: `MODE`, `UNIT`, `NAME`, `ENPD`, `FNUM`, `FTYP`, the
//! `XFLD`/`XFLN` and `YFLD`/`YFLN` field columns, `WWGT`, `WAVL`, `WAVM`,
//! `PWAV` and `GCAT`. Surface records: `SURF`, `TYPE`, `CURV`, `DISZ`, `CONI`,
//! `DIAM`, `GLAS`, `STOP`, `COAT`, `PARM`, `XDAT`, `COMM`, `NAME`, the
//! clear-aperture operands `CLAP`, `OBSC`, `FLAP`, `SQAP`, `SQOB`, `ELAP` and
//! `ELOB`, and the aperture decenter `OBDC`.
//!
//! `EVENASPH` `PARM 1` to `PARM 8` are the coefficients of r² to r¹⁶, as
//! Zemax writes them. `XOSPHERE`/`XASPHERE` `XDAT` terms are normalised into
//! even and odd coefficients in millimetres on
//! [`FormatSurface::extended_asphere`](crate::model::FormatSurface::extended_asphere);
//! a `PARM`-only `XASPHERE` is read in the `EVENASPH` r²-first ordering.
//!
//!
//! A `DGRATING` surface's two `PARM` records are read as its grating data:
//! `PARM 1` is the line density in lines per micrometre — per micrometre
//! whatever the file's `UNIT`, since a density is not a length — and `PARM 2`
//! the diffraction order, so the surface keeps
//! [`FormatSurface::diffraction_grating`](crate::model::FormatSurface::diffraction_grating)
//! and leaves `parameters` empty. A file that gives neither is an error rather
//! than a plane.
//!
//! # Special surface types
//!
//! `ODDASPHE`, `POLYNOMI`, `XPOLYNOM`, `TILTSURF`, `SZERNSAG`, `FZERNSAG`,
//! `QED_TYPE`, `FRESNELS`, `XFRESNEL`, `PARAXIAL`, `BINARY_2`, `TOROGRAT` and
//! `GRINSUR1` to `GRINSUR5` keep their `PARM` and `XDAT` numbers in
//! millimetres, and
//! [`FormatSurface::profile`](crate::model::FormatSurface::profile) says what
//! they describe. A set of numbers it cannot represent exactly is an error.
//!
//! # Multiple configurations
//!
//! Everything from `MNUM` on is the table of the other configurations. It is
//! kept verbatim at system level; the surfaces themselves are configuration 1.
//!
//! # Unsupported geometry is an error, not a silent drop
//!
//! A record that would change the traced geometry and that this crate does not
//! model is an error, as in tpt-optics: a `TYPE` other than the ones in
//! [`SurfaceType`], a non-zero `PARM` on a `STANDARD` surface, a `PARM` index
//! the surface type does not use, `SPID` and `USAP` apertures, a `HIDE`
//! record that ignores the surface, a `MODE` other than `SEQ`, and a `UNIT`
//! after the first `SURF` (the scale then has no single value).
//!
//! Records that this crate does not read at all, but that do not describe
//! geometry it could get wrong, are kept verbatim in
//! [`FormatOpticalSystem::extra_lines`](crate::model::FormatOpticalSystem::extra_lines)
//! or [`FormatSurface::extra_lines`](crate::model::FormatSurface::extra_lines),
//! in the order they appeared, so that [`write()`] reproduces them.
//!
//! # Solves and pickups
//!
//! Zemax writes solvers and pickups as extra fields on the record they act on.
//! They are preserved verbatim in
//! [`SurfaceSolves`](crate::model::SurfaceSolves) and every one of them is
//! listed in [`FormatOpticalSystem::warnings`](crate::model::FormatOpticalSystem::warnings),
//! because they change how a design is evaluated and this crate does not
//! interpret them.

use std::collections::BTreeMap;

use taffeta_core::Aperture;

use crate::error::FormatParseError;
use crate::model::{
    CoordinateBreakOrder, FieldType, FormatBiconic, FormatCoordinateBreak, FormatDiffractionGrating,
    FormatExtendedAsphere, FormatField, FormatFieldType, FormatGlass, FormatOpticalSystem, FormatSurface,
    FormatToroidal, FormatWavelength, LengthUnit, SurfaceType, Warning, WarningKind,
};
use crate::profile::{extra_power, is_parametric, parameter_power};

/// Operands that can change the ray path but that this reader does not apply.
///
/// They are kept verbatim and listed in the warnings, so that nothing about
/// them is lost and nothing about them is invented.
const UNMODELLED_GEOMETRY_OPERANDS: &[&str] = &["SCBD", "MIRR", "SLAB", "POPS", "FLOA", "USOL", "TOL"];

/// Operands that declare a solve for a surface.
const SOLVE_OPERANDS: &[&str] = &["SOLVE", "SOLVES", "SOLV"];

/// Operands that declare a pickup from another surface.
const PICKUP_OPERANDS: &[&str] = &["PICKUP", "PKUP"];

/// A surface being read, with its parameters left to resolve once the whole
/// block is known (a `PARM` may precede its `TYPE`).
#[derive(Default)]
struct InProgress {
    /// The surface data collected so far.
    surface: FormatSurface,
    /// `PARM` records, in file order, with the line they came from.
    parameters: Vec<PendingParameter>,
    /// `XDAT` records, in file order, with the line they came from.
    xdat: Vec<PendingXdat>,
    /// Line of the `TYPE` record, for errors about the surface as a whole.
    type_line: usize,
    /// Whether `TYPE` named the even-only `XASPHERE` rather than `XOSPHERE`.
    xasphere_type: bool,
    /// Decenter of the clear aperture, from `OBDC`.
    aperture_decenter: Option<(f64, f64)>,
    /// The `OBDC` record as written and its line, kept in case no aperture
    /// uses it.
    aperture_decenter_record: Option<(usize, String)>,
}

/// A `PARM` record waiting for its surface type to be known.
struct PendingParameter {
    /// 1-based line the record came from, for errors.
    line: usize,
    /// Parameter index as the file writes it, from 0.
    index: usize,
    /// The value, still in the file's unit.
    value: f64,
    /// Solve and pickup fields trailing the value.
    solve: Vec<String>,
}

/// An `XDAT` record waiting for its surface type and dialect to be known.
struct PendingXdat {
    /// 1-based line the record came from, for errors.
    line: usize,
    /// 1-based term slot.
    term: usize,
    /// The coefficient as the file writes it.
    value: f64,
}

/// Everything the reader accumulates across the whole file.
struct Reader {
    /// The system being built.
    system: FormatOpticalSystem,
    /// Length unit of the file, in millimetres per unit.
    unit: LengthUnit,
    /// Whether a `SURF` has been seen, which makes a later `UNIT` an error.
    seen_surface: bool,
    /// The surface block being read.
    current: Option<InProgress>,
    /// Whether the multi-configuration table has started (`MNUM`).
    in_configurations: bool,
    /// Highest `SURF` index read so far.
    last_index: Option<usize>,
    /// Wavelength slots given by `WAVM`, by 1-based slot.
    wavm_slots: BTreeMap<usize, (f64, f64)>,
    /// Wavelengths given by the `WAVL` column, in file order.
    wavl: Vec<(f64, f64)>,
    /// Weights given by `WWGT`, by 1-based slot.
    weights: BTreeMap<usize, f64>,
    /// The `XFLD`/`XFLN` column as last read.
    field_x: Option<Vec<f64>>,
    /// The `YFLD`/`YFLN` column as last read.
    field_y: Option<Vec<f64>>,
    /// Number of active fields declared by `FTYP`.
    declared_fields: Option<usize>,
    /// Number of active wavelengths declared by `FTYP`.
    declared_wavelengths: Option<usize>,
    /// Line of the `FTYP` record, for warnings about what it deactivates.
    ftyp_line: usize,
    /// The `PWAV` slot, 1-based, as written.
    primary_slot: Option<usize>,
    /// Line of the `PWAV` record, for warnings.
    primary_line: usize,
}

impl Reader {
    /// A reader for a fresh file.
    fn new() -> Self {
        Self {
            system: FormatOpticalSystem::default(),
            unit: LengthUnit::Millimetre,
            seen_surface: false,
            current: None,
            in_configurations: false,
            last_index: None,
            wavm_slots: BTreeMap::new(),
            wavl: Vec::new(),
            weights: BTreeMap::new(),
            field_x: None,
            field_y: None,
            declared_fields: None,
            declared_wavelengths: None,
            ftyp_line: 0,
            primary_slot: None,
            primary_line: 0,
        }
    }

    /// Record a note about data that was preserved rather than interpreted.
    fn warn(&mut self, line: usize, kind: WarningKind, detail: impl Into<String>) {
        self.system.warnings.push(Warning::new(line, kind, detail));
    }

    /// Note the solve or pickup fields of a record: they are preserved but not
    /// interpreted, and that must be visible to the caller.
    fn note_solves(&mut self, line: usize, operand: &'static str, solve: &[String]) {
        if !solve.is_empty() {
            self.warn(
                line,
                WarningKind::SolveNotInterpreted,
                format!("'{operand}' carries solve or pickup fields '{}'", solve.join(" ")),
            );
        }
    }

    /// Store a record this crate does not read, at the level it appeared.
    fn keep(&mut self, line: &str) {
        match self.current.as_mut() {
            Some(block) => block.surface.extra_lines.push(line.to_string()),
            None => self.system.extra_lines.push(line.to_string()),
        }
    }

    /// The surface block being read, or an error naming the operand that is
    /// out of place.
    fn surface_mut(&mut self, line: usize, operand: &'static str) -> Result<&mut InProgress, FormatParseError> {
        self.current.as_mut().ok_or_else(|| FormatParseError::SyntaxError {
            line,
            operand: operand.to_string(),
            message: "this record must appear after a SURF record".to_string(),
        })
    }

    /// Close the surface block being read.
    fn finish_surface(&mut self) -> Result<(), FormatParseError> {
        let Some(block) = self.current.take() else {
            return Ok(());
        };
        let InProgress {
            mut surface,
            mut parameters,
            xdat,
            type_line,
            xasphere_type,
            aperture_decenter,
            aperture_decenter_record,
        } = block;
        let unit_mm = self.unit.mm_per_unit();
        let mut parameter_solves = std::mem::take(&mut surface.solves.parameters);
        if surface.surface_type != SurfaceType::Binary2 {
            // Newer files write an unused `PARM 0 0` on every surface.
            parameters.retain(|p| p.index != 0 || p.value != 0.0 || !p.solve.is_empty());
        }
        if surface.surface_type != SurfaceType::ExtendedAsphere {
            for record in &xdat {
                match extra_power(surface.surface_type, record.term) {
                    Some(power) => {
                        surface
                            .extra_data
                            .insert(record.term, record.value * unit_mm.powi(power));
                    }
                    None if record.value == 0.0 => {}
                    None => {
                        return Err(FormatParseError::UnsupportedParameter {
                            line: record.line,
                            message: format!(
                                "XDAT {} has no meaning on a {} surface",
                                record.term, surface.surface_type
                            ),
                        });
                    }
                }
            }
        }
        match surface.surface_type {
            SurfaceType::Standard => {
                for parameter in &parameters {
                    if parameter.value != 0.0 || !parameter.solve.is_empty() {
                        let message = if parameter.value != 0.0 {
                            format!(
                                "non-zero PARM {} needs TYPE EVENASPH: a STANDARD surface has no shape parameters",
                                parameter.index
                            )
                        } else {
                            format!(
                                "PARM {} carries a solve on a STANDARD surface, which has no shape parameters",
                                parameter.index
                            )
                        };
                        return Err(FormatParseError::UnsupportedParameter {
                            line: parameter.line,
                            message,
                        });
                    }
                }
            }
            SurfaceType::EvenAsphere => {
                for parameter in &parameters {
                    if !(1..=8).contains(&parameter.index) {
                        return Err(FormatParseError::UnsupportedParameter {
                            line: parameter.line,
                            message: format!(
                                "PARM index {} is out of range (1 to 8 are the r^2 to r^16 terms)",
                                parameter.index
                            ),
                        });
                    }
                    // PARM k is the coefficient of r^(2k) in file units. In
                    // mm it is a_mm = a * unit_mm^(-(2k-1)), because z = a*r^(2k)
                    // must keep its meaning when both z and r are rescaled.
                    let exponent = -(2 * parameter.index as i32 - 1);
                    surface
                        .parameters
                        .insert(parameter.index, parameter.value * unit_mm.powi(exponent));
                    if !parameter.solve.is_empty() {
                        parameter_solves.insert(parameter.index, parameter.solve.clone());
                    }
                }
            }
            SurfaceType::ExtendedAsphere => {
                if xdat.is_empty() {
                    // A PARM-based XASPHERE alias: PARM 1..8 are the even
                    // r²..r¹⁶ terms, exactly as on EVENASPH.
                    let mut even = Vec::new();
                    for parameter in &parameters {
                        if !(1..=8).contains(&parameter.index) {
                            return Err(FormatParseError::UnsupportedParameter {
                                line: parameter.line,
                                message: format!(
                                    "PARM index {} is out of range (1 to 8 are the r^2 to r^16 terms)",
                                    parameter.index
                                ),
                            });
                        }
                        let slot = parameter.index - 1;
                        if even.len() <= slot {
                            even.resize(slot + 1, 0.0);
                        }
                        let exponent = -(2 * parameter.index as i32 - 1);
                        even[slot] = parameter.value * unit_mm.powi(exponent);
                        if !parameter.solve.is_empty() {
                            parameter_solves.insert(parameter.index, parameter.solve.clone());
                        }
                    }
                    trim_trailing_zeros(&mut even);
                    surface.extended_asphere = Some(FormatExtendedAsphere {
                        even_coefficients: even,
                        odd_coefficients: Vec::new(),
                    });
                } else {
                    if !parameters.is_empty() {
                        return Err(FormatParseError::UnsupportedParameter {
                            line: parameters[0].line,
                            message: "XDAT owns the polynomial terms of an extended asphere; PARM is not allowed on the same surface"
                                .to_string(),
                        });
                    }
                    // XDAT 1 is the number of terms and XDAT 2 the
                    // normalisation radius; term 3 onwards carries the
                    // coefficients in `(r/Rn)^p`. `XOSPHERE` terms are the
                    // consecutive powers r¹, r², …; `XASPHERE` terms are the
                    // even powers r², r⁴, ….
                    let mut map = BTreeMap::new();
                    for record in &xdat {
                        map.insert(record.term, record.value);
                    }
                    let radius = map
                        .get(&2)
                        .copied()
                        .filter(|value| value.is_finite() && *value > 0.0)
                        .unwrap_or(1.0);
                    let mut even: Vec<f64> = Vec::new();
                    let mut odd: Vec<f64> = Vec::new();
                    for (&term, &raw) in &map {
                        if term < 3 {
                            continue;
                        }
                        let power = if xasphere_type { 2 * (term - 2) } else { term - 2 };
                        if power == 0 {
                            continue;
                        }
                        if power > 512 {
                            return Err(FormatParseError::UnsupportedParameter {
                                line: xdat.iter().find(|record| record.term == term).map_or(0, |r| r.line),
                                message: format!(
                                    "XDAT term {term} implies r^{power}, beyond the 512th power this reader accepts"
                                ),
                            });
                        }
                        let value = raw / radius.powi(i32::try_from(power).unwrap_or(i32::MAX));
                        if power % 2 == 0 {
                            let slot = power / 2 - 1;
                            if even.len() <= slot {
                                even.resize(slot + 1, 0.0);
                            }
                            even[slot] += value;
                        } else {
                            let slot = (power - 1) / 2;
                            if odd.len() <= slot {
                                odd.resize(slot + 1, 0.0);
                            }
                            odd[slot] += value;
                        }
                    }
                    for (slot, value) in even.iter_mut().enumerate() {
                        let exponent = 1 - i32::try_from(2 * (slot + 1)).unwrap_or(i32::MAX);
                        *value *= unit_mm.powi(exponent);
                    }
                    for (slot, value) in odd.iter_mut().enumerate() {
                        let exponent = -i32::try_from(2 * slot).unwrap_or(i32::MAX);
                        *value *= unit_mm.powi(exponent);
                    }
                    trim_trailing_zeros(&mut even);
                    trim_trailing_zeros(&mut odd);
                    surface.extended_asphere = Some(FormatExtendedAsphere {
                        even_coefficients: even,
                        odd_coefficients: odd,
                    });
                }
            }
            SurfaceType::CoordinateBreak => {
                let mut coordinate_break = FormatCoordinateBreak::default();
                for parameter in &parameters {
                    let length = parameter.value * unit_mm;
                    match parameter.index {
                        1 => coordinate_break.decenter_x_mm = length,
                        2 => coordinate_break.decenter_y_mm = length,
                        3 => coordinate_break.tilt_x_deg = parameter.value,
                        4 => coordinate_break.tilt_y_deg = parameter.value,
                        5 => coordinate_break.tilt_z_deg = parameter.value,
                        6 => {
                            coordinate_break.order = if parameter.value == 0.0 {
                                CoordinateBreakOrder::DecenterThenTilt
                            } else {
                                CoordinateBreakOrder::TiltThenDecenter
                            };
                        }
                        other => {
                            return Err(FormatParseError::UnsupportedParameter {
                                line: parameter.line,
                                message: format!(
                                    "PARM {other} has no meaning on a COORDBRK surface (1 to 6 are decenter x, decenter y, tilt x, tilt y, tilt z and order)"
                                ),
                            });
                        }
                    }
                }
                surface.coordinate_break = Some(coordinate_break);
            }
            SurfaceType::DiffractionGrating => {
                surface.diffraction_grating = Some(read_grating(&parameters)?);
            }
            SurfaceType::Biconic => {
                // Zemax BICONICX layout: CURV/CONI are the y meridian,
                // PARM 1 the x radius (0 = infinite) and PARM 2 the x conic.
                // PARM 3 onwards are aperture parameters this crate does not
                // interpret: they stay in `parameters` verbatim for a round
                // trip, and a non-millimetre file carrying one non-zero is
                // refused (its unit exponent is not known).
                let mut radius_x_mm = f64::INFINITY;
                let mut conic_x = 0.0;
                for parameter in &parameters {
                    match parameter.index {
                        1 => {
                            radius_x_mm = if parameter.value == 0.0 {
                                f64::INFINITY
                            } else {
                                parameter.value * unit_mm
                            };
                        }
                        2 => conic_x = parameter.value,
                        other_index => {
                            if self.unit != LengthUnit::Millimetre && parameter.value != 0.0 {
                                return Err(FormatParseError::UnsupportedParameter {
                                    line: parameter.line,
                                    message: format!(
                                        "the unit exponent of PARM {other_index} on a BICONIC surface is not known, so a file in {} cannot be rescaled to mm",
                                        self.unit_name()
                                    ),
                                });
                            }
                            surface.parameters.insert(parameter.index, parameter.value);
                        }
                    }
                    if !parameter.solve.is_empty() {
                        parameter_solves.insert(parameter.index, parameter.solve.clone());
                    }
                }
                surface.biconic = Some(FormatBiconic {
                    radius_x_mm,
                    conic_x,
                    radius_y_mm: surface.radius_mm(),
                    conic_y: surface.conic_constant,
                });
            }
            SurfaceType::Toroidal => {
                // Zemax TOROIDAL layout: CURV/CONI are the base curve in the
                // y–z plane, PARM 1 the radius of rotation (0 = infinite),
                // PARM 2 to 8 the coefficients of y² to y¹⁴. PARM 0 says
                // whether Zernike terms continue past their norm radius.
                let mut rotation_radius_mm = f64::INFINITY;
                let mut y_polynomial: Vec<f64> = Vec::new();
                for parameter in &parameters {
                    match parameter.index {
                        1 => {
                            rotation_radius_mm = if parameter.value == 0.0 {
                                f64::INFINITY
                            } else {
                                parameter.value * unit_mm
                            };
                        }
                        0 => {
                            surface.parameters.insert(0, parameter.value);
                        }
                        index @ 2..=8 => {
                            let slot = index - 2;
                            if y_polynomial.len() <= slot {
                                y_polynomial.resize(slot + 1, 0.0);
                            }
                            let power = parameter_power(SurfaceType::Toroidal, index).unwrap_or(0);
                            y_polynomial[slot] = parameter.value * unit_mm.powi(power);
                        }
                        _ if parameter.value == 0.0 && parameter.solve.is_empty() => {}
                        other_index => {
                            return Err(FormatParseError::UnsupportedParameter {
                                line: parameter.line,
                                message: format!(
                                    "PARM {other_index} has no meaning on a TOROIDAL surface (1 is the rotation radius, 2 to 8 the y polynomial)"
                                ),
                            });
                        }
                    }
                    if !parameter.solve.is_empty() {
                        parameter_solves.insert(parameter.index, parameter.solve.clone());
                    }
                }
                surface.toroidal = Some(FormatToroidal {
                    rotation_radius_mm,
                    base_radius_mm: surface.radius_mm(),
                    base_conic: surface.conic_constant,
                    y_polynomial,
                });
            }
            other => {
                for parameter in &parameters {
                    let unused = parameter.value == 0.0 && parameter.solve.is_empty();
                    let Some(power) = parameter_power(other, parameter.index) else {
                        if unused {
                            continue;
                        }
                        return Err(FormatParseError::UnsupportedParameter {
                            line: parameter.line,
                            message: format!("PARM {} has no meaning on a {other} surface", parameter.index),
                        });
                    };
                    surface
                        .parameters
                        .insert(parameter.index, parameter.value * unit_mm.powi(power));
                    if !parameter.solve.is_empty() {
                        parameter_solves.insert(parameter.index, parameter.solve.clone());
                    }
                }
            }
        }
        if is_parametric(surface.surface_type) || surface.surface_type == SurfaceType::Toroidal {
            surface
                .profile()
                .map_err(|message| FormatParseError::UnsupportedParameter {
                    line: type_line,
                    message: format!("{} surface: {message}", surface.surface_type),
                })?;
        }
        surface.solves.parameters = parameter_solves;
        if let Some((x, y)) = aperture_decenter {
            match surface.aperture.as_mut() {
                Some(aperture) => {
                    aperture.decenter_x_mm = x;
                    aperture.decenter_y_mm = y;
                }
                None => {
                    // A decenter with no aperture affects nothing, but the
                    // record is kept so that a round trip writes it back.
                    let warn_line = match aperture_decenter_record {
                        Some((source_line, record)) => {
                            surface.extra_lines.push(record);
                            source_line
                        }
                        None => 0,
                    };
                    self.warn(
                        warn_line,
                        WarningKind::UnmodelledOperand,
                        "OBDC decenter without a clear aperture",
                    );
                }
            }
        }
        if let Some(index) = surface.index {
            self.last_index = Some(index);
        }
        self.system.surfaces.push(surface);
        Ok(())
    }

    /// The name of the length unit, for messages.
    fn unit_name(&self) -> &'static str {
        match self.unit {
            LengthUnit::Millimetre => "MM",
            LengthUnit::Centimetre => "CM",
            LengthUnit::Metre => "M",
            LengthUnit::Inch => "IN",
        }
    }

    /// Read one line. `line_no` is 1-based.
    fn line(&mut self, line_no: usize, raw: &str) -> Result<(), FormatParseError> {
        let line = raw.trim();
        if line.is_empty() {
            return Ok(());
        }
        if line.starts_with('!') || line.starts_with('#') {
            self.keep(line);
            return Ok(());
        }
        let mut tokens = line.split_whitespace();
        let key = tokens.next().unwrap_or_default().to_ascii_uppercase();
        let args: Vec<&str> = tokens.collect();
        let unit_mm = self.unit.mm_per_unit();
        if self.in_configurations && key != "SURF" {
            // The operands of the multi-configuration table name surfaces and
            // values of the other configurations; `APER`, `WAVE` and the like
            // are not records of this one.
            self.keep(line);
            return Ok(());
        }
        match key.as_str() {
            "MNUM" => {
                self.finish_surface()?;
                self.in_configurations = true;
                self.keep(line);
            }
            "MODE" => self.read_mode(line_no, &args)?,
            "UNIT" => self.read_unit(line_no, &args)?,
            "NAME" => {
                let name = unquote(&args.join(" ")).to_string();
                match self.current.as_mut() {
                    Some(block) => block.surface.name = Some(name),
                    None => self.system.name = name,
                }
            }
            "COMM" => {
                let comment = args.join(" ");
                match self.current.as_mut() {
                    Some(block) => block.surface.comment = Some(comment),
                    // A note before the first surface belongs to the system, and
                    // the system has no comment field: keep the record.
                    None => self.keep(line),
                }
            }
            "ENPD" => {
                let diameter = parse_scaled(&args, line_no, "ENPD", self.unit)?;
                self.system.entrance_pupil_diameter_mm = Some(diameter);
            }
            "FNUM" => {
                self.system.f_number = Some(parse_f64(&args, 0, line_no, "FNUM")?);
            }
            "FTYP" => self.read_field_type(line_no, &args)?,
            "XFLD" | "XFLN" => {
                let operand = if key == "XFLN" { "XFLN" } else { "XFLD" };
                self.field_x = Some(parse_column(&args, line_no, operand)?);
            }
            "YFLD" | "YFLN" => {
                let operand = if key == "YFLN" { "YFLN" } else { "YFLD" };
                self.field_y = Some(parse_column(&args, line_no, operand)?);
            }
            "WWGT" => {
                for (slot, token) in args.iter().enumerate() {
                    let weight: f64 = token.parse().map_err(|_| FormatParseError::InvalidFloat {
                        line: line_no,
                        operand: "WWGT",
                        token: (*token).to_string(),
                    })?;
                    self.weights.insert(slot + 1, weight);
                }
            }
            "WAVL" => self.read_wavl(line_no, &args)?,
            "WAVM" => self.read_wavm(line_no, &args)?,
            "PWAV" => {
                let slot = parse_usize(&args, 0, line_no, "PWAV")?;
                self.primary_slot = Some(slot);
                self.primary_line = line_no;
            }
            "GCAT" => {
                self.system.glass_catalogs.extend(args.iter().map(|a| (*a).to_string()));
            }
            "SURF" => self.read_surf(line_no, &args)?,
            "TYPE" => self.read_surface_type(line_no, &args)?,
            "CURV" => {
                let (value, solve) = parse_with_solve(&args, line_no, "CURV")?;
                self.note_solves(line_no, "CURV", &solve);
                let block = self.surface_mut(line_no, "CURV")?;
                block.surface.curvature_per_mm = value / unit_mm;
                block.surface.solves.curvature = solve;
            }
            "DISZ" => {
                let (thickness, solve) = parse_thickness(&args, line_no, unit_mm)?;
                self.note_solves(line_no, "DISZ", &solve);
                let block = self.surface_mut(line_no, "DISZ")?;
                block.surface.thickness_mm = thickness;
                block.surface.solves.thickness = solve;
            }
            "CONI" => {
                let (value, solve) = parse_with_solve(&args, line_no, "CONI")?;
                self.note_solves(line_no, "CONI", &solve);
                let block = self.surface_mut(line_no, "CONI")?;
                block.surface.conic_constant = value;
                block.surface.solves.conic = solve;
            }
            "DIAM" => {
                let (value, solve) = parse_with_solve(&args, line_no, "DIAM")?;
                self.note_solves(line_no, "DIAM", &solve);
                let block = self.surface_mut(line_no, "DIAM")?;
                block.surface.semi_diameter_mm = value * unit_mm;
                block.surface.solves.semi_diameter = solve;
            }
            "GLAS" => self.read_glass(line_no, &args)?,
            "STOP" => {
                self.surface_mut(line_no, "STOP")?.surface.is_stop = true;
            }
            "COAT" => {
                let token = args.first().copied().ok_or(FormatParseError::MissingOperandValue {
                    line: line_no,
                    operand: "COAT",
                })?;
                let name = unquote(token).to_string();
                let block = self.surface_mut(line_no, "COAT")?;
                block.surface.coating = if name.is_empty() { None } else { Some(name) };
            }
            "PARM" => self.read_parameter(line_no, &args)?,
            "XDAT" => self.read_xdat(line_no, &args)?,
            "APER" => self.read_aperture(line_no, &args)?,
            "CLAP" => self.read_circular_aperture(line_no, &args, false)?,
            "OBSC" => self.read_circular_aperture(line_no, &args, true)?,
            "FLAP" => self.read_floating_aperture(line_no, &args)?,
            "SQAP" => self.read_rectangular_aperture(line_no, &args, false)?,
            "SQOB" => self.read_rectangular_aperture(line_no, &args, true)?,
            "ELAP" => self.read_elliptical_aperture(line_no, &args, false)?,
            "ELOB" => self.read_elliptical_aperture(line_no, &args, true)?,
            "OBDC" => self.read_aperture_decenter(line_no, line, &args)?,
            "SPID" => {
                return Err(FormatParseError::UnsupportedAperture {
                    line: line_no,
                    operand: "SPID",
                });
            }
            "USAP" => {
                return Err(FormatParseError::UnsupportedAperture {
                    line: line_no,
                    operand: "USAP",
                });
            }
            "HIDE" => {
                // The seventh field of HIDE is "Ignore This Surface", which
                // removes the surface from the trace.
                if args.get(6).is_some_and(|flag| *flag == "1") {
                    return Err(FormatParseError::IgnoredSurface { line: line_no });
                }
                self.keep(line);
            }
            _ => {
                let kind = if SOLVE_OPERANDS.contains(&key.as_str()) {
                    Some(WarningKind::SolveNotInterpreted)
                } else if PICKUP_OPERANDS.contains(&key.as_str()) {
                    Some(WarningKind::PickupNotInterpreted)
                } else if UNMODELLED_GEOMETRY_OPERANDS.contains(&key.as_str()) {
                    Some(WarningKind::UnmodelledOperand)
                } else {
                    None
                };
                if let Some(kind) = kind {
                    self.warn(line_no, kind, format!("'{key}' is preserved verbatim"));
                }
                self.keep(line);
            }
        }
        Ok(())
    }
}

/// Read a `.zmx` document.
///
/// The text must be decoded first; see [`crate::text::decode`] for the bytes a
/// Windows tool may have written.
///
/// # Errors
///
/// Returns a [`FormatParseError`] carrying the 1-based line and the operand for
/// every record the reader cannot honour. A file with no surface is
/// [`FormatParseError::NoSurfaces`].
pub fn read(text: &str) -> Result<FormatOpticalSystem, FormatParseError> {
    let text = text.trim_start_matches('\u{feff}');
    let mut reader = Reader::new();
    for (index, raw) in text.lines().enumerate() {
        reader.line(index + 1, raw)?;
    }
    reader.finish_surface()?;
    if reader.system.surfaces.is_empty() {
        return Err(FormatParseError::NoSurfaces);
    }
    reader.finish_wavelengths();
    reader.finish_fields();
    Ok(reader.system)
}

impl Reader {
    /// `MODE` must be `SEQ`; a non-sequential file has no surface order.
    fn read_mode(&mut self, line: usize, args: &[&str]) -> Result<(), FormatParseError> {
        let mode = args.first().copied().unwrap_or_default();
        if !mode.eq_ignore_ascii_case("SEQ") {
            return Err(FormatParseError::UnsupportedMode {
                line,
                mode: mode.to_string(),
            });
        }
        Ok(())
    }

    /// `UNIT` sets the length unit for the whole file and must come first.
    fn read_unit(&mut self, line: usize, args: &[&str]) -> Result<(), FormatParseError> {
        if self.seen_surface {
            return Err(FormatParseError::UnitAfterSurface { line });
        }
        let token = args
            .first()
            .copied()
            .ok_or(FormatParseError::MissingOperandValue { line, operand: "UNIT" })?;
        let unit = LengthUnit::parse(token).ok_or_else(|| FormatParseError::UnsupportedUnit {
            line,
            unit: token.to_string(),
        })?;
        self.unit = unit;
        if args.len() > 1 {
            // The rest of a UNIT record lists the units of the other editors.
            // They do not scale the geometry, and this reader does not keep
            // them.
            self.warn(
                line,
                WarningKind::IgnoredTokens,
                format!("UNIT display units '{}' are not preserved", args[1..].join(" ")),
            );
        }
        Ok(())
    }

    /// `FTYP` gives the field type and how many fields and wavelengths are
    /// active.
    fn read_field_type(&mut self, line: usize, args: &[&str]) -> Result<(), FormatParseError> {
        let token = args
            .first()
            .copied()
            .ok_or(FormatParseError::MissingOperandValue { line, operand: "FTYP" })?;
        self.system.field_type = Some(FormatFieldType {
            kind: FieldType::from_token(token),
            arguments: args[1..].iter().map(|a| (*a).to_string()).collect(),
        });
        self.ftyp_line = line;
        self.declared_fields = declared_count(args.get(1), line, "FTYP")?;
        self.declared_wavelengths = declared_count(args.get(2), line, "FTYP")?;
        Ok(())
    }

    /// `WAVL` is either one wavelength with its weight or a list of
    /// wavelengths whose weights come from `WWGT`.
    fn read_wavl(&mut self, line: usize, args: &[&str]) -> Result<(), FormatParseError> {
        if args.is_empty() {
            return Err(FormatParseError::MissingOperandValue { line, operand: "WAVL" });
        }
        let mut values = Vec::with_capacity(args.len());
        for token in args {
            values.push(token.parse::<f64>().map_err(|_| FormatParseError::InvalidFloat {
                line,
                operand: "WAVL",
                token: (*token).to_string(),
            })?);
        }
        if values.len() <= 2 {
            let weight = values.get(1).copied().unwrap_or(1.0);
            self.wavl.push((values[0], weight));
        } else {
            // A list of three or more numbers cannot be one wavelength and a
            // weight; it is the legacy column of wavelengths.
            for value in values {
                self.wavl.push((value, 1.0));
            }
        }
        Ok(())
    }

    /// `WAVM <slot> <micrometres> [weight]` indexes a wavelength slot; the
    /// list form `WAVM <micrometres> ...` fills slots in order.
    fn read_wavm(&mut self, line: usize, args: &[&str]) -> Result<(), FormatParseError> {
        let first = args
            .first()
            .copied()
            .ok_or(FormatParseError::MissingOperandValue { line, operand: "WAVM" })?;
        let indexed = first.parse::<usize>().is_ok() && args.len() >= 2;
        if indexed {
            let slot = parse_usize(args, 0, line, "WAVM")?;
            if slot == 0 {
                return Err(FormatParseError::InvalidInteger {
                    line,
                    operand: "WAVM",
                    token: "0".to_string(),
                });
            }
            let value = parse_f64(args, 1, line, "WAVM")?;
            let weight = match args.get(2) {
                Some(token) => token.parse::<f64>().map_err(|_| FormatParseError::InvalidFloat {
                    line,
                    operand: "WAVM",
                    token: (*token).to_string(),
                })?,
                None => 1.0,
            };
            self.wavm_slots.insert(slot, (value, weight));
        } else {
            for (index, token) in args.iter().enumerate() {
                let value: f64 = token.parse().map_err(|_| FormatParseError::InvalidFloat {
                    line,
                    operand: "WAVM",
                    token: (*token).to_string(),
                })?;
                self.wavm_slots.insert(index + 1, (value, 1.0));
            }
        }
        Ok(())
    }

    /// `SURF` starts a surface block; the index must not go backwards.
    fn read_surf(&mut self, line: usize, args: &[&str]) -> Result<(), FormatParseError> {
        self.finish_surface()?;
        self.seen_surface = true;
        self.in_configurations = false;
        let index = match args.first() {
            Some(token) => {
                let index = token.parse::<usize>().map_err(|_| FormatParseError::InvalidInteger {
                    line,
                    operand: "SURF",
                    token: (*token).to_string(),
                })?;
                if self.last_index.is_some_and(|last| index <= last) {
                    return Err(FormatParseError::InvalidSurfaceIndex { line, index });
                }
                Some(index)
            }
            None => None,
        };
        self.current = Some(InProgress {
            surface: FormatSurface {
                index,
                ..FormatSurface::default()
            },
            ..InProgress::default()
        });
        Ok(())
    }

    /// `TYPE` names the surface profile.
    fn read_surface_type(&mut self, line: usize, args: &[&str]) -> Result<(), FormatParseError> {
        let token = args
            .first()
            .copied()
            .ok_or(FormatParseError::MissingOperandValue { line, operand: "TYPE" })?;
        let surface_type =
            SurfaceType::from_mnemonic(token).ok_or_else(|| FormatParseError::UnsupportedSurfaceType {
                line,
                surface_type: token.to_string(),
            })?;
        self.surface_mut(line, "TYPE")?.surface.surface_type = surface_type;
        let block = self.current.as_mut().ok_or_else(|| FormatParseError::SyntaxError {
            line,
            operand: "TYPE".to_string(),
            message: "this record must appear after a SURF record".to_string(),
        })?;
        block.type_line = line;
        block.xasphere_type = token.eq_ignore_ascii_case("XASPHERE");
        Ok(())
    }

    /// `XDAT <term> <value>` is a term count, normalisation radius or
    /// coefficient; its meaning depends on the surface type, so it is resolved
    /// when the surface block ends.
    fn read_xdat(&mut self, line: usize, args: &[&str]) -> Result<(), FormatParseError> {
        let term = parse_usize(args, 0, line, "XDAT")?;
        if term == 0 {
            return Err(FormatParseError::InvalidInteger {
                line,
                operand: "XDAT",
                token: "0".to_string(),
            });
        }
        let value = parse_f64(args, 1, line, "XDAT")?;
        self.surface_mut(line, "XDAT")?
            .xdat
            .push(PendingXdat { line, term, value });
        Ok(())
    }

    /// `GLAS` names the material after the surface; `MIRROR` is a mirror.
    fn read_glass(&mut self, line: usize, args: &[&str]) -> Result<(), FormatParseError> {
        let token = args
            .first()
            .copied()
            .ok_or(FormatParseError::MissingOperandValue { line, operand: "GLAS" })?;
        let name = unquote(token).to_string();
        let block = self.surface_mut(line, "GLAS")?;
        block.surface.glass = if name.is_empty() || name.eq_ignore_ascii_case("AIR") {
            None
        } else {
            Some(FormatGlass {
                name,
                arguments: args[1..].iter().map(|a| (*a).to_string()).collect(),
            })
        };
        Ok(())
    }

    /// `PARM <index> <value>` is a shape parameter, resolved when the surface
    /// block ends because its meaning depends on the surface type.
    fn read_parameter(&mut self, line: usize, args: &[&str]) -> Result<(), FormatParseError> {
        let index = parse_usize(args, 0, line, "PARM")?;
        let value = parse_f64(args, 1, line, "PARM")?;
        let solve = solve_fields(&args[2..]);
        self.note_solves(line, "PARM", &solve);
        self.surface_mut(line, "PARM")?.parameters.push(PendingParameter {
            line,
            index,
            value,
            solve,
        });
        Ok(())
    }

    /// `APER` is an operand of the multi-configuration table, which is kept
    /// verbatim. On a surface it is not a record, and reading one would mean
    /// guessing which aperture it describes.
    fn read_aperture(&mut self, line: usize, _args: &[&str]) -> Result<(), FormatParseError> {
        Err(FormatParseError::UnsupportedAperture { line, operand: "APER" })
    }

    /// `CLAP <r_min> <r_max>` is a clear circular aperture; `OBSC` blocks the
    /// rays between the two radii instead of outside them.
    fn read_circular_aperture(
        &mut self,
        line: usize,
        args: &[&str],
        obscuration: bool,
    ) -> Result<(), FormatParseError> {
        let operand = if obscuration { "OBSC" } else { "CLAP" };
        let inner = parse_scaled(args, line, operand, self.unit)?;
        let outer = parse_scaled_at(args, 1, line, operand, self.unit)?;
        if args.len() > 2 {
            self.warn(
                line,
                WarningKind::IgnoredTokens,
                format!("{operand} pickup field '{}' is not interpreted", args[2]),
            );
        }
        let aperture = if inner > 0.0 {
            Aperture::annular(inner, outer)
        } else {
            Aperture::circular(outer)
        };
        let aperture = if obscuration { aperture.obscuration() } else { aperture };
        self.set_aperture(line, operand, aperture, false)
    }

    /// `FLAP <shape> <radius>` is a clear aperture whose radius follows the ray
    /// footprint.
    fn read_floating_aperture(&mut self, line: usize, args: &[&str]) -> Result<(), FormatParseError> {
        let shape = args.first().copied().unwrap_or_default();
        if !(shape.is_empty() || shape == "0") {
            return Err(FormatParseError::UnsupportedAperture { line, operand: "FLAP" });
        }
        let radius = parse_scaled_at(args, 1, line, "FLAP", self.unit)?;
        self.set_aperture(line, "FLAP", Aperture::circular(radius), true)
    }

    /// `SQAP <x half> <y half>` is a rectangular clear aperture; `SQOB` blocks
    /// inside it.
    fn read_rectangular_aperture(
        &mut self,
        line: usize,
        args: &[&str],
        obscuration: bool,
    ) -> Result<(), FormatParseError> {
        let operand = if obscuration { "SQOB" } else { "SQAP" };
        let half_width = parse_scaled(args, line, operand, self.unit)?;
        let half_height = parse_scaled_at(args, 1, line, operand, self.unit)?;
        let aperture = Aperture::rectangular(half_width, half_height);
        let aperture = if obscuration { aperture.obscuration() } else { aperture };
        self.set_aperture(line, operand, aperture, false)
    }

    /// `ELAP <x half> <y half>` is an elliptical clear aperture; `ELOB` blocks
    /// inside it.
    fn read_elliptical_aperture(
        &mut self,
        line: usize,
        args: &[&str],
        obscuration: bool,
    ) -> Result<(), FormatParseError> {
        let operand = if obscuration { "ELOB" } else { "ELAP" };
        let semi_x = parse_scaled(args, line, operand, self.unit)?;
        let semi_y = parse_scaled_at(args, 1, line, operand, self.unit)?;
        let aperture = Aperture::elliptical(semi_x, semi_y);
        let aperture = if obscuration { aperture.obscuration() } else { aperture };
        self.set_aperture(line, operand, aperture, false)
    }

    /// `OBDC <x> <y>` moves the clear aperture of the current surface.
    fn read_aperture_decenter(&mut self, line: usize, raw: &str, args: &[&str]) -> Result<(), FormatParseError> {
        let x = parse_scaled(args, line, "OBDC", self.unit)?;
        let y = parse_scaled_at(args, 1, line, "OBDC", self.unit)?;
        let block = self.surface_mut(line, "OBDC")?;
        block.aperture_decenter = Some((x, y));
        block.aperture_decenter_record = Some((line, raw.to_string()));
        if let Some(aperture) = block.surface.aperture.as_mut() {
            aperture.decenter_x_mm = x;
            aperture.decenter_y_mm = y;
        }
        Ok(())
    }

    /// Store the clear aperture of the current surface, with the decenter that
    /// `OBDC` may already have given.
    fn set_aperture(
        &mut self,
        line: usize,
        operand: &'static str,
        mut aperture: Aperture,
        floating: bool,
    ) -> Result<(), FormatParseError> {
        let block = self.surface_mut(line, operand)?;
        if let Some((x, y)) = block.aperture_decenter {
            aperture.decenter_x_mm = x;
            aperture.decenter_y_mm = y;
        }
        block.surface.aperture = Some(aperture);
        block.surface.aperture_is_floating = floating;
        Ok(())
    }

    /// Build the wavelength list from `WAVM`, `WAVL`, `WWGT` and the count
    /// `FTYP` declares.
    fn finish_wavelengths(&mut self) {
        // WAVL fills the slots WAVM leaves free, in file order.
        let mut slots: BTreeMap<usize, (f64, f64)> = BTreeMap::new();
        let mut next = 1;
        for (value, weight) in &self.wavl {
            while self.wavm_slots.contains_key(&next) {
                next += 1;
            }
            let weight = self.weights.get(&next).copied().unwrap_or(*weight);
            slots.insert(next, (*value, weight));
            next += 1;
        }
        for (slot, (value, weight)) in &self.wavm_slots {
            slots.insert(*slot, (*value, *weight));
        }
        let declared = self.declared_wavelengths;
        let total = slots.len();
        let mut wavelengths: Vec<FormatWavelength> = Vec::with_capacity(total);
        for (slot, (micrometres, weight)) in slots {
            if declared.is_some_and(|n| slot > n) {
                continue;
            }
            wavelengths.push(FormatWavelength {
                nanometres: micrometres * 1000.0,
                weight,
            });
        }
        if wavelengths.len() < total {
            self.warn(
                self.ftyp_line,
                WarningKind::InactiveDataDropped,
                format!(
                    "FTYP declares {} active wavelengths, so the {} inactive ones defined by the file are not read",
                    declared.unwrap_or(0),
                    total - wavelengths.len()
                ),
            );
        }
        self.system.wavelengths = wavelengths;
        if let Some(slot) = self.primary_slot {
            if slot == 0 || slot > self.system.wavelengths.len() {
                self.warn(
                    self.primary_line,
                    WarningKind::DanglingIndex,
                    format!(
                        "PWAV {slot} names no wavelength: the file defines {}",
                        self.system.wavelengths.len()
                    ),
                );
            } else {
                self.system.primary_wavelength = Some(slot - 1);
            }
        }
    }

    /// Build the field list from the `XFLD`/`YFLD` columns and the count `FTYP`
    /// declares.
    fn finish_fields(&mut self) {
        let x = self.field_x.take().unwrap_or_default();
        let y = self.field_y.take().unwrap_or_default();
        let available = x.len().max(y.len());
        let count = match self.declared_fields {
            Some(declared) if declared > 0 => declared.min(available),
            _ => available,
        };
        let mut fields = Vec::with_capacity(count);
        for index in 0..count {
            fields.push(FormatField {
                x: x.get(index).copied().unwrap_or(0.0),
                y: y.get(index).copied().unwrap_or(0.0),
            });
        }
        if fields.len() < available {
            self.warn(
                self.ftyp_line,
                WarningKind::InactiveDataDropped,
                format!(
                    "FTYP declares {count} active fields, so the {} inactive ones are not read",
                    available - fields.len()
                ),
            );
        }
        self.system.fields = fields;
    }
}

/// The line density and diffraction order of a `DGRATING` surface, from its
/// `PARM` records.
///
/// Zemax writes `PARM 1` as the grating frequency in lines per micrometre —
/// per micrometre whatever the file's `UNIT`, which is why this needs no
/// rescaling — and `PARM 2` as the diffraction order the design diffracts
/// into. Both are required: a grating with neither is a plane, and reading one
/// as a plane would trace another system.
fn read_grating(parameters: &[PendingParameter]) -> Result<FormatDiffractionGrating, FormatParseError> {
    let mut lines_per_um = None;
    let mut order = None;
    for parameter in parameters {
        match parameter.index {
            1 => {
                if parameter.value <= 0.0 {
                    return Err(FormatParseError::UnsupportedParameter {
                        line: parameter.line,
                        message: format!(
                            "PARM 1 of a DGRATING surface is its line density in lines per \
                             micrometre, so it must be positive, not {}",
                            parameter.value
                        ),
                    });
                }
                lines_per_um = Some(parameter.value);
            }
            2 => {
                if parameter.value.fract() != 0.0
                    || parameter.value < f64::from(i32::MIN)
                    || parameter.value > f64::from(i32::MAX)
                {
                    return Err(FormatParseError::UnsupportedParameter {
                        line: parameter.line,
                        message: format!(
                            "PARM 2 of a DGRATING surface is its diffraction order, so it must be \
                             a whole number, not {}",
                            parameter.value
                        ),
                    });
                }
                order = Some(parameter.value as i32);
            }
            // A parameter the file leaves at zero changes nothing, so it is
            // not worth an error; anything else on this surface would be a
            // drop, which this reader never does in silence.
            _ if parameter.value == 0.0 => {}
            other => {
                return Err(FormatParseError::UnsupportedParameter {
                    line: parameter.line,
                    message: format!(
                        "PARM {other} has no meaning on a DGRATING surface (1 is the line density \
                         in lines per micrometre and 2 the diffraction order)"
                    ),
                });
            }
        }
    }
    let Some(lines_per_um) = lines_per_um else {
        return Err(FormatParseError::UnsupportedParameter {
            line: parameters.first().map_or(0, |parameter| parameter.line),
            message: "a DGRATING surface needs PARM 1, its line density in lines per micrometre, \
                      or there is no grating to trace"
                .to_string(),
        });
    };
    let Some(order) = order else {
        return Err(FormatParseError::UnsupportedParameter {
            line: parameters.first().map_or(0, |parameter| parameter.line),
            message: "a DGRATING surface needs PARM 2, the diffraction order to trace".to_string(),
        });
    };
    Ok(FormatDiffractionGrating { lines_per_um, order })
}

/// Drop zero coefficients from the high-order end of a power series.
fn trim_trailing_zeros(values: &mut Vec<f64>) {
    while values.last().is_some_and(|value| *value == 0.0) {
        values.pop();
    }
}

/// Strip one pair of surrounding double quotes, as Zemax writes them around
/// names that contain spaces or are empty.
fn unquote(text: &str) -> &str {
    text.strip_prefix('"').and_then(|t| t.strip_suffix('"')).unwrap_or(text)
}

/// A finite number at `index`, or an error naming the operand.
fn parse_f64(args: &[&str], index: usize, line: usize, operand: &'static str) -> Result<f64, FormatParseError> {
    let token = args
        .get(index)
        .ok_or(FormatParseError::MissingOperandValue { line, operand })?;
    let value: f64 = token.parse().map_err(|_| FormatParseError::InvalidFloat {
        line,
        operand,
        token: (*token).to_string(),
    })?;
    if !value.is_finite() {
        return Err(FormatParseError::NonFiniteNumber {
            line,
            operand,
            token: (*token).to_string(),
        });
    }
    Ok(value)
}

/// A finite number at `index` converted from the file's length unit to mm.
fn parse_scaled_at(
    args: &[&str],
    index: usize,
    line: usize,
    operand: &'static str,
    unit: LengthUnit,
) -> Result<f64, FormatParseError> {
    Ok(parse_f64(args, index, line, operand)? * unit.mm_per_unit())
}

/// The first argument of a record, converted to mm.
fn parse_scaled(args: &[&str], line: usize, operand: &'static str, unit: LengthUnit) -> Result<f64, FormatParseError> {
    parse_scaled_at(args, 0, line, operand, unit)
}

/// A non-negative integer at `index`.
fn parse_usize(args: &[&str], index: usize, line: usize, operand: &'static str) -> Result<usize, FormatParseError> {
    let token = args
        .get(index)
        .ok_or(FormatParseError::MissingOperandValue { line, operand })?;
    token.parse().map_err(|_| FormatParseError::InvalidInteger {
        line,
        operand,
        token: (*token).to_string(),
    })
}

/// The fields of a numeric record after the value, if they mean anything.
///
/// Zemax writes a solver or a pickup as extra numbers (and sometimes an empty
/// quoted string) after the value. A record of zeros is what it writes when
/// there is none, so only the presence of a non-zero or non-numeric field
/// counts as a solve.
fn solve_fields(fields: &[&str]) -> Vec<String> {
    if fields
        .iter()
        .all(|field| field.parse::<f64>().is_ok_and(|value| value == 0.0))
    {
        Vec::new()
    } else {
        fields.iter().map(|field| (*field).to_string()).collect()
    }
}

/// A thickness, which may be the word `INFINITY`, with its solve fields.
fn parse_thickness(args: &[&str], line: usize, unit_mm: f64) -> Result<(f64, Vec<String>), FormatParseError> {
    let token = args
        .first()
        .ok_or(FormatParseError::MissingOperandValue { line, operand: "DISZ" })?;
    if token.eq_ignore_ascii_case("INFINITY") || token.eq_ignore_ascii_case("INF") {
        return Ok((f64::INFINITY, solve_fields(&args[1..])));
    }
    parse_with_solve(args, line, "DISZ").map(|(value, solve)| (value * unit_mm, solve))
}

/// A value with its solve fields, as one record carries them.
fn parse_with_solve(args: &[&str], line: usize, operand: &'static str) -> Result<(f64, Vec<String>), FormatParseError> {
    let value = parse_f64(args, 0, line, operand)?;
    Ok((value, solve_fields(&args[1..])))
}

/// A column of numbers, as a field record gives them.
fn parse_column(args: &[&str], line: usize, operand: &'static str) -> Result<Vec<f64>, FormatParseError> {
    if args.is_empty() {
        return Err(FormatParseError::MissingOperandValue { line, operand });
    }
    args.iter()
        .map(|token| {
            token.parse::<f64>().map_err(|_| FormatParseError::InvalidFloat {
                line,
                operand,
                token: (*token).to_string(),
            })
        })
        .collect()
}

/// A count `FTYP` declares, where zero means "not declared".
fn declared_count(token: Option<&&str>, line: usize, operand: &'static str) -> Result<Option<usize>, FormatParseError> {
    match token {
        Some(text) => {
            let count: usize = text.parse().map_err(|_| FormatParseError::InvalidInteger {
                line,
                operand,
                token: (*text).to_string(),
            })?;
            Ok((count > 0).then_some(count))
        }
        None => Ok(None),
    }
}

mod write;

pub use write::write;
