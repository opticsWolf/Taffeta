// Adapted from OpticsLab @ c17e08a5, crates/optics-formats/src/serializer.rs and tpt-optics @ 2169dbe7,
// crates/tpt-optics-io/src/zmx.rs (MIT OR Apache-2.0).
//! Writing a [`FormatOpticalSystem`] back to `.zmx` text.

use std::fmt::Write as _;

use taffeta_core::aperture::ApertureShape;

use crate::model::{
    CoordinateBreakOrder, FormatCoordinateBreak, FormatExtendedAsphere, FormatOpticalSystem, FormatSurface, SurfaceType,
};

/// Write a system as `.zmx` text, in millimetres.
///
/// The model is normalized (mm and nm), so the output always declares
/// `UNIT MM`; wavelengths are written as `WAVM` slots, one per wavelength, with
/// the full precision needed to read the same value back. Records the reader
/// did not interpret are written back where they were: system records before
/// the first `SURF`, surface records inside their own block. Because of that,
/// reading the output gives the same [`FormatOpticalSystem`] as the one that
/// was written.
///
/// # Layout of a surface block
///
/// `SURF`, then the records this crate models in a fixed order (`NAME`,
/// `COMM`, `STOP`, `TYPE`, `CURV`, `DISZ`, `CONI`, `DIAM`, `GLAS`, `COAT`,
/// `PARM`, `XDAT`, the clear aperture, `OBDC`), then the surface's
/// `extra_lines` in the order they were read.
///
/// # Polygonal apertures
///
/// A `.zmx` file has no polygon aperture record, so a
/// [`ApertureShape::Polygonal`] clear aperture is written as the circular
/// `CLAP` that encloses it. That is the only lossy case in this writer; every
/// shape the reader produces is written exactly.
#[must_use]
pub fn write(system: &FormatOpticalSystem) -> String {
    let mut out = String::new();
    out.push_str("MODE SEQ\n");
    out.push_str("UNIT MM\n");
    if !system.name.is_empty() {
        let _ = writeln!(out, "NAME {}", system.name);
    }
    if let Some(diameter) = system.entrance_pupil_diameter_mm {
        let _ = writeln!(out, "ENPD {}", number(diameter));
    }
    if let Some(f_number) = system.f_number {
        let _ = writeln!(out, "FNUM {}", number(f_number));
    }
    write_field_type(&mut out, system);
    if !system.glass_catalogs.is_empty() {
        let _ = writeln!(out, "GCAT {}", system.glass_catalogs.join(" "));
    }
    write_fields(&mut out, system);
    for (index, wavelength) in system.wavelengths.iter().enumerate() {
        let _ = writeln!(
            out,
            "WAVM {} {} {}",
            index + 1,
            number(wavelength.nanometres / 1000.0),
            number(wavelength.weight)
        );
    }
    if let Some(primary) = system.primary_wavelength {
        let _ = writeln!(out, "PWAV {}", primary + 1);
    }
    for line in &system.extra_lines {
        out.push_str(line);
        out.push('\n');
    }
    for surface in &system.surfaces {
        write_surface(&mut out, surface);
    }
    out
}

/// The `FTYP` record, when the model has one with a `.zmx` form.
fn write_field_type(out: &mut String, system: &FormatOpticalSystem) {
    let Some(field_type) = &system.field_type else {
        return;
    };
    let Some(token) = field_type.kind.token() else {
        return;
    };
    let _ = write!(out, "FTYP {token}");
    for argument in &field_type.arguments {
        let _ = write!(out, " {argument}");
    }
    out.push('\n');
}

/// The `XFLD`/`YFLD` (or `XFLN`/`YFLN`) field columns.
///
/// The y column is always written, because it defines how many fields there
/// are; the x column only when a field has a non-zero x, which reads back as
/// zero for the others.
fn write_fields(out: &mut String, system: &FormatOpticalSystem) {
    if system.fields.is_empty() {
        return;
    }
    let angular = system.field_type.as_ref().is_some_and(|f| f.kind.is_angular());
    if system.fields.iter().any(|field| field.x != 0.0) {
        let _ = write!(out, "{}", if angular { "XFLN" } else { "XFLD" });
        for field in &system.fields {
            let _ = write!(out, " {}", number(field.x));
        }
        out.push('\n');
    }
    let _ = write!(out, "{}", if angular { "YFLN" } else { "YFLD" });
    for field in &system.fields {
        let _ = write!(out, " {}", number(field.y));
    }
    out.push('\n');
}

/// One `SURF` block.
fn write_surface(out: &mut String, surface: &FormatSurface) {
    match surface.index {
        Some(index) => {
            let _ = writeln!(out, "SURF {index}");
        }
        None => out.push_str("SURF\n"),
    }
    if let Some(name) = &surface.name {
        let _ = writeln!(out, "  NAME {name}");
    }
    if let Some(comment) = &surface.comment {
        let _ = writeln!(out, "  COMM {comment}");
    }
    if surface.is_stop {
        out.push_str("  STOP\n");
    }
    let _ = writeln!(out, "  TYPE {}", surface.surface_type.mnemonic());
    write_record(out, "CURV", surface.curvature_per_mm, &surface.solves.curvature);
    let thickness = if surface.thickness_mm.is_infinite() {
        "INFINITY".to_string()
    } else {
        number(surface.thickness_mm)
    };
    write_record_with(out, "DISZ", &thickness, &surface.solves.thickness);
    if surface.conic_constant != 0.0 || !surface.solves.conic.is_empty() {
        write_record(out, "CONI", surface.conic_constant, &surface.solves.conic);
    }
    // A zero semi-diameter means "not given", but a solver attached to it
    // still has to be written, or the round trip loses it.
    let diameter_given = surface.semi_diameter_mm > 0.0 && surface.semi_diameter_mm.is_finite();
    if diameter_given || !surface.solves.semi_diameter.is_empty() {
        write_record(out, "DIAM", surface.semi_diameter_mm, &surface.solves.semi_diameter);
    }
    if let Some(glass) = &surface.glass {
        let _ = write!(out, "  GLAS {}", glass.name);
        for argument in &glass.arguments {
            let _ = write!(out, " {argument}");
        }
        out.push('\n');
    }
    if let Some(coating) = &surface.coating {
        let _ = writeln!(out, "  COAT {coating}");
    }
    write_parameters(out, surface);
    if let Some(extended) = &surface.extended_asphere {
        write_extended_asphere(out, extended);
    }
    for (term, value) in &surface.extra_data {
        let _ = writeln!(out, "  XDAT {term} {}", number(*value));
    }
    write_aperture(out, surface);
    for line in &surface.extra_lines {
        let _ = writeln!(out, "  {line}");
    }
}

/// The `PARM` records of a surface, in index order.
///
/// A coordinate break keeps its tilt and decenter in
/// [`FormatCoordinateBreak`](crate::model::FormatCoordinateBreak) and a grating
/// its density and order in
/// [`FormatDiffractionGrating`](crate::model::FormatDiffractionGrating), so
/// those are written first, and a break's only where they are non-zero, which
/// reads back as the same structure.
fn write_parameters(out: &mut String, surface: &FormatSurface) {
    if matches!(
        surface.surface_type,
        SurfaceType::Standard | SurfaceType::ExtendedAsphere
    ) {
        // A standard surface takes no shape parameters, and an extended
        // asphere's terms are the `XDAT` records written separately.
        return;
    }
    let mut written: Vec<usize> = Vec::new();
    if let Some(grating) = &surface.diffraction_grating {
        for (index, value) in [(1, grating.lines_per_um), (2, f64::from(grating.order))] {
            write_parameter(out, surface, index, value);
            written.push(index);
        }
    }
    let coordinate_break = surface
        .coordinate_break
        .map(|c| coordinate_break_parameters(&c))
        .unwrap_or_default();
    for (index, value) in &coordinate_break {
        write_parameter(out, surface, *index, *value);
        written.push(*index);
    }
    if let Some(biconic) = &surface.biconic {
        // PARM 1 is the x radius (0 = infinite), PARM 2 the x conic.
        let radius_x = if biconic.radius_x_mm.is_infinite() {
            0.0
        } else {
            biconic.radius_x_mm
        };
        for (index, value) in [(1, radius_x), (2, biconic.conic_x)] {
            write_parameter(out, surface, index, value);
            written.push(index);
        }
    }
    if let Some(toroidal) = &surface.toroidal {
        // PARM 1 is the rotation radius (0 = infinite); PARM 2 onwards are
        // the y-polynomial coefficients.
        let rotation = if toroidal.rotation_radius_mm.is_infinite() {
            0.0
        } else {
            toroidal.rotation_radius_mm
        };
        write_parameter(out, surface, 1, rotation);
        written.push(1);
        for (slot, value) in toroidal.y_polynomial.iter().enumerate() {
            let index = slot + 2;
            write_parameter(out, surface, index, *value);
            written.push(index);
        }
    }
    for (index, value) in &surface.parameters {
        if written.contains(index) {
            continue;
        }
        write_parameter(out, surface, *index, *value);
    }
}

/// The `XDAT` records of a canonical `XOSPHERE` extended asphere.
///
/// The writer works in millimetres and uses a unit normalisation radius, so
/// the stored coefficients are written as the powers r¹, r², … directly.
/// `XDAT 1` carries the number of consecutive powers and `XDAT 2` the
/// normalisation radius; the records that follow are the coefficients.
fn write_extended_asphere(out: &mut String, extended: &FormatExtendedAsphere) {
    let even_max = extended.even_coefficients.len() * 2;
    let odd_max = if extended.odd_coefficients.is_empty() {
        0
    } else {
        extended.odd_coefficients.len() * 2 - 1
    };
    let mut max_power = even_max.max(odd_max);
    while max_power > 0 {
        let coefficient = if max_power % 2 == 0 {
            extended
                .even_coefficients
                .get(max_power / 2 - 1)
                .copied()
                .unwrap_or(0.0)
        } else {
            extended
                .odd_coefficients
                .get((max_power - 1) / 2)
                .copied()
                .unwrap_or(0.0)
        };
        if coefficient != 0.0 {
            break;
        }
        max_power -= 1;
    }
    let _ = writeln!(out, "  XDAT 1 {max_power}");
    let _ = writeln!(out, "  XDAT 2 1");
    for power in 1..=max_power {
        let coefficient = if power % 2 == 0 {
            extended.even_coefficients.get(power / 2 - 1).copied().unwrap_or(0.0)
        } else {
            extended.odd_coefficients.get((power - 1) / 2).copied().unwrap_or(0.0)
        };
        let _ = writeln!(out, "  XDAT {} {}", power + 2, number(coefficient));
    }
}

/// One `PARM` record with its solve fields.
fn write_parameter(out: &mut String, surface: &FormatSurface, index: usize, value: f64) {
    let solve = surface.solves.parameter(index).unwrap_or_default();
    write_record_with(out, &format!("PARM {index}"), &number(value), solve);
}

/// The non-zero parameters of a coordinate break, as `PARM` index and value.
fn coordinate_break_parameters(coordinate_break: &FormatCoordinateBreak) -> Vec<(usize, f64)> {
    let mut parameters = Vec::new();
    for (index, value) in [
        (1, coordinate_break.decenter_x_mm),
        (2, coordinate_break.decenter_y_mm),
        (3, coordinate_break.tilt_x_deg),
        (4, coordinate_break.tilt_y_deg),
        (5, coordinate_break.tilt_z_deg),
    ] {
        if value != 0.0 {
            parameters.push((index, value));
        }
    }
    if coordinate_break.order == CoordinateBreakOrder::TiltThenDecenter {
        parameters.push((6, 1.0));
    }
    parameters
}

/// The clear aperture of a surface and, when it is decentered, its `OBDC`.
fn write_aperture(out: &mut String, surface: &FormatSurface) {
    let Some(aperture) = &surface.aperture else {
        return;
    };
    let obscuration = aperture.is_obscuration;
    match &aperture.shape {
        ApertureShape::Circular { radius_mm } => {
            let radius = number(*radius_mm);
            if surface.aperture_is_floating {
                let _ = writeln!(out, "  FLAP 0 {radius} 0");
            } else if obscuration {
                let _ = writeln!(out, "  OBSC 0 {radius}");
            } else {
                let _ = writeln!(out, "  CLAP 0 {radius}");
            }
        }
        ApertureShape::Annular {
            inner_radius_mm,
            outer_radius_mm,
        } => {
            let operand = if obscuration { "OBSC" } else { "CLAP" };
            let _ = writeln!(
                out,
                "  {operand} {} {}",
                number(*inner_radius_mm),
                number(*outer_radius_mm)
            );
        }
        ApertureShape::Rectangular {
            half_width_mm,
            half_height_mm,
        } => {
            let operand = if obscuration { "SQOB" } else { "SQAP" };
            let _ = writeln!(
                out,
                "  {operand} {} {}",
                number(*half_width_mm),
                number(*half_height_mm)
            );
        }
        ApertureShape::Elliptical {
            semi_axis_x_mm,
            semi_axis_y_mm,
        } => {
            let operand = if obscuration { "ELOB" } else { "ELAP" };
            let _ = writeln!(
                out,
                "  {operand} {} {}",
                number(*semi_axis_x_mm),
                number(*semi_axis_y_mm)
            );
        }
        ApertureShape::Polygonal { .. } => {
            let _ = writeln!(out, "  CLAP 0 {}", number(aperture.max_radial_extent()));
        }
    }
    if aperture.decenter_x_mm != 0.0 || aperture.decenter_y_mm != 0.0 {
        let _ = writeln!(
            out,
            "  OBDC {} {}",
            number(aperture.decenter_x_mm),
            number(aperture.decenter_y_mm)
        );
    }
}

/// An operand record with a numeric value and its solve fields.
fn write_record(out: &mut String, operand: &str, value: f64, solve: &[String]) {
    write_record_with(out, operand, &number(value), solve);
}

/// An operand record whose value is already text, with its solve fields.
fn write_record_with(out: &mut String, operand: &str, value: &str, solve: &[String]) {
    let _ = write!(out, "  {operand} {value}");
    for field in solve {
        let _ = write!(out, " {field}");
    }
    out.push('\n');
}

/// The shortest decimal that reads back as the same number.
fn number(value: f64) -> String {
    if value.is_finite() {
        format!("{value}")
    } else {
        "0".to_string()
    }
}
