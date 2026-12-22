//! Anamorphic and cylindrical optics: cylinder lenses, crossed cylinders,
//! toric lenses, anamorphic attachments, a Powell line generator, and the
//! cylindrical telescope used to circularize a laser-diode beam.
//!
//! Everything here is a biconic (or toroidal) sequential system built on the
//! Phase 7 Part A row support, except the Powell lens, whose exit face is an
//! acylindrical roof (`taffeta_core::geometry::AcylindricalRoof`) that no
//! row carries — it is assembled as sequential surfaces directly. Cylinder
//! lenses are plano-convex or plano-concave singlets with power in one
//! meridian only: their focal "point" is a line, and the paraxial model
//! reports the two meridians apart (`efl_x` / `efl_y`).

use std::sync::Arc;

use taffeta_core::geometry::AcylindricalRoof;
use taffeta_core::material::{MaterialLibrary, Vacuum};
use taffeta_core::{Aperture, Conic, Surface};
use taffeta_seq::SequentialSystem;
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::system::{Conjugate, SeqSurface};

use crate::catalogue::{glass, positive_nominal};
use crate::error::{Error, Result};

/// The d-line index of `glass_name` in the catalogue.
fn index_d(catalogue: &MaterialLibrary, glass_name: &str) -> Result<f64> {
    Ok(glass(catalogue, glass_name)?.n(587.5618))
}

/// Checks a clear semi-diameter fits inside a spherical meridian's sheet.
fn check_semi_within(radius_mm: f64, conic: f64, semi_mm: f64, what: &str) -> Result<()> {
    if radius_mm.is_finite() && radius_mm != 0.0 {
        let sheet = 1.0 - (1.0 + conic) * (semi_mm / radius_mm).powi(2);
        if sheet <= 0.0 {
            return Err(Error::InvalidParameter(format!(
                "{what}: semi-diameter {semi_mm} mm with radius {radius_mm} mm and conic {conic} \
                 leaves the surface sheet (1 − (1+k)·(h/R)² = {sheet})"
            )));
        }
    }
    Ok(())
}

/// A plano-convex or plano-concave cylinder singlet: a cylindrical front
/// surface of radius `radius_mm` (conic `conic`), a flat back, power in one
/// meridian only. With `power_in_x` the cylinder curves along `x` (focusing
/// to a line parallel to `y`); otherwise along `y`. A positive radius is
/// convex toward the incoming light (converging in its meridian for a glass
/// singlet); negative is concave (diverging).
///
/// # Errors
/// [`Error::InvalidParameter`] for a zero radius, a non-positive thickness
/// or semi-diameter, or a semi-diameter beyond the surface sheet.
pub fn cylinder_singlet(
    catalogue: &MaterialLibrary,
    radius_mm: f64,
    conic: f64,
    thickness_mm: f64,
    glass_name: &str,
    semi_diameter_mm: f64,
    power_in_x: bool,
) -> Result<SequentialSystem> {
    let thickness = positive_nominal(thickness_mm, "cylinder singlet thickness")?;
    let semi = positive_nominal(semi_diameter_mm, "cylinder singlet semi-diameter")?;
    if radius_mm == 0.0 || !radius_mm.is_finite() {
        return Err(Error::InvalidParameter(format!(
            "a cylinder singlet needs a finite, non-zero cylinder radius, got {radius_mm} mm"
        )));
    }
    if !conic.is_finite() {
        return Err(Error::InvalidParameter(format!(
            "the cylinder conic must be finite, got {conic}"
        )));
    }
    check_semi_within(radius_mm, conic, semi, "cylinder singlet")?;
    let (radius_x, conic_x, radius_y, conic_y) = if power_in_x {
        (radius_mm, conic, f64::INFINITY, 0.0)
    } else {
        (f64::INFINITY, 0.0, radius_mm, conic)
    };
    let system = SystemBuilder::new()
        .row(
            Row::new(radius_x, thickness)
                .biconic(radius_x, conic_x, radius_y, conic_y)
                .glass(glass_name)
                .semi_diameter(semi),
        )
        .row(Row::new(0.0, 0.0).semi_diameter(semi))
        .build(catalogue)?;
    Ok(system)
}

/// A plano-convex cylinder singlet of focal length `focal_mm` (positive,
/// converging) in its power meridian: front radius `(n−1)·f` at the d line.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non-positive focal length or the
/// [`cylinder_singlet`] errors.
pub fn plano_convex_cylinder(
    catalogue: &MaterialLibrary,
    focal_mm: f64,
    thickness_mm: f64,
    glass_name: &str,
    semi_diameter_mm: f64,
    power_in_x: bool,
) -> Result<SequentialSystem> {
    let focal = positive_nominal(focal_mm, "plano-convex cylinder focal length")?;
    let radius = (index_d(catalogue, glass_name)? - 1.0) * focal;
    cylinder_singlet(
        catalogue,
        radius,
        0.0,
        thickness_mm,
        glass_name,
        semi_diameter_mm,
        power_in_x,
    )
}

/// A plano-concave cylinder singlet of focal length `focal_mm` (positive
/// magnitude, diverging) in its power meridian.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non-positive focal magnitude or the
/// [`cylinder_singlet`] errors.
pub fn plano_concave_cylinder(
    catalogue: &MaterialLibrary,
    focal_mm: f64,
    thickness_mm: f64,
    glass_name: &str,
    semi_diameter_mm: f64,
    power_in_x: bool,
) -> Result<SequentialSystem> {
    let focal = positive_nominal(focal_mm, "plano-concave cylinder focal magnitude")?;
    let radius = -(index_d(catalogue, glass_name)? - 1.0) * focal;
    cylinder_singlet(
        catalogue,
        radius,
        0.0,
        thickness_mm,
        glass_name,
        semi_diameter_mm,
        power_in_x,
    )
}

/// An acylindrical (aspheric cylinder) lens: a conic cylindrical front
/// surface, flat back — power in `x` with an aspheric meridian, none in `y`.
///
/// # Errors
/// [`Error::InvalidParameter`] for a zero radius or the
/// [`cylinder_singlet`] errors.
pub fn acylindrical_lens(
    catalogue: &MaterialLibrary,
    radius_x_mm: f64,
    conic_x: f64,
    thickness_mm: f64,
    glass_name: &str,
    semi_diameter_mm: f64,
) -> Result<SequentialSystem> {
    cylinder_singlet(
        catalogue,
        radius_x_mm,
        conic_x,
        thickness_mm,
        glass_name,
        semi_diameter_mm,
        true,
    )
}

/// A crossed-cylinder pair: a plano-convex cylinder of focal length
/// `focal_x_mm` (power in `x`) followed, `gap_mm` later, by a plano-convex
/// cylinder of focal length `focal_y_mm` (power in `y`). The pair is the
/// classic astigmatism generator/corrector: `x` focuses at `focal_x_mm`,
/// `y` at `focal_y_mm`, the interval between the two line foci being the
/// astigmatic difference.
///
/// # Errors
/// [`Error::InvalidParameter`] for non-positive focals, gap or thickness, or
/// a generator error.
pub fn crossed_cylinders(
    catalogue: &MaterialLibrary,
    focal_x_mm: f64,
    focal_y_mm: f64,
    gap_mm: f64,
    thickness_mm: f64,
    glass_name: &str,
    semi_diameter_mm: f64,
) -> Result<SequentialSystem> {
    let gap = positive_nominal(gap_mm, "crossed-cylinder gap")?;
    let thickness = positive_nominal(thickness_mm, "crossed-cylinder thickness")?;
    let semi = positive_nominal(semi_diameter_mm, "crossed-cylinder semi-diameter")?;
    let n = index_d(catalogue, glass_name)?;
    let radius_x = (n - 1.0) * positive_nominal(focal_x_mm, "crossed-cylinder x focal length")?;
    let radius_y = (n - 1.0) * positive_nominal(focal_y_mm, "crossed-cylinder y focal length")?;
    check_semi_within(radius_x, 0.0, semi, "crossed cylinders (x)")?;
    check_semi_within(radius_y, 0.0, semi, "crossed cylinders (y)")?;
    let system = SystemBuilder::new()
        .row(
            Row::new(radius_x, thickness)
                .biconic(radius_x, 0.0, f64::INFINITY, 0.0)
                .glass(glass_name)
                .semi_diameter(semi),
        )
        .row(Row::new(0.0, gap).semi_diameter(semi))
        .row(
            Row::new(f64::INFINITY, thickness)
                .biconic(f64::INFINITY, 0.0, radius_y, 0.0)
                .glass(glass_name)
                .semi_diameter(semi),
        )
        .row(Row::new(0.0, 0.0).semi_diameter(semi))
        .build(catalogue)?;
    Ok(system)
}

/// A toric singlet: a toroidal front surface (base radius `base_radius_mm`
/// in the `y`–`z` plane swept about an axis parallel to `y` at
/// `rotation_radius_mm`) and a flat back. The two meridians focus apart —
/// `x` at the rotation radius, `y` at the base radius — which is the
/// astigmatism of a toric ophthalmic lens.
///
/// # Errors
/// [`Error::InvalidParameter`] for non-positive thickness or semi-diameter,
/// a zero rotation radius, or a sheet error.
pub fn toric_lens(
    catalogue: &MaterialLibrary,
    rotation_radius_mm: f64,
    base_radius_mm: f64,
    base_conic: f64,
    thickness_mm: f64,
    glass_name: &str,
    semi_diameter_mm: f64,
) -> Result<SequentialSystem> {
    let thickness = positive_nominal(thickness_mm, "toric lens thickness")?;
    let semi = positive_nominal(semi_diameter_mm, "toric lens semi-diameter")?;
    if !(rotation_radius_mm.is_finite() && rotation_radius_mm.abs() >= 1e-12) {
        return Err(Error::InvalidParameter(format!(
            "a toric lens needs a finite, non-zero rotation radius, got {rotation_radius_mm} mm"
        )));
    }
    if !base_conic.is_finite() {
        return Err(Error::InvalidParameter(format!(
            "the toric base conic must be finite, got {base_conic}"
        )));
    }
    let system = SystemBuilder::new()
        .row(
            Row::new(base_radius_mm, thickness)
                .toroidal(rotation_radius_mm, base_radius_mm, base_conic)
                .glass(glass_name)
                .semi_diameter(semi),
        )
        .row(Row::new(0.0, 0.0).semi_diameter(semi))
        .build(catalogue)?;
    Ok(system)
}

/// The `x`-meridian paraxial power (1/mm) of a row stack at the d line.
fn stack_power_x(catalogue: &MaterialLibrary, rows: &[Row]) -> Result<f64> {
    let mut builder = SystemBuilder::new().with_stop(0);
    for row in rows {
        builder = builder.row(row.clone());
    }
    let system = builder.build(catalogue)?;
    let resolved = system.resolve()?;
    Ok((ParaxialSystem::new(&resolved, 587.5618)?.abcd_x()?)[(1, 0)])
}

/// An afocal cylindrical Galilean pair: a plano-concave cylinder
/// (`focal_x = −neg_focal_mm`) followed by a plano-convex cylinder
/// (`focal_x = +neg_focal_mm·magnification`), the gap solved paraxially for
/// zero `x` power. In `y` every surface is flat, so the pair is the identity
/// there at any gap: unit power, unit magnification. A collimated `x` beam
/// of height `y` leaves collimated at height `M·y` — an anamorphic squeeze
/// (M > 1) or stretch (M < 1) in one meridian only.
///
/// # Errors
/// [`Error::InvalidParameter`] for a magnification at or below 1, a
/// semi-diameter beyond a surface sheet, no afocal gap, or a builder error.
fn afocal_cylinder_pair(
    catalogue: &MaterialLibrary,
    magnification: f64,
    neg_focal_mm: f64,
    glass_name: &str,
    input_semi_mm: f64,
) -> Result<SequentialSystem> {
    if !(magnification.is_finite() && magnification > 1.0) {
        return Err(Error::InvalidParameter(format!(
            "an anamorphic pair needs a magnification above 1, got {magnification}"
        )));
    }
    let neg_focal = positive_nominal(neg_focal_mm, "anamorphic negative focal magnitude")?;
    let input_semi = positive_nominal(input_semi_mm, "anamorphic input semi-diameter")?;
    let n = index_d(catalogue, glass_name)?;
    let neg_radius = -(n - 1.0) * neg_focal;
    let pos_radius = (n - 1.0) * neg_focal * magnification;
    let neg_thickness = 0.08 * neg_focal;
    let pos_thickness = 0.08 * neg_focal * magnification;
    let neg_semi = 1.3 * input_semi;
    let pos_semi = 1.2 * magnification * input_semi;
    check_semi_within(neg_radius, 0.0, neg_semi, "anamorphic negative cylinder")?;
    check_semi_within(pos_radius, 0.0, pos_semi, "anamorphic positive cylinder")?;
    let make_rows = |gap: f64| -> Vec<Row> {
        vec![
            Row::new(neg_radius, neg_thickness)
                .biconic(neg_radius, 0.0, f64::INFINITY, 0.0)
                .glass(glass_name)
                .semi_diameter(neg_semi),
            Row::new(0.0, gap).semi_diameter(neg_semi),
            Row::new(pos_radius, pos_thickness)
                .biconic(pos_radius, 0.0, f64::INFINITY, 0.0)
                .glass(glass_name)
                .semi_diameter(pos_semi),
            Row::new(0.0, 0.0).semi_diameter(pos_semi),
        ]
    };
    let power_at = |gap: f64| -> Result<f64> { stack_power_x(catalogue, &make_rows(gap)) };
    // Bracket and bisect on the x-meridian power residual.
    let scan_max = 3.0 * neg_focal * (1.0 + magnification);
    let mut previous: Option<(f64, f64)> = None;
    let mut solved_gap = None;
    for step in 0..=40 {
        let gap = scan_max * f64::from(step) / 40.0 + 0.05;
        let value = power_at(gap)?;
        if value == 0.0 {
            solved_gap = Some(gap);
            break;
        }
        if let Some((prev_gap, prev_value)) = previous
            && (prev_value < 0.0) != (value < 0.0)
        {
            let (mut lo, mut hi, mut lo_value) = (prev_gap, gap, prev_value);
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                let mid_value = power_at(mid)?;
                if mid_value == 0.0 || (hi - lo).abs() < 1e-10 {
                    solved_gap = Some(mid);
                    break;
                }
                if (mid_value < 0.0) == (lo_value < 0.0) {
                    lo = mid;
                    lo_value = mid_value;
                } else {
                    hi = mid;
                }
            }
            if solved_gap.is_none() {
                solved_gap = Some(0.5 * (lo + hi));
            }
            break;
        }
        previous = Some((gap, value));
    }
    let gap =
        solved_gap.ok_or_else(|| Error::InvalidParameter("no gap makes this cylinder pair afocal in x".to_string()))?;
    let mut builder = SystemBuilder::new().with_stop(0);
    for row in make_rows(gap) {
        builder = builder.row(row);
    }
    let system = builder.build(catalogue)?;
    Ok(system)
}

/// An anamorphic front attachment of squeeze `magnification` (1.33×, 1.5×,
/// 2× and kin): an afocal cylindrical Galilean pair in N‑BK7. Mounted ahead
/// of a taking lens it compresses the horizontal beam by
/// `1/magnification` (the recorded image is squeezed; unsqueezed on
/// projection it is anamorphic widescreen), leaving the vertical meridian
/// untouched.
///
/// # Errors
/// The errors of [`afocal_cylinder_pair`].
pub fn anamorphic_attachment(
    catalogue: &MaterialLibrary,
    magnification: f64,
    input_semi_mm: f64,
) -> Result<SequentialSystem> {
    afocal_cylinder_pair(catalogue, magnification, 50.0, "N-BK7", input_semi_mm)
}

/// A cylindrical telescope for circularizing a laser-diode beam: the same
/// afocal cylindrical Galilean pair, sized for a diode's elliptical output
/// (a typical diode emits ~3× wider in the slow axis than the fast axis, so
/// magnification 3 in the narrow meridian makes the far field round).
///
/// # Errors
/// The errors of [`afocal_cylinder_pair`].
pub fn cylindrical_telescope(
    catalogue: &MaterialLibrary,
    magnification: f64,
    input_semi_mm: f64,
) -> Result<SequentialSystem> {
    afocal_cylinder_pair(catalogue, magnification, 20.0, "N-BK7", input_semi_mm)
}

/// A Powell line-generator lens: a flat entrance face and an acylindrical
/// roof exit face — a cylindrical conic meridian along `x`
/// (`radius_x_mm`, `conic_x`, the focusing meridian; negative radius for a
/// converging exit meridian, as usual for a surface convex toward the air)
/// meeting a roof along `y` whose face normals sit
/// `roof_face_angle_deg` from the axis (the incidence angle of an axial ray
/// on the roof faces; the slope is its tangent). From a diverging diode
/// beam the roof splits the fan into two overlapping sub‑fans, which is
/// what flattens the line intensity a plain cylinder lens leaves peaked
/// in the middle.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non-positive thickness or
/// semi-diameter, a face angle outside (0°, 90°), a zero `x` radius, or a
/// sheet error.
pub fn powell_lens(
    catalogue: &MaterialLibrary,
    radius_x_mm: f64,
    conic_x: f64,
    roof_face_angle_deg: f64,
    thickness_mm: f64,
    glass_name: &str,
    semi_diameter_mm: f64,
) -> Result<SequentialSystem> {
    let thickness = positive_nominal(thickness_mm, "Powell lens thickness")?;
    let semi = positive_nominal(semi_diameter_mm, "Powell lens semi-diameter")?;
    if radius_x_mm == 0.0 || !radius_x_mm.is_finite() || !conic_x.is_finite() {
        return Err(Error::InvalidParameter(format!(
            "a Powell lens needs a finite, non-zero x radius and a finite conic, got R = {radius_x_mm} mm, k = {conic_x}"
        )));
    }
    if !(roof_face_angle_deg.is_finite() && roof_face_angle_deg > 0.0 && roof_face_angle_deg < 90.0) {
        return Err(Error::InvalidParameter(format!(
            "a Powell roof face angle must lie between 0° and 90° from the axis, got {roof_face_angle_deg}°"
        )));
    }
    check_semi_within(radius_x_mm, conic_x, semi, "Powell lens x meridian")?;
    let glass = glass(catalogue, glass_name)?;
    let vacuum: Arc<dyn taffeta_core::Material> = Arc::new(Vacuum);
    let slope = roof_face_angle_deg.to_radians().tan();
    let roof = AcylindricalRoof::from_curvature(1.0 / radius_x_mm, conic_x, slope)
        .map_err(|e| Error::InvalidParameter(e.to_string()))?;
    let mut system = SequentialSystem::new(vacuum.clone(), Conjugate::Infinite);
    system.push(SeqSurface::new(
        Surface::new(
            Arc::new(Conic::plane()),
            Arc::new(taffeta_core::interaction::Refractive::default()),
        )
        .with_aperture(Aperture::circular(semi)),
        glass,
        thickness,
    ));
    system.push(SeqSurface::new(
        Surface::new(
            Arc::new(roof),
            Arc::new(taffeta_core::interaction::Refractive::default()),
        )
        .with_aperture(Aperture::circular(semi)),
        vacuum,
        0.0,
    ));
    system.validate()?;
    Ok(system)
}
