//! Catadioptric telescopes and mirrors: Schmidt camera, Schmidt-Cassegrain,
//! Maksutov-Cassegrain, Ritchey-Chrétien and the Mangin mirror.
//!
//! All five are built in the unfolded sequential spelling the Cassegrain
//! catalogue entry already uses (positive gaps, fold frames from the mirror
//! rows), except the Mangin mirror, whose double pass is written with a
//! negative return gap like a Zemax double pass — which is also why the
//! Format 1 exporter refuses it by name (negative thickness has no
//! `taffeta.component/1` representation) while the positive‑gap systems
//! export as ordinary mirror stacks.
//!
//! The aberration‑correcting parameters (Schmidt corrector fourth‑order
//! coefficient, Maksutov meniscus back radius, Ritchey‑Chrétien conics) are
//! solved numerically inside the builders on traced residuals — axial
//! marginal‑focus error for spherical aberration, tangential‑minus‑sagittal
//! chief intercept for coma — by bisection / finite‑difference Newton over
//! real sequential traces. The returned systems are therefore corrected by
//! construction at the design aperture, not merely first‑order templates.

use std::sync::Arc;

use taffeta_core::geometry::Conic;
use taffeta_core::interaction::PassThrough;
use taffeta_core::material::{MaterialLibrary, Vacuum};
use taffeta_core::{Ray, Surface, Vec3};
use taffeta_seq::SequentialSystem;
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::system::{SeqSurface, SurfaceRole};
use taffeta_seq::trace;

use crate::catalogue::{glass, positive_nominal};
use crate::error::{Error, Result};
use crate::lenses::{MirrorSpec, mirror_row};

/// The paraxial back focal distance of a built system at the d line (the
/// distance along its final leg from its last optical surface).
fn measured_bfl(system: &SequentialSystem) -> Result<f64> {
    let resolved = system.resolve()?;
    ParaxialSystem::new(&resolved, 587.5618)?
        .bfl()
        .filter(|bfl| bfl.is_finite() && *bfl > 0.0)
        .ok_or_else(|| Error::InvalidParameter("the system has no positive back focal distance".to_string()))
}

/// Traces an axial ray at `height_mm` (in the `x`–`z` plane) and returns
/// its axis crossing point and exit direction.
fn traced_axial_exit(system: &SequentialSystem, height_mm: f64) -> Result<(Vec3, Vec3)> {
    let resolved = system.resolve()?;
    let origin = Vec3::new(height_mm, 0.0, resolved.surfaces()[0].vertex().z - 20.0);
    let ray = Ray::new(origin, Vec3::z(), 587.5618, 1.0).map_err(|e| Error::InvalidParameter(e.to_string()))?;
    let result = trace::trace(&resolved, &ray)?;
    let last = result
        .record(result.reached().saturating_sub(1))
        .ok_or_else(|| Error::InvalidParameter("the ray did not reach the last surface".to_string()))?;
    if last.direction.x.abs() < 1e-12 {
        return Err(Error::InvalidParameter(
            "the ray exits parallel to the axis: no crossing".to_string(),
        ));
    }
    let t = -last.point.x / last.direction.x;
    Ok((last.point + last.direction * t, last.direction))
}

/// Traces an axial ray at `height_mm` and returns its axis crossing residual:
/// signed distance (mm, along the final axis) from the paraxial focus. Zero
/// means the marginal ray meets the paraxial focus — no axial spherical
/// aberration at that height. The paraxial focus is the crossing of a
/// near‑zero‑height traced ray, which keeps the residual frame‑agnostic for
/// mirror‑terminated (folded) systems.
fn axial_sa_residual(system: &SequentialSystem, height_mm: f64) -> Result<f64> {
    let (paraxial_crossing, paraxial_dir) = traced_axial_exit(system, 0.01)?;
    let (crossing, _) = traced_axial_exit(system, height_mm)?;
    Ok((crossing - paraxial_crossing).dot(&paraxial_dir.normalize()))
}

/// Bisects `f` on a bracket found by probing `probes` values in order; the
/// first sign change wins. Explicit error when the probes never bracket.
pub(crate) fn solve_bracketed<F>(probes: &[f64], mut f: F, what: &str) -> Result<f64>
where
    F: FnMut(f64) -> Result<f64>,
{
    let mut previous: Option<(f64, f64)> = None;
    for &probe in probes {
        let value = f(probe)?;
        if value == 0.0 {
            return Ok(probe);
        }
        if let Some((prev_probe, prev_value)) = previous
            && (prev_value < 0.0) != (value < 0.0)
        {
            let (mut lo, mut hi, mut lo_value) = (prev_probe, probe, prev_value);
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                let mid_value = f(mid)?;
                if mid_value == 0.0 || (hi - lo).abs() < 1e-14 {
                    return Ok(mid);
                }
                if (mid_value < 0.0) == (lo_value < 0.0) {
                    lo = mid;
                    lo_value = mid_value;
                } else {
                    hi = mid;
                }
            }
            return Ok(0.5 * (lo + hi));
        }
        previous = Some((probe, value));
    }
    Err(Error::InvalidParameter(format!(
        "no probe brackets a zero for {what}; the design point is outside the searched range"
    )))
}

/// The secondary focal magnitude (mm) of a two‑mirror system: with primary
/// focal length `primary_focal_mm`, mirror separation `separation_mm` and
/// secondary magnification `magnification`, `f_s = (f_p − sep)·m/(m−1)` from
/// `Φ = φ_p + φ_s − sep·φ_p·φ_s = 1/(m·f_p)`.
fn secondary_focal_magnitude(primary_focal_mm: f64, separation_mm: f64, magnification: f64) -> Result<f64> {
    let value = (primary_focal_mm - separation_mm) * magnification / (magnification - 1.0);
    if !(value.is_finite() && value > 0.0) {
        return Err(Error::InvalidParameter(format!(
            "no positive secondary focal length for primary f = {primary_focal_mm} mm, separation \
             {separation_mm} mm, magnification {magnification} (the separation must be below the \
             primary focal length)"
        )));
    }
    Ok(value)
}

/// Appends the image plane at the measured back focus.
fn with_focus(system: SequentialSystem, semi_diameter_mm: f64) -> Result<SequentialSystem> {
    let bfl = measured_bfl(&system)?;
    Ok(system.with_image_plane(bfl, Some(semi_diameter_mm))?)
}

/// A Schmidt camera: a spherical primary mirror with an aspheric corrector
/// plate of zero paraxial power at its centre of curvature (distance `2F`
/// from the primary vertex, `F` the common focal length). The corrector's
/// fourth‑order coefficient is solved so the traced marginal ray at 85 % of
/// the aperture meets the paraxial focus — the classical Schmidt correction,
/// which trades the mirror's spherical aberration for a curved focal surface
/// (the returned system carries its flat paraxial focal plane).
///
/// # Errors
/// [`Error::InvalidParameter`] for non‑positive focal length, thickness or
/// semi‑diameter, or when no corrector coefficient in the searched range
/// brackets zero aberration.
pub fn schmidt_camera(
    catalogue: &MaterialLibrary,
    focal_mm: f64,
    semi_diameter_mm: f64,
    corrector_thickness_mm: f64,
    glass_name: &str,
) -> Result<SequentialSystem> {
    let focal = positive_nominal(focal_mm, "Schmidt camera focal length")?;
    let semi = positive_nominal(semi_diameter_mm, "Schmidt camera semi-diameter")?;
    let thickness = positive_nominal(corrector_thickness_mm, "Schmidt corrector thickness")?;
    let radius = 2.0 * focal;
    // Corrector front sits at the centre of curvature.
    let gap = radius - thickness;
    let make = |a4: f64| -> Result<SequentialSystem> {
        let primary = MirrorSpec::new(focal)?.semi_diameter_mm(semi);
        let system = SystemBuilder::new()
            .row(
                Row::new(0.0, thickness)
                    .even_asphere([0.0, a4])
                    .glass(glass_name)
                    .semi_diameter(semi),
            )
            .row(Row::new(0.0, gap).semi_diameter(semi))
            .row(mirror_row(&primary)?)
            .build(catalogue)?;
        Ok(system)
    };
    let probes: Vec<f64> = (-20..=20).map(|k| f64::from(k) * 5e-10).collect();
    let a4 = solve_bracketed(
        &probes,
        |a4| axial_sa_residual(&make(a4)?, 0.85 * semi),
        "the Schmidt corrector",
    )?;
    with_focus(make(a4)?, semi)
}

/// A Schmidt‑Cassegrain: a spherical primary, a spherical convex secondary
/// of magnification `secondary_magnification`, and an aspheric corrector
/// plate `corrector_offset_mm` behind the secondary (toward the primary).
/// The corrector coefficient is solved on the traced axial residual at
/// 85 % of the aperture, as in [`schmidt_camera`].
///
/// # Errors
/// [`Error::InvalidParameter`] for non‑positive sizes, a magnification at or
/// below 1, a separation at or past the primary focal length, or when no
/// corrector coefficient brackets zero aberration.
#[allow(clippy::too_many_arguments)]
pub fn schmidt_cassegrain(
    catalogue: &MaterialLibrary,
    focal_mm: f64,
    primary_focal_mm: f64,
    secondary_magnification: f64,
    separation_mm: f64,
    corrector_offset_mm: f64,
    corrector_thickness_mm: f64,
    glass_name: &str,
    semi_diameter_mm: f64,
) -> Result<SequentialSystem> {
    let focal = positive_nominal(focal_mm, "Schmidt-Cassegrain focal length")?;
    let primary_focal = positive_nominal(primary_focal_mm, "Schmidt-Cassegrain primary focal length")?;
    let separation = positive_nominal(separation_mm, "Schmidt-Cassegrain separation")?;
    let offset = positive_nominal(corrector_offset_mm, "Schmidt-Cassegrain corrector offset")?;
    let thickness = positive_nominal(corrector_thickness_mm, "Schmidt-Cassegrain corrector thickness")?;
    let semi = positive_nominal(semi_diameter_mm, "Schmidt-Cassegrain semi-diameter")?;
    if !(secondary_magnification.is_finite() && secondary_magnification > 1.0) {
        return Err(Error::InvalidParameter(format!(
            "a Schmidt-Cassegrain secondary magnification must exceed 1, got {secondary_magnification}"
        )));
    }
    if offset >= separation {
        return Err(Error::InvalidParameter(format!(
            "the corrector offset {offset} mm must be below the mirror separation {separation} mm"
        )));
    }
    if (secondary_magnification * primary_focal - focal).abs() > 0.01 * focal {
        return Err(Error::InvalidParameter(format!(
            "the Schmidt-Cassegrain focal length {focal} mm must equal magnification × primary \
             focal length ({} mm); the corrector carries no paraxial power",
            secondary_magnification * primary_focal
        )));
    }
    let secondary_focal = secondary_focal_magnitude(primary_focal, separation, secondary_magnification)?;
    let gap = separation - offset - thickness;
    let make = |a4: f64| -> Result<SequentialSystem> {
        let primary = MirrorSpec::new(primary_focal)?.semi_diameter_mm(semi);
        let secondary = MirrorSpec::new(-secondary_focal)?.semi_diameter_mm(1.3 * semi / secondary_magnification);
        let system = SystemBuilder::new()
            .row(Row::new(0.0, thickness).glass(glass_name).semi_diameter(semi))
            .row(Row::new(0.0, gap).even_asphere([0.0, a4]).semi_diameter(semi))
            .row(mirror_row(&primary)?.thickness(separation))
            .row(mirror_row(&secondary)?)
            .build(catalogue)?;
        Ok(system)
    };
    let probes: Vec<f64> = (-20..=20).map(|k| f64::from(k) * 5e-10).collect();
    let a4 = solve_bracketed(
        &probes,
        |a4| axial_sa_residual(&make(a4)?, 0.85 * semi),
        "the Schmidt-Cassegrain corrector",
    )?;
    with_focus(make(a4)?, semi)
}

/// A Maksutov‑Cassegrain: a deep meniscus corrector (front radius
/// `meniscus_radius_mm`, thickness `meniscus_thickness_mm`, back radius
/// solved), a spherical primary and a spherical convex secondary. The
/// meniscus back radius is solved on traced axial spherical aberration and
/// the secondary focal length on the paraxial system focal length
/// `focal_mm`, alternated once so both land on target.
///
/// # Errors
/// [`Error::InvalidParameter`] for non‑positive sizes, a magnification at or
/// below 1, or when a solve finds no bracket.
#[allow(clippy::too_many_arguments)]
pub fn maksutov_cassegrain(
    catalogue: &MaterialLibrary,
    focal_mm: f64,
    primary_focal_mm: f64,
    secondary_magnification: f64,
    separation_mm: f64,
    meniscus_radius_mm: f64,
    meniscus_thickness_mm: f64,
    glass_name: &str,
    semi_diameter_mm: f64,
) -> Result<SequentialSystem> {
    let focal = positive_nominal(focal_mm, "Maksutov focal length")?;
    let primary_focal = positive_nominal(primary_focal_mm, "Maksutov primary focal length")?;
    let separation = positive_nominal(separation_mm, "Maksutov separation")?;
    let meniscus_radius = positive_nominal(meniscus_radius_mm, "Maksutov meniscus radius")?;
    let thickness = positive_nominal(meniscus_thickness_mm, "Maksutov meniscus thickness")?;
    let semi = positive_nominal(semi_diameter_mm, "Maksutov semi-diameter")?;
    if !(secondary_magnification.is_finite() && secondary_magnification > 1.0) {
        return Err(Error::InvalidParameter(format!(
            "a Maksutov secondary magnification must exceed 1, got {secondary_magnification}"
        )));
    }
    // Layout: the secondary sits 15 mm behind the meniscus back surface;
    // `separation_mm` is the primary↔secondary distance, so the meniscus
    // back row runs separation + 15 mm to the primary vertex.
    let gap = separation + 15.0;
    let make = |back_radius: f64, secondary_focal: f64| -> Result<SequentialSystem> {
        let primary = MirrorSpec::new(primary_focal)?.semi_diameter_mm(semi);
        let secondary = MirrorSpec::new(-secondary_focal)?.semi_diameter_mm(1.3 * semi / secondary_magnification);
        let system = SystemBuilder::new()
            .row(
                Row::new(meniscus_radius, thickness)
                    .glass(glass_name)
                    .semi_diameter(semi),
            )
            .row(Row::new(back_radius, gap).semi_diameter(semi))
            .row(mirror_row(&primary)?.thickness(separation))
            .row(mirror_row(&secondary)?)
            .build(catalogue)?;
        Ok(system)
    };
    let solve_secondary = |back_radius: f64| -> Result<f64> {
        // Solve on the ABCD power element C = −1/EFL, which is affine in
        // 1/f_s (no pole at the afocal secondary focal length).
        let probes: Vec<f64> = (0..28).map(|k| 5.0 * 1.22_f64.powi(k)).collect();
        solve_bracketed(
            &probes,
            |f_s| {
                let system = make(back_radius, f_s)?;
                let resolved = system.resolve()?;
                let c = ParaxialSystem::new(&resolved, 587.5618)?.abcd()?[(1, 0)];
                Ok(c + 1.0 / focal)
            },
            "the Maksutov secondary focal length",
        )
    };
    // Start from the afocal meniscus bending, R2 = R1 + t(n−1)/n (zero
    // meniscus power), then alternate the SA solve (back radius, searched
    // in the physical bending neighbourhood) with the EFL solve
    // (secondary focal) until both land together.
    let n = glass(catalogue, glass_name)?.n(587.5618);
    let mut back_radius = meniscus_radius + thickness * (n - 1.0) / n;
    let mut secondary_focal = secondary_focal_magnitude(primary_focal, separation, secondary_magnification)?;
    let probes: Vec<f64> = (0..=24)
        .map(|k| meniscus_radius * (0.7 + 0.65 * f64::from(k) / 24.0))
        .collect();
    for _ in 0..4 {
        back_radius = solve_bracketed(
            &probes,
            |r2| axial_sa_residual(&make(r2, secondary_focal)?, 0.85 * semi),
            "the Maksutov meniscus back radius",
        )?;
        secondary_focal = solve_secondary(back_radius)?;
    }
    let system = make(back_radius, secondary_focal)?;
    let sa = axial_sa_residual(&system, 0.85 * semi)?;
    if sa.abs() > 2.0 {
        return Err(Error::InvalidParameter(format!(
            "the Maksutov alternation did not converge: residual axial SA {sa} mm at 85 % aperture"
        )));
    }
    with_focus(system, semi)
}

/// The coma residual of a two‑mirror system: tangential chief intercept
/// minus sagittal chief intercept at the paraxial focal plane, for a
/// `field_deg` field (radians internally). Zero is coma‑free (aplanatic) to
/// third order at that field.
fn coma_residual(system: &SequentialSystem, field_rad: f64) -> Result<f64> {
    let resolved = system.resolve()?;
    // Focal plane from a near-paraxial traced ray (frame-agnostic, as in
    // `axial_sa_residual`): its axis crossing is the paraxial focus and its
    // exit direction is the plane normal.
    let (focus, axis_unit) = traced_axial_exit(system, 0.01)?;
    let axis = axis_unit.normalize();
    let x_basis = (Vec3::x() - axis * Vec3::x().dot(&axis)).normalize();
    let y_basis = (Vec3::y() - axis * Vec3::y().dot(&axis)).normalize();
    let primary_vertex = resolved.surfaces()[0].vertex();
    let intercept = |direction: Vec3, x_axis: bool| -> Result<f64> {
        let origin = primary_vertex - direction * 50.0;
        let ray = Ray::new(origin, direction, 587.5618, 1.0).map_err(|e| Error::InvalidParameter(e.to_string()))?;
        let result = trace::trace(&resolved, &ray)?;
        let record = result
            .record(result.reached().saturating_sub(1))
            .ok_or_else(|| Error::InvalidParameter("the chief ray did not reach the last surface".to_string()))?;
        let denom = record.direction.dot(&axis);
        if denom.abs() < 1e-12 {
            return Err(Error::InvalidParameter(
                "the chief ray runs parallel to the focal plane".to_string(),
            ));
        }
        let t = (focus - record.point).dot(&axis) / denom;
        let hit = record.point + record.direction * t;
        let basis = if x_axis { x_basis } else { y_basis };
        Ok((hit - focus).dot(&basis))
    };
    let tangential = intercept(Vec3::new(field_rad.sin(), 0.0, field_rad.cos()), true)?;
    let sagittal = intercept(Vec3::new(0.0, field_rad.sin(), field_rad.cos()), false)?;
    Ok(tangential - sagittal)
}

/// A Ritchey‑Chrétien: a hyperbolic primary and hyperbolic convex secondary
/// aplanatic to third order. Radii follow the paraxial two‑mirror relations
/// for primary focal length `primary_focal_mm`, separation
/// `separation_mm` and secondary magnification `secondary_magnification`;
/// the two conic constants are solved by traced Newton iteration so axial
/// spherical aberration and third‑order coma both vanish at the design
/// aperture (coma checked at a 0.3° field).
///
/// # Errors
/// [`Error::InvalidParameter`] for non‑positive sizes, a magnification at or
/// below 1, a separation at or past the primary focal length, or when the
/// conic solve does not converge.
pub fn ritchey_chretien(
    catalogue: &MaterialLibrary,
    focal_mm: f64,
    primary_focal_mm: f64,
    secondary_magnification: f64,
    separation_mm: f64,
    semi_diameter_mm: f64,
) -> Result<SequentialSystem> {
    let focal = positive_nominal(focal_mm, "Ritchey-Chrétien focal length")?;
    let primary_focal = positive_nominal(primary_focal_mm, "Ritchey-Chrétien primary focal length")?;
    let separation = positive_nominal(separation_mm, "Ritchey-Chrétien separation")?;
    let semi = positive_nominal(semi_diameter_mm, "Ritchey-Chrétien semi-diameter")?;
    if !(secondary_magnification.is_finite() && secondary_magnification > 1.0) {
        return Err(Error::InvalidParameter(format!(
            "a Ritchey-Chrétien secondary magnification must exceed 1, got {secondary_magnification}"
        )));
    }
    if (secondary_magnification * primary_focal - focal).abs() > 0.01 * focal {
        return Err(Error::InvalidParameter(format!(
            "the Ritchey-Chrétien focal length {focal} mm must equal magnification × primary \
             focal length ({} mm)",
            secondary_magnification * primary_focal
        )));
    }
    let secondary_focal = secondary_focal_magnitude(primary_focal, separation, secondary_magnification)?;
    let make = |k_primary: f64, k_secondary: f64| -> Result<SequentialSystem> {
        let primary = MirrorSpec::new(primary_focal)?
            .conic_constant(k_primary)
            .semi_diameter_mm(semi);
        let secondary = MirrorSpec::new(-secondary_focal)?
            .conic_constant(k_secondary)
            .semi_diameter_mm(1.3 * semi / secondary_magnification);
        let system = SystemBuilder::new()
            .with_stop(0)
            .row(mirror_row(&primary)?.thickness(separation))
            .row(mirror_row(&secondary)?)
            .build(catalogue)?;
        Ok(system)
    };
    let field_rad = 0.3_f64.to_radians();
    let residuals = |k1: f64, k2: f64| -> Result<(f64, f64)> {
        let system = make(k1, k2)?;
        Ok((
            axial_sa_residual(&system, 0.85 * semi)?,
            coma_residual(&system, field_rad)?,
        ))
    };
    // Classical start: parabolic primary, standard Cassegrain secondary.
    let (mut k1, mut k2) = (
        -1.0_f64,
        -((secondary_magnification + 1.0) / (secondary_magnification - 1.0)).powi(2),
    );
    let mut converged = false;
    for _ in 0..20 {
        let (r_sa, r_coma) = residuals(k1, k2)?;
        if r_sa.abs() < 0.05 && r_coma.abs() < 0.002 {
            converged = true;
            break;
        }
        // Finite-difference Jacobian and a damped Newton step.
        let delta = 0.05_f64;
        let (sa1, coma1) = residuals(k1 + delta, k2)?;
        let (sa2, coma2) = residuals(k1, k2 + delta)?;
        let (j11, j21) = ((sa1 - r_sa) / delta, (coma1 - r_coma) / delta);
        let (j12, j22) = ((sa2 - r_sa) / delta, (coma2 - r_coma) / delta);
        let det = j11 * j22 - j12 * j21;
        if det.abs() < 1e-14 {
            break;
        }
        let step1 = (-r_sa * j22 + r_coma * j12) / det;
        let step2 = (-j11 * r_coma + j21 * r_sa) / det;
        let clamp = |step: f64| step.clamp(-1.0, 1.0);
        k1 += clamp(step1);
        k2 += clamp(step2);
    }
    if !converged {
        let (r_sa, r_coma) = residuals(k1, k2)?;
        if !(r_sa.abs() < 0.05 && r_coma.abs() < 0.002) {
            return Err(Error::InvalidParameter(format!(
                "the Ritchey-Chrétien conic solve did not converge (residuals SA {r_sa} mm, coma \
                 {r_coma} mm at K1 = {k1}, K2 = {k2})"
            )));
        }
    }
    with_focus(make(k1, k2)?, semi)
}

/// A Mangin mirror: a meniscus singlet silvered on its back surface. The
/// double pass (refract in, reflect, refract out) is written in the
/// negative‑gap return spelling, like a Zemax double pass: front surface,
/// silvered back surface a negative thickness later, front surface again.
/// Its power is the meniscus power traversed twice plus the mirror power in
/// glass. Because of the negative gap the Format 1 exporter refuses this
/// system by name; the sequential trace carries it exactly.
///
/// # Errors
/// [`Error::InvalidParameter`] for zero radii or non‑positive thickness or
/// semi‑diameter.
pub fn mangin_mirror(
    catalogue: &MaterialLibrary,
    front_radius_mm: f64,
    back_radius_mm: f64,
    thickness_mm: f64,
    glass_name: &str,
    semi_diameter_mm: f64,
) -> Result<SequentialSystem> {
    let thickness = positive_nominal(thickness_mm, "Mangin meniscus thickness")?;
    let semi = positive_nominal(semi_diameter_mm, "Mangin semi-diameter")?;
    if front_radius_mm == 0.0 || back_radius_mm == 0.0 || !front_radius_mm.is_finite() || !back_radius_mm.is_finite() {
        return Err(Error::InvalidParameter(format!(
            "a Mangin mirror needs finite, non-zero radii, got {front_radius_mm} and {back_radius_mm} mm"
        )));
    }
    let make = |return_gap: f64| -> Result<SequentialSystem> {
        let system = SystemBuilder::new()
            .row(
                Row::new(front_radius_mm, thickness)
                    .glass(glass_name)
                    .semi_diameter(semi),
            )
            .row(Row::new(back_radius_mm, -thickness).mirror().semi_diameter(semi))
            .row(Row::new(front_radius_mm, return_gap).semi_diameter(semi))
            .build(catalogue)?;
        Ok(system)
    };
    // The image plane sits on the return leg: the returning front row
    // carries a negative gap of one back focal length, as in a Zemax double
    // pass (an appended positive-thickness plane would land on the wrong
    // side of the mirror).
    let bfl = measured_bfl(&make(0.0)?)?;
    let mut system = make(-bfl)?;
    system.push(
        SeqSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(PassThrough))
                .with_aperture(taffeta_core::Aperture::circular(semi)),
            Arc::new(Vacuum),
            0.0,
        )
        .with_role(SurfaceRole::Image),
    );
    system.validate()?;
    Ok(system)
}
