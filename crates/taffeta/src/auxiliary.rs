//! Small classic lens forms: ball and half-ball lenses for fibre coupling, and
//! fixed-ratio Galilean beam expanders.
//!
//! The ball lens is a sphere of glass: both surfaces share the sphere's centre,
//! so the radii are `+R` and `-R` at a thickness of one diameter, with exact
//! paraxial focal length `EFL = n*D / (4(n-1))`. The half-ball is its
//! plano-convex hemisphere, `EFL = R/(n-1)`. A Galilean expander is a negative
//! singlet followed by a positive achromat, the gap solved paraxially for zero
//! power (afocal) at the chosen beam magnification.

use taffeta_core::material::MaterialLibrary;
use taffeta_seq::SequentialSystem;
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::paraxial::ParaxialSystem;

use crate::catalogue::positive_nominal;
use crate::error::{Error, Result};
use crate::lenses::{Achromat, AchromatSpec, Singlet, SingletSpec};

/// A builder row for one surface: infinite radius becomes a plane.
fn glass_row(radius_mm: f64, thickness_mm: f64, glass_name: &str, semi_diameter_mm: f64) -> Row {
    let mut row = Row::new(if radius_mm.is_infinite() { 0.0 } else { radius_mm }, thickness_mm);
    if !glass_name.eq_ignore_ascii_case("air") {
        row = row.glass(glass_name.to_string());
    }
    row.semi_diameter(semi_diameter_mm)
}

/// Appends the image plane at the paraxial back focus when it is positive.
fn with_focus_plane(system: SequentialSystem, semi: f64) -> Result<SequentialSystem> {
    let bfl = system
        .resolve()
        .ok()
        .and_then(|resolved| ParaxialSystem::new(&resolved, 587.5618).ok())
        .and_then(|paraxial| paraxial.bfl());
    match bfl {
        Some(bfl) if bfl > 0.0 => Ok(system.with_image_plane(bfl, Some(semi))?),
        _ => Ok(system),
    }
}

/// A ball lens of diameter `diameter_mm` in `glass_name`: a sphere used at its
/// centre-clear aperture (semi-diameter 70 % of the radius), with an image plane
/// at the paraxial back focus. Exact EFL `n*D / (4(n-1))` at the d line.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non-positive diameter, or a builder error.
pub fn ball_lens(catalogue: &MaterialLibrary, diameter_mm: f64, glass_name: &str) -> Result<SequentialSystem> {
    let diameter = positive_nominal(diameter_mm, "ball lens diameter")?;
    let r = diameter / 2.0;
    let semi = 0.7 * r;
    let system = SystemBuilder::new()
        .row(glass_row(r, diameter, glass_name, semi))
        .row(glass_row(-r, 0.0, "air", semi))
        .build(catalogue)?;
    with_focus_plane(system, semi)
}

/// A half-ball lens of diameter `diameter_mm` in `glass_name`: the plano-convex
/// hemisphere, convex face toward the incoming light, EFL `R/(n-1)` at the
/// d line, with an image plane at the paraxial back focus.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non-positive diameter, or a builder error.
pub fn half_ball_lens(catalogue: &MaterialLibrary, diameter_mm: f64, glass_name: &str) -> Result<SequentialSystem> {
    let diameter = positive_nominal(diameter_mm, "half-ball lens diameter")?;
    let r = diameter / 2.0;
    let semi = 0.7 * r;
    let system = SystemBuilder::new()
        .row(glass_row(r, r, glass_name, semi))
        .row(glass_row(0.0, 0.0, "air", semi))
        .build(catalogue)?;
    with_focus_plane(system, semi)
}

/// The paraxial power (1/mm) of a row stack at the d line, for gap solving.
fn stack_power(catalogue: &MaterialLibrary, rows: &[Row]) -> Result<f64> {
    let mut builder = SystemBuilder::new().with_stop(0);
    for row in rows {
        builder = builder.row(row.clone());
    }
    let system = builder.build(catalogue)?;
    let resolved = system.resolve()?;
    let paraxial = ParaxialSystem::new(&resolved, 587.5618)?;
    Ok(paraxial.abcd()?[(1, 0)])
}

/// A Galilean beam expander of beam magnification `magnification` for an input
/// collimated beam of semi-diameter `input_semi_mm`: a negative N-BK7 singlet
/// (f = -10 mm) followed by a positive N-BK7/N-SF11 achromat (f = 10*M mm), the
/// gap solved paraxially for zero power. Afocal: a collimated input of height y
/// leaves collimated at height M*y.
///
/// # Errors
/// [`Error::InvalidParameter`] for a magnification at or below 1, a
/// non-positive semi-diameter, no afocal gap, or a generator error.
pub fn galilean_expander(
    catalogue: &MaterialLibrary,
    magnification: f64,
    input_semi_mm: f64,
) -> Result<SequentialSystem> {
    if !(magnification.is_finite() && magnification > 1.0) {
        return Err(Error::InvalidParameter(format!(
            "a Galilean expander needs a magnification above 1, got {magnification}"
        )));
    }
    let input_semi = positive_nominal(input_semi_mm, "expander input semi-diameter")?;
    let neg_f = -10.0_f64;
    let pos_f = 10.0 * magnification;
    let neg_spec = SingletSpec::new(neg_f, "N-BK7")?
        .thickness_mm(2.0)
        .semi_diameter_mm(1.3 * input_semi)
        .without_image_plane();
    let neg = Singlet::design(&neg_spec, catalogue)?;
    let pos_thickness = 0.15 * pos_f;
    let pos_semi = 1.2 * magnification * input_semi;
    let pos_spec = AchromatSpec::new(pos_f, "N-BK7", "N-SF11")?
        .thicknesses_mm(pos_thickness, pos_thickness)
        .semi_diameter_mm(pos_semi)
        .without_image_plane();
    let pos = Achromat::design(&pos_spec, catalogue)?;
    let make_rows = |gap: f64| -> Vec<Row> {
        vec![
            glass_row(neg.front_radius_mm, 2.0, "N-BK7", 1.3 * input_semi),
            glass_row(neg.back_radius_mm, gap, "air", 1.3 * input_semi),
            glass_row(pos.radii_mm[0], pos_thickness, "N-BK7", pos_semi),
            glass_row(pos.radii_mm[1], pos_thickness, "N-SF11", pos_semi),
            glass_row(pos.radii_mm[2], 0.0, "air", pos_semi),
        ]
    };
    let power_at = |gap: f64| -> Result<f64> { stack_power(catalogue, &make_rows(gap)) };
    // Bracket and bisect on the power residual (continuous through afocality).
    let scan_max = 3.0 * (pos_f + neg_f.abs());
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
    let gap = solved_gap
        .ok_or_else(|| Error::InvalidParameter("no inter-group gap makes this expander pair afocal".to_string()))?;
    let mut builder = SystemBuilder::new().with_stop(0);
    for row in make_rows(gap) {
        builder = builder.row(row);
    }
    Ok(builder.build(catalogue)?)
}
