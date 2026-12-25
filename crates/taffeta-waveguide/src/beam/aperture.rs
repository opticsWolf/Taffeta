//! Conversion of [`taffeta_core::Aperture`] shapes into 2-D polygons.
//!
//! Rectangular and polygonal apertures are represented **exactly**. Curved
//! apertures (circular, elliptical, annular) are the **only geometric
//! approximation** in the beam tracer: each curve is converted to an
//! equal-area regular `n`-gon whose circumradius is compensated by
//! `sqrt((2π/n) / sin(2π/n))`. That makes the total polygon area match the
//! analytic circle/ellipse/annulus area to floating-point rounding (`< 1e-12`
//! relative, well below the `1e-9` target), while the vertex count `n` is
//! scaled from the radius so the maximum radial chord deviation
//! `R · (π/n)² / 6` stays below `1e-5 · R` (for `n >= 256`).

use core::f64::consts::TAU;

use taffeta_core::Aperture;
use taffeta_core::aperture::ApertureShape;

use crate::beam::poly::Poly2;

/// Minimum vertex count for polygonised curves (`R · (π/n)² / 6 < 6.3e-6 · R`
/// at `n = 512`, and equal-area compensation keeps relative area error below
/// `1e-12`, far tighter than `1e-9`).
const MIN_CURVE_VERTICES: usize = 512;

/// Upper cap on vertex count so very large apertures stay fast.
const MAX_CURVE_VERTICES: usize = 2048;

/// Computes the vertex count for a curved aperture of characteristic radius
/// `radius_mm`.
///
/// The equal-area regular `n`-gon has zero analytic area error (relative area
/// error `< 1e-12` in `f64`, well below `1e-9`) and maximum radial sagitta
/// deviation `δr ≈ radius_mm · (π / n)² / 6`. Choosing
/// `n = ceil(π · sqrt(radius_mm / (6 · 1e-6))).clamp(512, 2048)` keeps both
/// the absolute radial deviation below `~1 µm` for typical millimetre-scale
/// optics and the relative area error below `1e-12`.
#[must_use]
pub(crate) fn curve_vertex_count(radius_mm: f64) -> usize {
    let r = radius_mm.abs().max(1.0);
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let n = (core::f64::consts::PI * (r / 6e-6).sqrt()).ceil() as usize;
    n.clamp(MIN_CURVE_VERTICES, MAX_CURVE_VERTICES)
}

/// Area-preserving radial scale factor `sqrt((2π/n) / sin(2π/n))` so that a
/// regular `n`-gon has the exact area `π a b` of the ellipse it approximates.
fn equal_area_scale(n: usize) -> f64 {
    #[allow(clippy::cast_precision_loss)]
    let theta = TAU / n as f64;
    (theta / theta.sin()).sqrt()
}

/// Generates a CCW equal-area polygon for an ellipse centred at `(cx, cy)`
/// with semi-axes `(rx, ry)`.
fn ellipse_contour(cx: f64, cy: f64, rx: f64, ry: f64, n: usize) -> Vec<[f64; 2]> {
    let scale = equal_area_scale(n);
    let sx = rx * scale;
    let sy = ry * scale;
    #[allow(clippy::cast_precision_loss)]
    let step = TAU / n as f64;
    (0..n)
        .map(|i| {
            #[allow(clippy::cast_precision_loss)]
            let phi = step * i as f64;
            [cx + sx * phi.cos(), cy + sy * phi.sin()]
        })
        .collect()
}

/// The regular polygon that stands for a disc, with the disc's area.
pub(crate) fn circle_polygon(cx: f64, cy: f64, radius_mm: f64) -> Option<Poly2> {
    let n = curve_vertex_count(radius_mm);
    Poly2::from_outer(ellipse_contour(cx, cy, radius_mm, radius_mm, n))
}

/// Converts a clear (non-obscuration) [`Aperture`] into a local-frame [`Poly2`].
///
/// Returns `None` if the aperture has zero or non-finite area. Note that this
/// ignores `aperture.is_obscuration`; callers check `aperture.is_obscuration`
/// to decide whether to intersect with or subtract this polygon.
#[must_use]
pub(crate) fn aperture_to_poly(aperture: &Aperture) -> Option<Poly2> {
    let cx = aperture.decenter_x_mm;
    let cy = aperture.decenter_y_mm;
    if !(cx.is_finite() && cy.is_finite()) {
        return None;
    }
    match &aperture.shape {
        ApertureShape::Rectangular {
            half_width_mm,
            half_height_mm,
        } => {
            if !(half_width_mm.is_finite()
                && half_height_mm.is_finite()
                && *half_width_mm > 0.0
                && *half_height_mm > 0.0)
            {
                return None;
            }
            Poly2::rect(
                cx - half_width_mm,
                cx + half_width_mm,
                cy - half_height_mm,
                cy + half_height_mm,
            )
        }
        ApertureShape::Polygonal { vertices } => {
            if vertices.len() < 3 || !vertices.iter().all(|(x, y)| x.is_finite() && y.is_finite()) {
                return None;
            }
            let shifted: Vec<[f64; 2]> = vertices.iter().map(|&(x, y)| [x + cx, y + cy]).collect();
            Poly2::from_outer(shifted)
        }
        ApertureShape::Circular { radius_mm } => {
            if !(radius_mm.is_finite() && *radius_mm > 0.0) {
                return None;
            }
            circle_polygon(cx, cy, *radius_mm)
        }
        ApertureShape::Elliptical {
            semi_axis_x_mm,
            semi_axis_y_mm,
        } => {
            if !(semi_axis_x_mm.is_finite()
                && semi_axis_y_mm.is_finite()
                && *semi_axis_x_mm > 0.0
                && *semi_axis_y_mm > 0.0)
            {
                return None;
            }
            let n = curve_vertex_count(semi_axis_x_mm.max(*semi_axis_y_mm));
            Poly2::from_outer(ellipse_contour(cx, cy, *semi_axis_x_mm, *semi_axis_y_mm, n))
        }
        ApertureShape::Annular {
            inner_radius_mm,
            outer_radius_mm,
        } => {
            if !(inner_radius_mm.is_finite()
                && outer_radius_mm.is_finite()
                && *inner_radius_mm >= 0.0
                && *outer_radius_mm > *inner_radius_mm)
            {
                return None;
            }
            let n_out = curve_vertex_count(*outer_radius_mm);
            let outer = ellipse_contour(cx, cy, *outer_radius_mm, *outer_radius_mm, n_out);
            if *inner_radius_mm <= 0.0 {
                return Poly2::from_outer(outer);
            }
            let n_in = curve_vertex_count(*inner_radius_mm);
            let inner = ellipse_contour(cx, cy, *inner_radius_mm, *inner_radius_mm, n_in);
            Poly2::with_holes(outer, vec![inner])
        }
    }
}
