//! Exact eyebox metrics from polygon detector beams.
//!
//! Unlike a ray-traced eyebox, which deposits point hits into bins (or
//! cloud-in-cell splats), a beam-traced eyebox integrates each detector
//! polygon analytically over:
//! - a circular eye pupil (`pupil_power` and `pupil_sweep`), via the exact
//!   closed-form signed triangle–sector intersection formula;
//! - a regular rectangular cell grid (`cell_map`), via exact polygon–rectangle
//!   overlap area in the same `[iy * nx + ix]` row-major layout and extent
//!   convention as [`Eyebox`](crate::Eyebox), so
//!   [`Uniformity::of`](crate::Uniformity::of) applies directly.

use rayon::prelude::*;

use crate::beam::DetectorBeam;
use crate::beam::decay::Decay;
use crate::beam::poly::{MIN_AREA, Poly2};

/// Exact power collected by a circular eye pupil of `radius` (mm) centred at
/// `centre = (cx, cy)` (mm) in the detector surface's local coordinates.
///
/// Computes `Σ_b power_b · area(F_b ∩ disc(centre, radius)) / area(F_b)`
/// using the exact closed-form circle–polygon intersection area. A footprint
/// with a slope is integrated over an equal-area polygon in place of the disc.
#[must_use]
pub fn pupil_power(detector_beams: &[DetectorBeam], centre: (f64, f64), radius: f64) -> f64 {
    if !(radius > 0.0 && radius.is_finite() && centre.0.is_finite() && centre.1.is_finite()) {
        return 0.0;
    }
    let mut total = 0.0;
    for beam in detector_beams {
        if beam.power <= 0.0 {
            continue;
        }
        let Some(poly) = detector_poly(beam) else {
            continue;
        };
        let area = poly.area();
        if area <= MIN_AREA {
            continue;
        }
        let decay = Decay::on(&poly, beam.slope);
        let overlap = decay.circle_measure(&poly, centre.0, centre.1, radius);
        if overlap > 0.0 {
            total += beam.power * (overlap / decay.measure(&poly)).min(1.0);
        }
    }
    total
}

/// Exact binned energy map over `extent_x × extent_y` with `nx × ny` cells.
///
/// Every beam in `detector_beams` is added, whichever detector it reached. In a
/// scene with several detectors, pass the beams of one.
///
/// Each cell `(ix, iy)` spans
/// `[x0 + ix·dx, x0 + (ix+1)·dx] × [y0 + iy·dy, y0 + (iy+1)·dy]` and is stored
/// at `iy * nx + ix` — the same layout and extent convention as
/// [`Eyebox`](crate::Eyebox), so [`Uniformity::of`](crate::Uniformity::of)
/// can be called directly on the returned vector.
///
/// Returns an empty vector if `nx == 0`, `ny == 0`, or an extent is empty or
/// non-finite.
#[must_use]
pub fn cell_map(
    detector_beams: &[DetectorBeam],
    extent_x: (f64, f64),
    extent_y: (f64, f64),
    nx: usize,
    ny: usize,
) -> Vec<f64> {
    if nx == 0
        || ny == 0
        || !(extent_x.0.is_finite()
            && extent_x.1.is_finite()
            && extent_y.0.is_finite()
            && extent_y.1.is_finite()
            && extent_x.1 > extent_x.0
            && extent_y.1 > extent_y.0)
    {
        return Vec::new();
    }

    let mut map = vec![0.0_f64; nx * ny];
    #[allow(clippy::cast_precision_loss)]
    let dx = (extent_x.1 - extent_x.0) / nx as f64;
    #[allow(clippy::cast_precision_loss)]
    let dy = (extent_y.1 - extent_y.0) / ny as f64;
    let inv_dx = 1.0 / dx;
    let inv_dy = 1.0 / dy;

    for beam in detector_beams {
        if beam.power <= 0.0 {
            continue;
        }
        let Some(poly) = detector_poly(beam) else {
            continue;
        };
        let area = poly.area();
        if area <= MIN_AREA {
            continue;
        }
        let [bx0, bx1, by0, by1] = poly.bbox();
        if bx1 <= extent_x.0 || bx0 >= extent_x.1 || by1 <= extent_y.0 || by0 >= extent_y.1 {
            continue;
        }
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let ix_start = (((bx0 - extent_x.0) * inv_dx).floor().max(0.0) as usize).min(nx);
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let ix_end = (((bx1 - extent_x.0) * inv_dx).ceil().max(0.0) as usize).min(nx);
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let iy_start = (((by0 - extent_y.0) * inv_dy).floor().max(0.0) as usize).min(ny);
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let iy_end = (((by1 - extent_y.0) * inv_dy).ceil().max(0.0) as usize).min(ny);

        let decay = Decay::on(&poly, beam.slope);
        let density = beam.power / decay.measure(&poly);
        for iy in iy_start..iy_end {
            #[allow(clippy::cast_precision_loss)]
            let cy0 = extent_y.0 + iy as f64 * dy;
            let cy1 = cy0 + dy;
            let row = iy * nx;
            for ix in ix_start..ix_end {
                #[allow(clippy::cast_precision_loss)]
                let cx0 = extent_x.0 + ix as f64 * dx;
                let cx1 = cx0 + dx;
                let overlap = decay.rect_measure(&poly, cx0, cx1, cy0, cy1);
                if overlap > 0.0 {
                    map[row + ix] += density * overlap;
                }
            }
        }
    }
    map
}

/// Evaluates [`pupil_power`] at every eye-pupil position in `positions` in
/// parallel using `rayon`.
#[must_use]
pub fn pupil_sweep(detector_beams: &[DetectorBeam], positions: &[(f64, f64)], radius: f64) -> Vec<f64> {
    positions
        .par_iter()
        .map(|&pos| pupil_power(detector_beams, pos, radius))
        .collect()
}

/// Converts a [`DetectorBeam`]'s contours into a [`Poly2`].
fn detector_poly(beam: &DetectorBeam) -> Option<Poly2> {
    Poly2::with_holes(beam.polygon.clone(), beam.holes.clone())
}
