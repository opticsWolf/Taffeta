//! Keeps a ray aimed at the very edge of the stop inside it.
//!
//! An aimed ray reaches the point asked for only to within the aiming tolerance,
//! and a paraxial launch only to round-off. [`Aperture::contains`] is exact. A ray
//! aimed at the edge therefore landed on either side of it by chance, and the stop
//! blocked the light that defines it.
//!
//! The apertures stay as they are. Instead the *requested point* moves inside by a
//! little more than the tolerance. Every tracer starts from the same launched ray,
//! so all of them agree. A ray that misses the edge by more, such as a paraxial
//! launch that aberration carries past the stop, is still blocked.

use taffeta_core::Aperture;
use taffeta_core::aperture::ApertureShape;

/// The point to aim at instead of `point`, both in the stop's local mm.
///
/// Only a point within `slack_mm` of the boundary moves, along the line through the
/// aperture's centre, to the side that transmits.
pub(crate) fn inside_edge(aperture: &Aperture, point: (f64, f64), slack_mm: f64) -> (f64, f64) {
    let Some(reach) = nearest_boundary_mm(&aperture.shape) else {
        return point;
    };
    // Scaling a convex shape about its centre by `1 − f` clears the boundary by at
    // least `f` times the distance to its nearest side.
    let share = slack_mm / reach;
    if share.is_nan() || share >= 0.5 {
        return point;
    }
    let (cx, cy) = (aperture.decenter_x_mm, aperture.decenter_y_mm);
    let scaled = |factor: f64| (cx + (point.0 - cx) * factor, cy + (point.1 - cy) * factor);
    let (inner, outer) = (scaled(1.0 - share), scaled(1.0 + share));
    match (aperture.contains(inner.0, inner.1), aperture.contains(outer.0, outer.1)) {
        (true, false) => inner,
        // The inner edge of a ring, or the edge of an obscuration.
        (false, true) => outer,
        _ => point,
    }
}

/// The smallest distance from the shape's own centre to its boundary, or `None`
/// for a boundary through the centre.
fn nearest_boundary_mm(shape: &ApertureShape) -> Option<f64> {
    let reach = match shape {
        ApertureShape::Circular { radius_mm } => *radius_mm,
        ApertureShape::Rectangular {
            half_width_mm,
            half_height_mm,
        } => half_width_mm.min(*half_height_mm),
        ApertureShape::Elliptical {
            semi_axis_x_mm,
            semi_axis_y_mm,
        } => semi_axis_x_mm.min(*semi_axis_y_mm),
        ApertureShape::Annular {
            inner_radius_mm,
            outer_radius_mm,
        } if *inner_radius_mm > 0.0 => inner_radius_mm.min(*outer_radius_mm),
        ApertureShape::Annular { outer_radius_mm, .. } => *outer_radius_mm,
        ApertureShape::Polygonal { vertices } => vertices
            .iter()
            .zip(vertices.iter().cycle().skip(1))
            .map(|(&a, &b)| distance_to_segment(a, b))
            .fold(f64::INFINITY, f64::min),
    };
    (reach.is_finite() && reach > 0.0).then_some(reach)
}

/// The distance from the origin to the segment `ab`.
fn distance_to_segment(a: (f64, f64), b: (f64, f64)) -> f64 {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let length2 = dx * dx + dy * dy;
    let t = if length2 > 0.0 {
        (-(a.0 * dx + a.1 * dy) / length2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (a.0 + t * dx).hypot(a.1 + t * dy)
}

#[cfg(test)]
mod tests {
    use super::*;

    const SLACK: f64 = 1e-9;

    /// Whether every point within `SLACK` of `point` is transmitted.
    fn clear(aperture: &Aperture, point: (f64, f64)) -> bool {
        (0..64).all(|i| {
            let (sin, cos) = (std::f64::consts::TAU * f64::from(i) / 64.0).sin_cos();
            aperture.contains(point.0 + 0.999 * SLACK * cos, point.1 + 0.999 * SLACK * sin)
        })
    }

    #[test]
    fn edge_points_move_inside_by_the_slack() {
        let shapes = [
            (
                Aperture::circular(1.5),
                vec![(1.5, 0.0), (0.9, 1.2), (1.5 + 1e-15, 0.0)],
            ),
            (
                Aperture::rectangular(4.0, 0.5),
                vec![(4.0, 0.2), (1.0, 0.5), (3.9, -0.5), (4.0, 0.5)],
            ),
            (Aperture::elliptical(3.0, 1.0), vec![(3.0, 0.0), (0.0, 1.0), (1.8, 0.8)]),
            (Aperture::annular(1.0, 3.0), vec![(1.0, 0.0), (0.0, -3.0), (0.6, 0.8)]),
            (
                Aperture::polygon(vec![(-1.0, -1.0), (2.0, -1.0), (0.0, 2.0)]),
                vec![(0.5, -1.0), (1.0, 0.5), (0.0, 2.0)],
            ),
            (
                Aperture::circular(1.5).decentered(0.3, -0.2),
                vec![(1.8, -0.2), (0.3, 1.3)],
            ),
            (Aperture::circular(1.5).obscuration(), vec![(1.5, 0.0), (0.9, 1.2)]),
        ];
        for (aperture, points) in shapes {
            for point in points {
                let moved = inside_edge(&aperture, point, SLACK);
                let shift = (moved.0 - point.0).hypot(moved.1 - point.1);
                assert!(clear(&aperture, moved), "{aperture:?} at {point:?}");
                assert!(
                    shift > 0.0 && shift < 10.0 * SLACK,
                    "{aperture:?} at {point:?}: {shift:e}"
                );
            }
        }
    }

    #[test]
    fn other_points_keep_their_bits() {
        let aperture = Aperture::circular(1.5);
        for point in [
            (0.0, 0.0),
            (1.0, 0.3),
            (1.5 - 1e-8, 0.0),
            (1.5 + 1e-8, 0.0),
            (9.0, 0.0),
            (f64::NAN, 0.0),
        ] {
            let moved = inside_edge(&aperture, point, SLACK);
            assert_eq!(
                (moved.0.to_bits(), moved.1.to_bits()),
                (point.0.to_bits(), point.1.to_bits())
            );
        }
        // A stop smaller than the tolerance has no inside to aim at.
        let tiny = Aperture::circular(1e-9);
        assert_eq!(inside_edge(&tiny, (1e-9, 0.0), SLACK), (1e-9, 0.0));
    }
}
