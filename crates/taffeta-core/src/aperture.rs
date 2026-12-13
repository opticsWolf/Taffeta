// Adapted from OpticsLab @ c17e08a, crates/optics-core/src/surface/aperture.rs (MIT OR Apache-2.0).
//! Clear apertures and obscurations in surface-local (x, y), mm.
//!
//! Changes from OpticsLab: `contains` returns `false` for non-finite points
//! instead of an error, there are builder methods for decenter and
//! obscuration, and polygon edges count as inside.

use serde::{Deserialize, Serialize};

/// Boundary shape of an aperture.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum ApertureShape {
    /// Circle of the given radius.
    Circular {
        /// Radius in mm.
        radius_mm: f64,
    },
    /// Axis-aligned rectangle.
    Rectangular {
        /// Half-width along x in mm.
        half_width_mm: f64,
        /// Half-height along y in mm.
        half_height_mm: f64,
    },
    /// Axis-aligned ellipse.
    Elliptical {
        /// Semi-axis along x in mm.
        semi_axis_x_mm: f64,
        /// Semi-axis along y in mm.
        semi_axis_y_mm: f64,
    },
    /// Ring between two radii.
    Annular {
        /// Inner radius in mm.
        inner_radius_mm: f64,
        /// Outer radius in mm.
        outer_radius_mm: f64,
    },
    /// Closed polygon through the given vertices, in order.
    Polygonal {
        /// Vertices (x, y) in mm.
        vertices: Vec<(f64, f64)>,
    },
}

/// An aperture: a shape with a decenter, optionally inverted to an obscuration.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Aperture {
    /// Boundary shape.
    pub shape: ApertureShape,
    /// Decenter along x in mm.
    pub decenter_x_mm: f64,
    /// Decenter along y in mm.
    pub decenter_y_mm: f64,
    /// If true, blocks inside the shape and transmits outside.
    pub is_obscuration: bool,
}

impl Aperture {
    /// Aperture with the given shape, centered, not inverted.
    #[must_use]
    pub const fn new(shape: ApertureShape) -> Self {
        Self {
            shape,
            decenter_x_mm: 0.0,
            decenter_y_mm: 0.0,
            is_obscuration: false,
        }
    }

    /// Circular aperture.
    #[must_use]
    pub const fn circular(radius_mm: f64) -> Self {
        Self::new(ApertureShape::Circular { radius_mm })
    }

    /// Annular aperture.
    #[must_use]
    pub const fn annular(inner_radius_mm: f64, outer_radius_mm: f64) -> Self {
        Self::new(ApertureShape::Annular {
            inner_radius_mm,
            outer_radius_mm,
        })
    }

    /// Rectangular aperture.
    #[must_use]
    pub const fn rectangular(half_width_mm: f64, half_height_mm: f64) -> Self {
        Self::new(ApertureShape::Rectangular {
            half_width_mm,
            half_height_mm,
        })
    }

    /// Elliptical aperture.
    #[must_use]
    pub const fn elliptical(semi_axis_x_mm: f64, semi_axis_y_mm: f64) -> Self {
        Self::new(ApertureShape::Elliptical {
            semi_axis_x_mm,
            semi_axis_y_mm,
        })
    }

    /// Polygonal aperture.
    #[must_use]
    pub const fn polygon(vertices: Vec<(f64, f64)>) -> Self {
        Self::new(ApertureShape::Polygonal { vertices })
    }

    /// Moves the aperture center to (x, y).
    #[must_use]
    pub const fn decentered(mut self, x_mm: f64, y_mm: f64) -> Self {
        self.decenter_x_mm = x_mm;
        self.decenter_y_mm = y_mm;
        self
    }

    /// Inverts the aperture into an obscuration.
    #[must_use]
    pub const fn obscuration(mut self) -> Self {
        self.is_obscuration = true;
        self
    }

    /// Largest distance from the local origin to the outer boundary, in mm.
    #[must_use]
    pub fn max_radial_extent(&self) -> f64 {
        let extent = match &self.shape {
            ApertureShape::Circular { radius_mm } => *radius_mm,
            ApertureShape::Rectangular {
                half_width_mm,
                half_height_mm,
            } => half_width_mm.hypot(*half_height_mm),
            ApertureShape::Elliptical {
                semi_axis_x_mm,
                semi_axis_y_mm,
            } => semi_axis_x_mm.max(*semi_axis_y_mm),
            ApertureShape::Annular { outer_radius_mm, .. } => *outer_radius_mm,
            ApertureShape::Polygonal { vertices } => {
                // Vertices are relative to the decenter, so measure them shifted.
                return vertices
                    .iter()
                    .map(|(x, y)| (x + self.decenter_x_mm).hypot(y + self.decenter_y_mm))
                    .fold(0.0_f64, f64::max);
            }
        };
        extent + self.decenter_x_mm.hypot(self.decenter_y_mm)
    }

    /// Whether the point (x, y) in surface-local mm is transmitted.
    #[must_use]
    #[inline]
    pub fn contains(&self, x: f64, y: f64) -> bool {
        if !x.is_finite() || !y.is_finite() {
            return false;
        }
        let lx = x - self.decenter_x_mm;
        let ly = y - self.decenter_y_mm;
        let inside = match &self.shape {
            ApertureShape::Circular { radius_mm } => lx * lx + ly * ly <= radius_mm * radius_mm,
            ApertureShape::Rectangular {
                half_width_mm,
                half_height_mm,
            } => lx.abs() <= *half_width_mm && ly.abs() <= *half_height_mm,
            ApertureShape::Elliptical {
                semi_axis_x_mm,
                semi_axis_y_mm,
            } => {
                let u = lx / semi_axis_x_mm;
                let v = ly / semi_axis_y_mm;
                u * u + v * v <= 1.0
            }
            ApertureShape::Annular {
                inner_radius_mm,
                outer_radius_mm,
            } => {
                let r2 = lx * lx + ly * ly;
                r2 >= inner_radius_mm * inner_radius_mm && r2 <= outer_radius_mm * outer_radius_mm
            }
            ApertureShape::Polygonal { vertices } => point_in_polygon(lx, ly, vertices),
        };
        inside != self.is_obscuration
    }
}

/// Even-odd point-in-polygon test; points on an edge count as inside.
fn point_in_polygon(x: f64, y: f64, vertices: &[(f64, f64)]) -> bool {
    let n = vertices.len();
    if n < 3 {
        return false;
    }
    let mut inside = false;
    let mut j = n - 1;
    for i in 0..n {
        let (xi, yi) = vertices[i];
        let (xj, yj) = vertices[j];
        // On-edge check: collinear and within the segment's bounding box.
        let cross = (xj - xi) * (y - yi) - (yj - yi) * (x - xi);
        let scale = (xj - xi).abs() + (yj - yi).abs();
        if cross.abs() <= 1e-12 * scale.max(1.0)
            && x >= xi.min(xj)
            && x <= xi.max(xj)
            && y >= yi.min(yj)
            && y <= yi.max(yj)
        {
            return true;
        }
        if (yi > y) != (yj > y) && x < (xj - xi) * (y - yi) / (yj - yi) + xi {
            inside = !inside;
        }
        j = i;
    }
    inside
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn circular_and_annular() {
        let circ = Aperture::circular(10.0);
        assert!(circ.contains(0.0, 0.0));
        assert!(circ.contains(6.0, 8.0));
        assert!(!circ.contains(7.0, 8.0));
        assert!(!circ.contains(f64::NAN, 0.0));

        let ann = Aperture::annular(3.0, 10.0);
        assert!(!ann.contains(0.0, 0.0));
        assert!(!ann.contains(2.0, 0.0));
        assert!(ann.contains(5.0, 0.0));
        assert!(!ann.contains(11.0, 0.0));
    }

    #[test]
    fn rectangular_and_polygon() {
        let rect = Aperture::rectangular(5.0, 4.0).decentered(1.0, 0.0);
        assert!(rect.contains(1.0, 0.0));
        assert!(rect.contains(5.9, 3.9));
        assert!(!rect.contains(6.5, 0.0));

        let tri = Aperture::polygon(vec![(0.0, 0.0), (10.0, 0.0), (0.0, 10.0)]);
        assert!(tri.contains(2.0, 2.0));
        assert!(!tri.contains(8.0, 8.0));
        assert!(tri.contains(5.0, 0.0)); // on an edge
        assert!(tri.contains(0.0, 0.0)); // on a vertex
    }

    #[test]
    fn extent_and_elliptical() {
        assert!((Aperture::circular(12.0).max_radial_extent() - 12.0).abs() < 1e-12);
        assert!((Aperture::rectangular(3.0, 4.0).max_radial_extent() - 5.0).abs() < 1e-12);
        let e = Aperture::elliptical(8.0, 6.0);
        assert!(e.contains(8.0, 0.0) && e.contains(0.0, 6.0) && !e.contains(8.0, 0.1));
        assert!((Aperture::rectangular(3.0, 4.0).decentered(5.0, 0.0).max_radial_extent() - 10.0).abs() < 1e-12);
        let p = Aperture::polygon(vec![(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0)]).decentered(10.0, 0.0);
        assert!((p.max_radial_extent() - 11.0_f64.hypot(1.0)).abs() < 1e-12);
    }

    #[test]
    fn obscuration_inverts() {
        let o = Aperture::circular(2.0).obscuration();
        assert!(!o.contains(0.0, 0.0));
        assert!(o.contains(3.0, 0.0));
    }
}
