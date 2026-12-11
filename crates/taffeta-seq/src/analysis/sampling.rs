// Follows Optiland, optiland/rays/ray_aiming/parameterization.py (pupil sampling):
// translated, not copied.
//! Pupil sampling patterns.
//!
//! Every pattern returns normalized [`Pupil`] coordinates, so the same samples
//! serve any stop size, field and wavelength. The patterns are the ones optical
//! design software offers: a hexapolar grid (uniform coverage of the disc with
//! concentric rings), a rectangular grid (a square pupil map), and a cross (the
//! two fan axes, for ray fans and OPD fans).

use crate::field::Pupil;

/// How to sample the pupil.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PupilPattern {
    /// Concentric rings: the centre plus `6k` points on ring `k` at radius
    /// `k / rings`, so the disc is covered evenly in area.
    Hexapolar {
        /// Number of rings outside the centre.
        rings: usize,
    },
    /// A grid over the square `[-1, 1]²`, including both axes and the rim.
    Rectangular {
        /// Samples along x.
        x: usize,
        /// Samples along y.
        y: usize,
    },
    /// The centre plus `points` samples on each of the two axes, in
    /// `±(i/points)`.
    Cross {
        /// Samples per half-axis.
        points: usize,
    },
}

impl Default for PupilPattern {
    fn default() -> Self {
        Self::Hexapolar { rings: 4 }
    }
}

impl PupilPattern {
    /// A hexapolar pattern with the given number of rings.
    #[must_use]
    pub fn hexapolar(rings: usize) -> Self {
        Self::Hexapolar { rings }
    }

    /// A rectangular pattern.
    #[must_use]
    pub fn rectangular(x: usize, y: usize) -> Self {
        Self::Rectangular { x, y }
    }

    /// A cross pattern.
    #[must_use]
    pub fn cross(points: usize) -> Self {
        Self::Cross { points }
    }

    /// The pupil points of the pattern, centre first.
    #[must_use]
    pub fn points(&self) -> Vec<Pupil> {
        match *self {
            Self::Hexapolar { rings } => {
                let mut out = Vec::with_capacity(1 + 3 * rings * (rings + 1));
                out.push(Pupil::on_axis());
                for ring in 1..=rings {
                    let radius = ring as f64 / rings as f64;
                    let count = 6 * ring;
                    // Offset alternate rings by half a step, as Optiland does,
                    // so the spokes do not line up.
                    let offset = if ring % 2 == 0 { std::f64::consts::PI / count as f64 } else { 0.0 };
                    for k in 0..count {
                        let angle = offset + std::f64::consts::TAU * k as f64 / count as f64;
                        out.push(Pupil::from_polar(radius, angle));
                    }
                }
                out
            }
            Self::Rectangular { x, y } => {
                let nx = x.max(1);
                let ny = y.max(1);
                let mut out = Vec::with_capacity(nx * ny);
                for j in 0..ny {
                    let py = if ny == 1 { 0.0 } else { -1.0 + 2.0 * j as f64 / (ny - 1) as f64 };
                    for i in 0..nx {
                        let px = if nx == 1 { 0.0 } else { -1.0 + 2.0 * i as f64 / (nx - 1) as f64 };
                        out.push(Pupil::new(px, py));
                    }
                }
                out
            }
            Self::Cross { points } => {
                let mut out = Vec::with_capacity(1 + 4 * points);
                out.push(Pupil::on_axis());
                for i in 1..=points {
                    let t = i as f64 / points as f64;
                    out.push(Pupil::new(t, 0.0));
                    out.push(Pupil::new(-t, 0.0));
                    out.push(Pupil::new(0.0, t));
                    out.push(Pupil::new(0.0, -t));
                }
                out
            }
        }
    }

    /// Number of points the pattern produces.
    #[must_use]
    pub fn count(&self) -> usize {
        match *self {
            Self::Hexapolar { rings } => 1 + 3 * rings * (rings + 1),
            Self::Rectangular { x, y } => x.max(1) * y.max(1),
            Self::Cross { points } => 1 + 4 * points,
        }
    }

    /// The normalized pupil points of the two fan axes, for a ray fan.
    #[must_use]
    pub fn fan_points(axis: FanAxis, samples: usize) -> Vec<Pupil> {
        let n = samples.max(2);
        (0..n)
            .map(|i| {
                let t = -1.0 + 2.0 * i as f64 / (n - 1) as f64;
                match axis {
                    FanAxis::Tangential => Pupil::new(0.0, t),
                    FanAxis::Sagittal => Pupil::new(t, 0.0),
                }
            })
            .collect()
    }
}

/// Which fan a ray fan plots.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FanAxis {
    /// The y–z plane (pupil `py`).
    Tangential,
    /// The x–z plane (pupil `px`).
    Sagittal,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hexapolar_has_the_right_count_and_stays_inside() {
        for rings in 1..=5 {
            let p = PupilPattern::hexapolar(rings);
            let points = p.points();
            assert_eq!(points.len(), p.count());
            assert_eq!(points.len(), 1 + 3 * rings * (rings + 1));
            assert!(points.iter().all(Pupil::is_inside));
            assert!(points.iter().any(|q| (q.radius() - 1.0).abs() < 1e-12));
            assert_eq!(points[0], Pupil::on_axis());
        }
    }

    #[test]
    fn rectangular_covers_the_square() {
        let points = PupilPattern::rectangular(3, 5).points();
        assert_eq!(points.len(), 15);
        assert!(points.iter().any(|p| p.px.abs() == 1.0 && p.py.abs() == 1.0));
    }

    #[test]
    fn cross_lies_on_the_axes() {
        let points = PupilPattern::cross(3).points();
        assert_eq!(points.len(), 13);
        assert!(points.iter().all(|p| p.px == 0.0 || p.py == 0.0));
    }

    #[test]
    fn fan_points_span_minus_one_to_one() {
        let t = PupilPattern::fan_points(FanAxis::Tangential, 5);
        assert_eq!(t.len(), 5);
        assert!((t[0].py + 1.0).abs() < 1e-12 && t[0].px == 0.0);
        assert!((t[4].py - 1.0).abs() < 1e-12);
        let s = PupilPattern::fan_points(FanAxis::Sagittal, 3);
        assert!((s[1].px).abs() < 1e-12 && s.iter().all(|p| p.py == 0.0));
    }
}
