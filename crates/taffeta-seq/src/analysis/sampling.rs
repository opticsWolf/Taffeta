// Follows Optiland, optiland/rays/ray_aiming/parameterization.py (pupil sampling):
// translated, not copied.
//! Pupil sampling patterns.
//!
//! Every pattern returns normalized [`Pupil`] coordinates, so the same samples
//! serve any stop size, field and wavelength. The patterns are the ones optical
//! design software offers: a hexapolar grid (uniform coverage of the disc with
//! concentric rings), a rectangular grid (a square pupil map), and a cross (the
//! two fan axes, for ray fans and OPD fans).

use taffeta_core::sampling::maps::{Spectrum, rectangle, wavelength_band};
pub use taffeta_core::sampling::sequence::Sequence;

use crate::error::{Result, SeqError};
use crate::field::{Field, Pupil};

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
    /// Scrambled Sobol points uniformly distributed over the pupil disc.
    Sobol {
        /// Number of points. Powers of two give the best stratification.
        points: usize,
        /// Scramble seed.
        seed: u64,
    },
}

/// How a spot analysis samples the pupil.
pub type PupilSampling = PupilPattern;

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

    /// The pupil points of the pattern. Ring and cross patterns start at the centre.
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
                    let offset = if ring % 2 == 0 {
                        std::f64::consts::PI / count as f64
                    } else {
                        0.0
                    };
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
                    let py = if ny == 1 {
                        0.0
                    } else {
                        -1.0 + 2.0 * j as f64 / (ny - 1) as f64
                    };
                    for i in 0..nx {
                        let px = if nx == 1 {
                            0.0
                        } else {
                            -1.0 + 2.0 * i as f64 / (nx - 1) as f64
                        };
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
            Self::Sobol { points, seed } => Sequence::Sobol
                .iter::<2>(seed)
                .take(points)
                .map(|[u, v]| disc_pupil(u, v))
                .collect(),
        }
    }

    /// Number of points the pattern produces.
    #[must_use]
    pub fn count(&self) -> usize {
        match *self {
            Self::Hexapolar { rings } => 1 + 3 * rings * (rings + 1),
            Self::Rectangular { x, y } => x.max(1) * y.max(1),
            Self::Cross { points } => 1 + 4 * points,
            Self::Sobol { points, .. } => points,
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

pub(super) fn disc_pupil(u: f64, v: f64) -> Pupil {
    // Sample area radius and azimuth. This has a constant area Jacobian
    // and avoids the derivative seams of the concentric map in the MTF.
    Pupil::from_polar(u.sqrt(), core::f64::consts::TAU * v)
}

/// Wavelength distribution of a sampled geometric MTF.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum MtfWavelengths<'a> {
    /// Use the launcher's nominal wavelength.
    #[default]
    Mono,
    /// A uniform band in nanometres.
    Band {
        /// Lower wavelength in nm.
        min_nm: f64,
        /// Upper wavelength in nm.
        max_nm: f64,
    },
    /// A piecewise-linear spectral probability density.
    Spectrum(&'a Spectrum),
}

impl MtfWavelengths<'_> {
    pub(super) fn bounds(self) -> Option<(f64, f64)> {
        match self {
            Self::Mono => None,
            Self::Band { min_nm, max_nm } => Some((min_nm, max_nm)),
            Self::Spectrum(spectrum) => Some(spectrum.bounds()),
        }
    }

    pub(super) fn sample(self, u: f64, nominal_nm: f64) -> f64 {
        match self {
            Self::Mono => nominal_nm,
            Self::Band { min_nm, max_nm } => wavelength_band(u, min_nm, max_nm),
            Self::Spectrum(spectrum) => spectrum.sample(u),
        }
    }
}

/// A uniform rectangular patch centred on the requested field.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MtfFieldPatch {
    /// Half-width along x, in degrees for an angular field or mm for a height.
    pub half_x: f64,
    /// Half-width along y, in degrees for an angular field or mm for a height.
    pub half_y: f64,
}

impl MtfFieldPatch {
    pub(super) fn sample(self, field: Field, u: f64, v: f64) -> Field {
        let (x, y) = rectangle(u, v, self.half_x, self.half_y);
        match field {
            Field::Angle { x_deg, y_deg } => Field::angle(x_deg + x, y_deg + y),
            Field::Height { x_mm, y_mm } => Field::height(x_mm + x, y_mm + y),
        }
    }
}

/// Optional sampling dimensions and the seed used to choose independent scrambles.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct MtfSampleDomain<'a> {
    /// Wavelength distribution.
    pub wavelengths: MtfWavelengths<'a>,
    /// The field patch. Its spots are registered to their nominal-wavelength chief rays.
    pub field_patch: Option<MtfFieldPatch>,
    /// Base seed. A fixed seed reproduces the same samples.
    pub seed: u64,
}

impl MtfSampleDomain<'_> {
    pub(super) fn validate(self) -> Result<()> {
        if let Some((lo, hi)) = self.wavelengths.bounds()
            && !(lo.is_finite() && hi.is_finite() && lo > 0.0 && hi > lo)
        {
            return Err(SeqError::Analysis(
                "sampled MTF needs a finite positive wavelength interval".into(),
            ));
        }
        if let Some(patch) = self.field_patch
            && (!patch.half_x.is_finite() || !patch.half_y.is_finite() || patch.half_x < 0.0 || patch.half_y < 0.0)
        {
            return Err(SeqError::Analysis(
                "sampled MTF needs finite nonnegative field half-widths".into(),
            ));
        }
        Ok(())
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
