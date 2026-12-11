// Follows Optiland, optiland/mtf/geometric.py (Smith, *Modern Optical
// Engineering*, 3rd ed., §11.9: the histogram Fourier transform of the spot)
// and optiland/mtf/fft.py (the tangential/sagittal slices of the pupil
// autocorrelation, and its frequency calibration): translated, not copied.
//! Modulation transfer functions: the geometric one from a spot diagram and the
//! diffraction one from the pupil function.
//!
//! Both report the **modulation** of a sinusoidal target, from 0 to 1, as a
//! function of spatial frequency in cycles per millimetre of the image plane,
//! in the two standard directions: **tangential** (the meridional one, along
//! the field's own plane — pupil `y` here, the plane a field in `y` fans out
//! in) and **sagittal** (the orthogonal one, pupil `x`).
//!
//! # The geometric MTF
//!
//! The spot diagram is the impulse response of a ray-traced system, so its
//! Fourier transform is that system's transfer function: bin the spot along one
//! axis, then evaluate `|Σ_k c_k·exp(2πi·f·x_k)| / Σ_k c_k` at each frequency,
//! where `c_k` is the number of rays in bin `k` at position `x_k`. It is the
//! ray-optics answer and it is defined past the diffraction cutoff, where a
//! real system cannot respond; the diffraction curve below is the bound.
//!
//! The bin count and the pupil sampling are part of the answer, not details of
//! the implementation: a spot sampled with `n × n` rays and binned into `bins`
//! cells resolves the impulse response to `bins` cells, and no more.
//!
//! # The diffraction MTF
//!
//! For an incoherent image the optical transfer function is the normalized
//! autocorrelation of the complex pupil function,
//!
//! ```text
//! OTF(f) = ∫ P(u)·P*(u − f) du / ∫ |P(u)|² du,
//! ```
//!
//! and the MTF is its modulus. [`Mtf::diffraction`] evaluates it directly on
//! the cuts the two directions need — one complex autocorrelation per axis,
//! `size` lags long — which is the same number as the FFT of the
//! [`DiffractionPsf`](super::DiffractionPsf) at those lags (a test pins that),
//! for a fraction of the work. The last lag is the diffraction cutoff
//! `n·bandwidth / λ`, where the two pupil edges stop overlapping and the MTF
//! reaches zero.

use taffeta_core::nalgebra::Complex;
use taffeta_core::types::Vec2;

use crate::aiming::Launcher;
use crate::error::{Result, SeqError};
use crate::field::Field;

use super::psf::{PupilFunction, image_bandwidth, image_index};
use super::sampling::PupilPattern;
use super::spot::SpotDiagram;

/// Which analysis produced a curve.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MtfKind {
    /// The Fourier transform of the traced spot diagram: ray optics.
    Geometric,
    /// The normalized autocorrelation of the traced pupil function: wave optics.
    Diffraction,
}

/// One MTF curve: the frequencies it is sampled at and its modulations.
#[derive(Debug, Clone, PartialEq)]
pub struct MtfCurve {
    /// Spatial frequencies in cycles per millimetre.
    pub frequencies_cpmm: Vec<f64>,
    /// Modulations at those frequencies, in `[0, 1]`.
    pub values: Vec<f64>,
    /// The diffraction cutoff of this direction, `n·bandwidth / λ` in cycles/mm.
    /// The geometric curve is sampled past it; the diffraction one ends there.
    pub cutoff_cpmm: f64,
}

impl MtfCurve {
    /// The modulation at a frequency, interpolated linearly between samples and
    /// clamped to the ends of the curve.
    #[must_use]
    pub fn at(&self, frequency_cpmm: f64) -> f64 {
        let (Some(first), Some(last)) = (self.frequencies_cpmm.first(), self.frequencies_cpmm.last())
        else {
            return 0.0;
        };
        if frequency_cpmm <= *first || frequency_cpmm.is_nan() {
            return self.values.first().copied().unwrap_or(0.0);
        }
        if frequency_cpmm >= *last {
            return self.values.last().copied().unwrap_or(0.0);
        }
        let position = self
            .frequencies_cpmm
            .windows(2)
            .position(|pair| frequency_cpmm < pair[1])
            .unwrap_or(0);
        let (lower, upper) = (self.frequencies_cpmm[position], self.frequencies_cpmm[position + 1]);
        let span = upper - lower;
        let fraction = if span > 0.0 { (frequency_cpmm - lower) / span } else { 0.0 };
        let a = self.values.get(position).copied().unwrap_or(0.0);
        let b = self.values.get(position + 1).copied().unwrap_or(0.0);
        a + (b - a) * fraction
    }

    /// The frequency at which the curve first falls to `value`, interpolated
    /// linearly, or `None` when it never does.
    #[must_use]
    pub fn frequency_at(&self, value: f64) -> Option<f64> {
        for pair in 0..self.values.len().saturating_sub(1) {
            let (f0, v0) = (self.frequencies_cpmm[pair], self.values[pair]);
            let (f1, v1) = (self.frequencies_cpmm[pair + 1], self.values[pair + 1]);
            if (v0 >= value && v1 <= value) || (v0 <= value && v1 >= value) {
                if (v1 - v0).abs() < f64::EPSILON {
                    return Some(f0);
                }
                return Some(f0 + (f1 - f0) * (value - v0) / (v1 - v0));
            }
        }
        None
    }

    /// The area under the curve up to the cutoff, in cycles/mm.
    #[must_use]
    pub fn area(&self) -> f64 {
        self.frequencies_cpmm
            .windows(2)
            .zip(self.values.windows(2))
            .map(|(f, v)| (f[1] - f[0]) * 0.5 * (v[0] + v[1]))
            .sum()
    }
}

/// A modulation transfer function at one field and wavelength.
#[derive(Debug, Clone, PartialEq)]
pub struct Mtf {
    /// The field the curves were computed for.
    pub field: Field,
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// Which analysis produced them.
    pub kind: MtfKind,
    /// The meridional curve, along the field's own plane (pupil `y`).
    pub tangential: MtfCurve,
    /// The orthogonal curve (pupil `x`).
    pub sagittal: MtfCurve,
}

impl Mtf {
    /// The **geometric** MTF of a traced spot diagram.
    ///
    /// `pattern` samples the pupil; its samples outside the nominal pupil disc
    /// are ignored, which makes a rectangular pattern the uniform disc grid
    /// Optiland's `GeometricMTF` traces. `bins` is the number of cells the spot
    /// is histogrammed into along each axis (Optiland uses its number of
    /// frequency samples plus one). The cutoff is the traced marginal rays' one,
    /// so a geometric curve can be compared with the diffraction limit of the
    /// same field.
    ///
    /// # Errors
    /// The errors of [`SpotDiagram::compute_with`] and of the marginal-ray
    /// calibration, plus [`SeqError::Analysis`] when no sample reaches the image
    /// inside the pupil.
    pub fn geometric(
        launcher: &Launcher<'_>,
        field: Field,
        frequencies_cpmm: &[f64],
        bins: usize,
        pattern: PupilPattern,
    ) -> Result<Self> {
        let spot = SpotDiagram::compute_with(launcher, field, pattern)?;
        let bandwidth = image_bandwidth(launcher, field)?;
        let momentum = image_index(launcher)? / (launcher.wavelength_nm() * 1e-6);
        let cutoff = Vec2::new(bandwidth.x * momentum, bandwidth.y * momentum);
        Self::geometric_from_spot(&spot, frequencies_cpmm, bins, cutoff)
    }

    /// The geometric MTF of an existing spot diagram, with the cutoff supplied
    /// by the caller (in cycles/mm, `(sagittal, tangential)`).
    ///
    /// # Errors
    /// [`SeqError::Analysis`] when no sample of the diagram reaches the image
    /// inside the pupil disc.
    pub fn geometric_from_spot(
        spot: &SpotDiagram,
        frequencies_cpmm: &[f64],
        bins: usize,
        cutoff_cpmm: Vec2,
    ) -> Result<Self> {
        let mut sagittal = Vec::new();
        let mut tangential = Vec::new();
        for point in &spot.points {
            if !point.pupil.is_inside() {
                continue;
            }
            if let Some(image) = point.point {
                sagittal.push(image.x);
                tangential.push(image.y);
            }
        }
        if sagittal.is_empty() {
            return Err(SeqError::Analysis(
                "no spot sample reaches the image inside the pupil, so there is no geometric MTF"
                    .into(),
            ));
        }
        let curve = |values: &[f64], cutoff: f64| MtfCurve {
            frequencies_cpmm: frequencies_cpmm.to_vec(),
            values: line_spread_mtf(values, frequencies_cpmm, bins),
            cutoff_cpmm: cutoff,
        };
        Ok(Self {
            field: spot.field,
            wavelength_nm: spot.wavelength_nm,
            kind: MtfKind::Geometric,
            tangential: curve(&tangential, cutoff_cpmm.y),
            sagittal: curve(&sagittal, cutoff_cpmm.x),
        })
    }

    /// The **diffraction** MTF of a pupil function: the normalized
    /// autocorrelation of the pupil, both cuts.
    ///
    /// The curves run from 0 to the cutoff in `size` samples, one per pupil lag,
    /// so `frequencies_cpmm[k] = k·n·bandwidth / ((size − 1)·λ)`.
    #[must_use]
    pub fn diffraction(pupil: &PupilFunction) -> Self {
        let steps = pupil.frequency_step_cpmm();
        let cutoff = pupil.cutoff_cpmm();
        let frequencies = |step: f64| -> Vec<f64> { (0..pupil.size).map(|lag| lag as f64 * step).collect() };
        let energy: f64 = pupil.samples.iter().map(Complex::norm_sqr).sum();
        let curve = |axis: Axis, step: f64, cutoff_cpmm: f64| MtfCurve {
            frequencies_cpmm: frequencies(step),
            values: autocorrelation(pupil, axis, energy),
            cutoff_cpmm,
        };
        Self {
            field: pupil.field,
            wavelength_nm: pupil.wavelength_nm,
            kind: MtfKind::Diffraction,
            tangential: curve(Axis::Tangential, steps.y, cutoff.y),
            sagittal: curve(Axis::Sagittal, steps.x, cutoff.x),
        }
    }

    /// Traces a pupil of `pupil_size × pupil_size` samples and returns its
    /// diffraction MTF.
    ///
    /// # Errors
    /// As [`PupilFunction::compute`].
    pub fn diffraction_with(launcher: &Launcher<'_>, field: Field, pupil_size: usize) -> Result<Self> {
        let pupil = PupilFunction::compute(launcher, field, pupil_size)?;
        Ok(Self::diffraction(&pupil))
    }

    /// Both curves at one frequency, `(tangential, sagittal)`.
    #[must_use]
    pub fn at(&self, frequency_cpmm: f64) -> (f64, f64) {
        (self.tangential.at(frequency_cpmm), self.sagittal.at(frequency_cpmm))
    }

    /// The diffraction-limited curve of this analysis' cutoff, sampled at the
    /// tangential curve's frequencies.
    #[must_use]
    pub fn diffraction_limit(&self) -> MtfCurve {
        let cutoff = self.tangential.cutoff_cpmm;
        MtfCurve {
            frequencies_cpmm: self.tangential.frequencies_cpmm.clone(),
            values: self
                .tangential
                .frequencies_cpmm
                .iter()
                .map(|frequency| diffraction_limited_mtf(*frequency, cutoff))
                .collect(),
            cutoff_cpmm: cutoff,
        }
    }

    /// A frequency grid from zero to the tangential cutoff in `points` samples,
    /// for a geometric analysis.
    #[must_use]
    pub fn frequency_grid(cutoff_cpmm: f64, points: usize) -> Vec<f64> {
        let points = points.max(2);
        (0..points)
            .map(|index| cutoff_cpmm * index as f64 / (points - 1) as f64)
            .collect()
    }
}

/// The diffraction-limited MTF of a clear circular pupil at `frequency_cpmm`
/// over a cutoff `cutoff_cpmm`, in `[0, 1]`:
///
/// ```text
/// MTF(f) = 2/π·(φ − cos φ·sin φ),   φ = arccos(f / f_c).
/// ```
///
/// A zero frequency gives one and the cutoff gives zero; frequencies outside
/// `[0, cutoff_cpmm]` are clamped to those limits.
#[must_use]
pub fn diffraction_limited_mtf(frequency_cpmm: f64, cutoff_cpmm: f64) -> f64 {
    if cutoff_cpmm <= 0.0 || cutoff_cpmm.is_nan() {
        return 0.0;
    }
    let ratio = (frequency_cpmm / cutoff_cpmm).clamp(0.0, 1.0);
    let phi = ratio.acos();
    2.0 / core::f64::consts::PI * (phi - phi.cos() * phi.sin())
}

/// Which cut of the pupil an autocorrelation follows.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Axis {
    /// Pupil `x`, the column index: the sagittal direction.
    Sagittal,
    /// Pupil `y`, the row index: the tangential direction.
    Tangential,
}

/// The `(index, line)` sample of a cut: `(column, row)` for the sagittal one and
/// `(row, column)` for the tangential one, so both loops read the grid the same
/// way.
fn cut_sample(pupil: &PupilFunction, axis: Axis, index: usize, line: usize) -> Complex<f64> {
    match axis {
        Axis::Sagittal => pupil.at(index, line),
        Axis::Tangential => pupil.at(line, index),
    }
}

/// The modulus of the normalized autocorrelation of the pupil along one cut:
/// `|Σ_u P(u)·P*(u + lag)| / Σ_u |P(u)|²`, one value per lag.
fn autocorrelation(pupil: &PupilFunction, axis: Axis, energy: f64) -> Vec<f64> {
    let size = pupil.size;
    if energy <= 0.0 || energy.is_nan() {
        return vec![0.0; size];
    }
    let mut values = Vec::with_capacity(size);
    for lag in 0..size {
        let mut sum = Complex::new(0.0, 0.0);
        for line in 0..size {
            for index in 0..size - lag {
                let near = cut_sample(pupil, axis, index, line);
                if near.norm_sqr() == 0.0 {
                    continue;
                }
                let far = cut_sample(pupil, axis, index + lag, line);
                if far.norm_sqr() == 0.0 {
                    continue;
                }
                sum += near * far.conj();
            }
        }
        values.push(sum.norm() / energy);
    }
    values
}

/// The geometric MTF of one direction: the modulus of the Fourier transform of
/// the histogram of `values`.
///
/// Zero extent — a single point, or a spot with no width along this axis — is a
/// delta function, whose transform is one at every frequency.
fn line_spread_mtf(values: &[f64], frequencies_cpmm: &[f64], bins: usize) -> Vec<f64> {
    let bins = bins.max(1);
    let low = values.iter().copied().fold(f64::INFINITY, f64::min);
    let high = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if values.is_empty() || high <= low {
        return vec![1.0; frequencies_cpmm.len()];
    }
    let width = (high - low) / bins as f64;
    let mut counts = vec![0.0; bins];
    for value in values {
        let index = (((value - low) / width).floor().max(0.0) as usize).min(bins - 1);
        counts[index] += 1.0;
    }
    let total: f64 = counts.iter().sum();
    // One rotation per frequency instead of a sine and a cosine per cell: the
    // phase of cell k is `phase_0 + k·step`, so a complex multiply walks the
    // bins. The drift over `bins` steps is a few parts in 1e13.
    frequencies_cpmm
        .iter()
        .map(|frequency| {
            let phase = core::f64::consts::TAU * frequency;
            let (sin, cos) = (phase * width).sin_cos();
            let step = Complex::new(cos, sin);
            let (sin, cos) = (phase * (low + 0.5 * width)).sin_cos();
            let mut twiddle = Complex::new(cos, sin);
            let mut sum = Complex::new(0.0, 0.0);
            for count in &counts {
                sum += twiddle * *count;
                twiddle *= step;
            }
            sum.norm() / total
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_diffraction_limit_curve_is_the_textbook_one() {
        assert!((diffraction_limited_mtf(0.0, 100.0) - 1.0).abs() < 1e-15);
        assert!(diffraction_limited_mtf(100.0, 100.0).abs() < 1e-15);
        assert!(diffraction_limited_mtf(150.0, 100.0).abs() < 1e-15, "past the cutoff");
        // At f = f_c/2, φ = π/3: 2/π(π/3 − (1/2)(√3/2)).
        let want = 2.0 / core::f64::consts::PI
            * (core::f64::consts::FRAC_PI_3 - 0.5 * 0.75_f64.sqrt());
        assert!((diffraction_limited_mtf(50.0, 100.0) - want).abs() < 1e-12);
    }

    #[test]
    fn a_single_point_has_unit_modulation_at_every_frequency() {
        let frequencies = [0.0, 10.0, 100.0];
        let values = line_spread_mtf(&[0.25, 0.25, 0.25], &frequencies, 64);
        for value in values {
            assert!((value - 1.0).abs() < 1e-15);
        }
    }

    #[test]
    fn an_even_pair_of_points_has_a_cosine_modulation() {
        // Two points at ±a: the OTF is cos(2πf·a) in magnitude, so the MTF is
        // one at f = 0 and falls to zero at f = 1/(4a).
        let a = 0.002;
        let points = [-a, a];
        let frequencies = [0.0, 1.0 / (8.0 * a), 1.0 / (4.0 * a)];
        let mtf = line_spread_mtf(&points, &frequencies, 64);
        assert!((mtf[0] - 1.0).abs() < 1e-12, "{mtf:?}");
        assert!((mtf[1] - (core::f64::consts::FRAC_PI_4).cos()).abs() < 5e-2, "{mtf:?}");
        assert!(mtf[2] < 0.1, "a half-period across the pair nulls it: {mtf:?}");
    }

    #[test]
    fn a_curve_interpolates_between_its_samples() {
        let curve = MtfCurve { frequencies_cpmm: vec![0.0, 100.0], values: vec![1.0, 0.0], cutoff_cpmm: 100.0 };
        assert!((curve.at(50.0) - 0.5).abs() < 1e-12);
        assert!((curve.at(-10.0) - 1.0).abs() < 1e-12);
        assert!(curve.at(200.0).abs() < 1e-12);
        assert!((curve.frequency_at(0.5).unwrap_or(f64::NAN) - 50.0).abs() < 1e-12);
        assert!((curve.area() - 50.0).abs() < 1e-12);
    }
}
