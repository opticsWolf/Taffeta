// Follows Optiland, optiland/mtf/geometric.py (Smith, *Modern Optical
// Engineering*, 3rd ed., §11.9: the histogram Fourier transform of the spot)
// and optiland/mtf/fft.py (the tangential/sagittal slices of the pupil
// autocorrelation, and its frequency calibration): translated, not copied.
//! Modulation transfer functions from geometric rays and from the diffraction
//! pupil function.
//!
//! Both report the **modulation** of a sinusoidal target, from 0 to 1, as a
//! function of spatial frequency in cycles per millimetre of the image plane,
//! in the two standard directions: **tangential** (the meridional one, along
//! the field's own plane — pupil `y` here, the plane a field in `y` fans out
//! in) and **sagittal** (the orthogonal one, pupil `x`).
//!
//! On a **curved image** the geometric MTF counts millimetres of the hits projected
//! along the image's axis on the plane of its vertex. Along a surface that slopes by
//! `β` the same modulation has `cos β` times the frequency, in the direction of the
//! slope. The diffraction MTF and every cutoff belong to a flat image parallel to
//! the vertex plane, through the chief ray's hit. The two scales agree on a flat
//! image only: on a steep one a geometric curve must not be held against its own
//! cutoff. [`Mtf::geometric_on_surface`],
//! [`Mtf::geometric_sampled_on_surface`] and [`Mtf::diffraction_on_surface`] count
//! cycles per millimetre in the [`TangentPlane`] of the field instead. Tangential is
//! then its `y` and sagittal its `x`, the cutoff belongs to the local normal, and
//! all of them share one scale.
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
//! [`Mtf::geometric_sampled`] also integrates the complex transfer function
//! directly over the pupil and estimates its error from independent scrambles.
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

use rayon::prelude::*;
use taffeta_core::nalgebra::Complex;
use taffeta_core::sampling::sequence::SequenceIter;
use taffeta_core::types::{Vec2, Vec3};

use crate::aiming::Launcher;
use crate::error::{Result, SeqError};
use crate::field::{Field, Pupil};
use crate::packet::{BundleOptions, trace_bundle};

use super::psf::{JonesPupil, PupilFunction, image_bandwidth, image_index};
use super::sampling::{MtfSampleDomain, PupilPattern, Sequence, disc_pupil};
use super::spot::{SpotDiagram, SurfaceSpot};
use super::tangent::TangentPlane;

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
        let (Some(first), Some(last)) = (self.frequencies_cpmm.first(), self.frequencies_cpmm.last()) else {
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
        let fraction = if span > 0.0 {
            (frequency_cpmm - lower) / span
        } else {
            0.0
        };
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

/// Work per replicate for a sampled geometric MTF.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SampledMtf {
    /// Points per scramble. Powers of two give the best Sobol stratification.
    pub points: usize,
    /// Number of independent scrambles (or pseudo-random streams), at least two.
    pub scrambles: usize,
    /// Sampling sequence.
    pub sequence: Sequence,
}

/// Absolute standard-error target for both directions at every frequency.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MtfErrorTarget {
    /// Requested standard error in modulation units, for example 0.002.
    pub standard_error: f64,
    /// Maximum points per scramble. The initial count doubles up to this limit.
    pub max_points: usize,
}

/// Sampled curves and uncertainty at each of their frequencies.
#[derive(Debug, Clone, PartialEq)]
pub struct SampledMtfResult {
    /// Geometric MTF. The reported wavelength and cutoffs refer to the nominal
    /// launcher and the centre field.
    pub mtf: Mtf,
    /// One standard error per tangential value, in modulation units.
    pub tangential_standard_error: Vec<f64>,
    /// One standard error per sagittal value, in modulation units.
    pub sagittal_standard_error: Vec<f64>,
    /// Points drawn per scramble, including vignetted rays.
    pub points: usize,
    /// Number of scrambles.
    pub scrambles: usize,
    /// Number of sampled pupil rays reaching the image across all scrambles.
    pub image_hits: usize,
    /// Whether a requested target was met, or `None` with a fixed ray count.
    pub target_met: Option<bool>,
}

impl Mtf {
    /// Integrates the complex geometric transfer function directly over the
    /// pupil, at one field and wavelength. See [`Self::geometric_sampled_with`].
    ///
    /// # Errors
    /// As [`Self::geometric_sampled_with`].
    pub fn geometric_sampled(
        launcher: &Launcher<'_>,
        field: Field,
        frequencies_cpmm: &[f64],
        sampling: &SampledMtf,
    ) -> Result<SampledMtfResult> {
        Self::geometric_sampled_with(launcher, field, frequencies_cpmm, sampling, &MtfSampleDomain::default())
    }

    /// Integrates the complex geometric transfer function over the pupil and
    /// optional wavelength and field distributions. Each ray reaching the
    /// image has equal weight. For a field patch, image positions are measured
    /// from the nominal-wavelength chief ray at each sampled field. The
    /// modulation is the magnitude of the resulting mean phasor.
    ///
    /// The standard error comes from deleting each scramble in turn
    /// (the jackknife). The complex mean is unbiased for an unvignetted pupil,
    /// but its magnitude can have finite-sample bias, especially near a null.
    /// An infinite error indicates that only one scramble reached the image.
    ///
    /// # Errors
    /// Invalid sampling parameters, launch or trace errors, a missing patch
    /// chief-ray image at a transmitting field, or no ray reaching the image.
    pub fn geometric_sampled_with(
        launcher: &Launcher<'_>,
        field: Field,
        frequencies_cpmm: &[f64],
        sampling: &SampledMtf,
        domain: &MtfSampleDomain<'_>,
    ) -> Result<SampledMtfResult> {
        sampled_mtf(launcher, field, frequencies_cpmm, *sampling, *domain, None, None)
    }

    /// Starts with the given sampling budget and extends the same sequences
    /// until every estimated standard error is within the absolute target or
    /// the cap is reached. The estimate is returned in either case.
    ///
    /// # Errors
    /// As [`Self::geometric_sampled_with`], or if the target or cap is invalid.
    pub fn geometric_sampled_to_error(
        launcher: &Launcher<'_>,
        field: Field,
        frequencies_cpmm: &[f64],
        sampling: &SampledMtf,
        domain: &MtfSampleDomain<'_>,
        target: MtfErrorTarget,
    ) -> Result<SampledMtfResult> {
        sampled_mtf(
            launcher,
            field,
            frequencies_cpmm,
            *sampling,
            *domain,
            Some(target),
            None,
        )
    }

    /// [`Self::geometric_sampled_with`] with the frequencies along a curved image,
    /// in the [`TangentPlane`] of `field`; with a `target`,
    /// [`Self::geometric_sampled_to_error`].
    ///
    /// A field patch keeps the plane of its centre, so it should be small against
    /// the radius of the image.
    ///
    /// # Errors
    /// As those two and [`TangentPlane::at_field`].
    pub fn geometric_sampled_on_surface(
        launcher: &Launcher<'_>,
        field: Field,
        frequencies_cpmm: &[f64],
        sampling: &SampledMtf,
        domain: &MtfSampleDomain<'_>,
        target: Option<MtfErrorTarget>,
    ) -> Result<SampledMtfResult> {
        let plane = TangentPlane::at_field(launcher, field)?;
        sampled_mtf(
            launcher,
            field,
            frequencies_cpmm,
            *sampling,
            *domain,
            target,
            Some(plane),
        )
    }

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
        let bandwidth = image_bandwidth(launcher, field, None)?;
        let momentum = image_index(launcher)? / (launcher.wavelength_nm() * 1e-6);
        let cutoff = Vec2::new(bandwidth.x * momentum, bandwidth.y * momentum);
        Self::geometric_from_spot(&spot, frequencies_cpmm, bins, cutoff)
    }

    /// [`Self::geometric`] with the frequencies and the cutoff along a curved
    /// image, in the [`TangentPlane`] of `field`.
    ///
    /// # Errors
    /// As [`Self::geometric`] and [`SurfaceSpot::compute_with`].
    pub fn geometric_on_surface(
        launcher: &Launcher<'_>,
        field: Field,
        frequencies_cpmm: &[f64],
        bins: usize,
        pattern: PupilPattern,
    ) -> Result<Self> {
        let spot = SurfaceSpot::compute_with(launcher, field, pattern)?;
        let bandwidth = image_bandwidth(launcher, field, Some(&spot.plane))?;
        let cutoff = bandwidth * (image_index(launcher)? / (launcher.wavelength_nm() * 1e-6));
        Self::geometric_from_spot(&spot.diagram, frequencies_cpmm, bins, cutoff)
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
                "no spot sample reaches the image inside the pupil, so there is no geometric MTF".into(),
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
        Self::diffraction_components(&[pupil])
    }

    /// The diffraction MTF of a Jones pupil. The complex autocorrelations of
    /// the two orthogonal fields are summed before taking their modulus.
    #[must_use]
    pub fn diffraction_jones(pupil: &JonesPupil) -> Self {
        Self::diffraction_components(&pupil.components())
    }

    fn diffraction_components(components: &[&PupilFunction]) -> Self {
        let pupil = components[0];
        let steps = pupil.frequency_step_cpmm();
        let cutoff = pupil.cutoff_cpmm();
        let frequencies = |step: f64| -> Vec<f64> { (0..pupil.size).map(|lag| lag as f64 * step).collect() };
        let energy: f64 = components
            .iter()
            .flat_map(|pupil| &pupil.samples)
            .map(Complex::norm_sqr)
            .sum();
        let curve = |axis: Axis, step: f64, cutoff_cpmm: f64| MtfCurve {
            frequencies_cpmm: frequencies(step),
            values: autocorrelation(components, pupil.size, axis, energy),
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

    /// [`Self::diffraction_with`] with the frequencies and the cutoff along a
    /// curved image, in the [`TangentPlane`] of `field`.
    ///
    /// # Errors
    /// As [`PupilFunction::compute_on_surface`].
    pub fn diffraction_on_surface(launcher: &Launcher<'_>, field: Field, pupil_size: usize) -> Result<Self> {
        let pupil = PupilFunction::compute_on_surface(launcher, field, pupil_size)?;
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

fn sampled_mtf(
    launcher: &Launcher<'_>,
    field: Field,
    frequencies: &[f64],
    sampling: SampledMtf,
    domain: MtfSampleDomain<'_>,
    target: Option<MtfErrorTarget>,
    plane: Option<TangentPlane>,
) -> Result<SampledMtfResult> {
    let max = target.map_or(sampling.points, |target| target.max_points);
    if sampling.points == 0
        || sampling.points > max
        || sampling.scrambles < 2
        || max.checked_mul(sampling.scrambles).is_none()
        || (sampling.sequence == Sequence::Sobol && max as u64 > u64::from(u32::MAX) + 1)
        || target.is_some_and(|target| !target.standard_error.is_finite() || target.standard_error <= 0.0)
    {
        return Err(SeqError::Analysis(
            "invalid sampled MTF point count, scramble count or error target".into(),
        ));
    }
    if frequencies
        .iter()
        .any(|f| *f < 0.0 || !(core::f64::consts::TAU * f).is_finite())
        || frequencies.windows(2).any(|pair| pair[0] > pair[1])
    {
        return Err(SeqError::Analysis(
            "sampled MTF needs sorted, finite nonnegative frequencies".into(),
        ));
    }
    domain.validate()?;
    let bandwidth = image_bandwidth(launcher, field, plane.as_ref())?;
    let cutoff = bandwidth * (image_index(launcher)? / (launcher.wavelength_nm() * 1e-6));
    let phase: Vec<_> = frequencies.iter().map(|f| core::f64::consts::TAU * f).collect();
    let origin = if domain.field_patch.is_none() {
        launcher
            .trace(field, Pupil::on_axis())?
            .image_record()
            .map_or_else(Vec2::zeros, |r| position(plane.as_ref(), &r.local))
    } else {
        Vec2::zeros()
    };
    let integration = MtfIntegration {
        launcher,
        field,
        domain,
        phase: &phase,
        origin,
        plane,
    };
    match (domain.wavelengths.bounds().is_some(), domain.field_patch.is_some()) {
        (false, false) => integration.run::<2>(sampling, target, frequencies, cutoff),
        (true, false) => integration.run::<3>(sampling, target, frequencies, cutoff),
        (false, true) => integration.run::<4>(sampling, target, frequencies, cutoff),
        (true, true) => integration.run::<5>(sampling, target, frequencies, cutoff),
    }
}

struct MtfIntegration<'a, 's> {
    launcher: &'a Launcher<'s>,
    field: Field,
    domain: MtfSampleDomain<'a>,
    phase: &'a [f64],
    origin: Vec2,
    plane: Option<TangentPlane>,
}

/// Where an image hit counts: in the tangent plane, or projected on the vertex plane.
fn position(plane: Option<&TangentPlane>, local: &Vec3) -> Vec2 {
    plane.map_or_else(|| Vec2::new(local.x, local.y), |plane| plane.project(local))
}

struct Scramble<const D: usize> {
    samples: SequenceIter<D>,
    sums: Vec<[Complex<f64>; 2]>,
    hits: usize,
}

impl MtfIntegration<'_, '_> {
    fn run<const D: usize>(
        &self,
        sampling: SampledMtf,
        target: Option<MtfErrorTarget>,
        frequencies: &[f64],
        cutoff: Vec2,
    ) -> Result<SampledMtfResult> {
        let mut runs: Vec<_> = (0..sampling.scrambles)
            .map(|i| {
                let seed = self
                    .domain
                    .seed
                    .wrapping_add((i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15));
                Scramble {
                    samples: sampling.sequence.iter::<D>(seed),
                    sums: vec![[Complex::default(); 2]; frequencies.len()],
                    hits: 0,
                }
            })
            .collect();
        let mut points = sampling.points;
        let mut previous = 0;
        loop {
            // Only independent scrambles run in parallel. Each sample sum
            // and the final reduction always follow the same order.
            runs.par_iter_mut()
                .try_for_each(|run| self.extend(run, points - previous))?;
            let hits = runs.iter().map(|run| run.hits).sum::<usize>();
            if hits > 0 {
                let estimates = |axis, cutoff_cpmm| {
                    let (values, errors) = (0..frequencies.len())
                        .map(|i| summarize_scrambles(&runs, hits, i, axis))
                        .unzip();
                    (
                        MtfCurve {
                            frequencies_cpmm: frequencies.to_vec(),
                            values,
                            cutoff_cpmm,
                        },
                        errors,
                    )
                };
                let (sagittal, sagittal_standard_error): (_, Vec<f64>) = estimates(0, cutoff.x);
                let (tangential, tangential_standard_error) = estimates(1, cutoff.y);
                let target_met = target.map(|target| {
                    sagittal_standard_error
                        .iter()
                        .chain(&tangential_standard_error)
                        .all(|&error| error <= target.standard_error)
                });
                if target_met != Some(false) || target.is_some_and(|target| points == target.max_points) {
                    return Ok(SampledMtfResult {
                        mtf: Mtf {
                            field: self.field,
                            wavelength_nm: self.launcher.wavelength_nm(),
                            kind: MtfKind::Geometric,
                            tangential,
                            sagittal,
                        },
                        tangential_standard_error,
                        sagittal_standard_error,
                        points,
                        scrambles: sampling.scrambles,
                        image_hits: hits,
                        target_met,
                    });
                }
            }
            match target {
                Some(target) if points < target.max_points => {
                    previous = points;
                    points = points.saturating_mul(2).min(target.max_points);
                }
                _ => return Err(SeqError::Analysis("no sampled MTF ray reaches the image".into())),
            }
        }
    }

    fn extend<const D: usize>(&self, run: &mut Scramble<D>, mut count: usize) -> Result<()> {
        const CHUNK: usize = 512;
        let options = BundleOptions {
            force_scalar: self.launcher.scalar_bundles(),
            reference: None,
        };
        let polychromatic = self.domain.wavelengths.bounds().is_some();
        let max_phase = self.phase.last().copied().unwrap_or(0.0);
        let fixed = self.launcher.for_field(self.field)?;
        let mut rays = Vec::with_capacity(CHUNK.min(count));
        let mut chiefs = Vec::new();
        let mut chief_slots = Vec::new();
        let mut traces = Vec::new();
        let mut chief_traces = Vec::new();
        while count > 0 {
            let chunk = count.min(CHUNK);
            rays.clear();
            chiefs.clear();
            chief_slots.clear();
            for u in run.samples.by_ref().take(chunk) {
                let pupil = disc_pupil(u[0], u[1]);
                let mut field = self.field;
                if let Some(patch) = self.domain.field_patch {
                    field = patch.sample(field, u[D - 2], u[D - 1]);
                }
                let ray = if polychromatic {
                    let wavelength = self.domain.wavelengths.sample(u[2], self.launcher.wavelength_nm());
                    let at = self.launcher.at_wavelength(wavelength)?;
                    let aim = at.aim(field, pupil)?;
                    if at.unreachable_reason(&aim).is_some() {
                        continue;
                    }
                    aim.ray
                } else if self.domain.field_patch.is_some() {
                    let aim = self.launcher.aim(field, pupil)?;
                    if self.launcher.unreachable_reason(&aim).is_some() {
                        continue;
                    }
                    aim.ray
                } else {
                    let aim = fixed.aim(pupil)?;
                    if self.launcher.unreachable_reason(&aim).is_some() {
                        continue;
                    }
                    aim.ray
                };
                if self.domain.field_patch.is_some() {
                    let chief_aim = self.launcher.aim(field, Pupil::on_axis())?;
                    if self.launcher.unreachable_reason(&chief_aim).is_some() {
                        chief_slots.push(None);
                    } else {
                        chief_slots.push(Some(chiefs.len()));
                        chiefs.push(chief_aim.ray);
                    }
                }
                rays.push(ray);
            }
            trace_bundle(self.launcher.system(), &rays, options, &mut traces)?;
            trace_bundle(self.launcher.system(), &chiefs, options, &mut chief_traces)?;
            for (i, trace) in traces.iter().enumerate() {
                let Some(image) = trace.image.filter(|_| trace.summary.blocked.is_none()) else {
                    continue;
                };
                let origin = if self.domain.field_patch.is_some() {
                    let Some(chief_index) = chief_slots[i] else {
                        return Err(SeqError::Analysis(
                            "a sampled field has an unreachable chief ray: real aiming found no ray through the centre of the stop"
                                .into(),
                        ));
                    };
                    let chief = &chief_traces[chief_index];
                    let image = chief.image.filter(|_| chief.summary.blocked.is_none()).ok_or_else(|| {
                        SeqError::Analysis("a sampled field has no chief-ray image for registration".into())
                    })?;
                    position(self.plane.as_ref(), &image.local)
                } else {
                    self.origin
                };
                let delta = position(self.plane.as_ref(), &image.local) - origin;
                if !(max_phase * delta.x).is_finite() || !(max_phase * delta.y).is_finite() {
                    return Err(SeqError::Analysis("non-finite phase in sampled MTF".into()));
                }
                for (sum, &phase) in run.sums.iter_mut().zip(self.phase) {
                    for axis in 0..2 {
                        let (sin, cos) = (phase * delta[axis]).sin_cos();
                        sum[axis] += Complex::new(cos, sin);
                    }
                }
                run.hits += 1;
            }
            count -= chunk;
        }
        Ok(())
    }
}

fn summarize_scrambles<const D: usize>(runs: &[Scramble<D>], hits: usize, frequency: usize, axis: usize) -> (f64, f64) {
    let sum: Complex<f64> = runs.iter().map(|run| run.sums[frequency][axis]).sum();
    let value = (sum.norm() / hits as f64).min(1.0);
    let mut mean = 0.0;
    let mut squares = 0.0;
    for (i, run) in runs.iter().enumerate() {
        let remaining = hits - run.hits;
        if remaining == 0 {
            // One scramble saw all the transmitted rays. More scrambles
            // need to see the image before the uncertainty can be estimated.
            return (value, f64::INFINITY);
        }
        let omit = (sum - run.sums[frequency][axis]).norm() / remaining as f64;
        let delta = omit - mean;
        mean += delta / (i + 1) as f64;
        squares += delta * (omit - mean);
    }
    let n = runs.len() as f64;
    (value, (squares * (n - 1.0) / n).max(0.0).sqrt())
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
fn autocorrelation(components: &[&PupilFunction], size: usize, axis: Axis, energy: f64) -> Vec<f64> {
    if energy <= 0.0 || energy.is_nan() {
        return vec![0.0; size];
    }
    let mut values = Vec::with_capacity(size);
    for lag in 0..size {
        let mut sum = Complex::new(0.0, 0.0);
        for pupil in components {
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
        let want = 2.0 / core::f64::consts::PI * (core::f64::consts::FRAC_PI_3 - 0.5 * 0.75_f64.sqrt());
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
        let curve = MtfCurve {
            frequencies_cpmm: vec![0.0, 100.0],
            values: vec![1.0, 0.0],
            cutoff_cpmm: 100.0,
        };
        assert!((curve.at(50.0) - 0.5).abs() < 1e-12);
        assert!((curve.at(-10.0) - 1.0).abs() < 1e-12);
        assert!(curve.at(200.0).abs() < 1e-12);
        assert!((curve.frequency_at(0.5).unwrap_or(f64::NAN) - 50.0).abs() < 1e-12);
        assert!((curve.area() - 50.0).abs() < 1e-12);
    }
}
