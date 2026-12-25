// Follows Optiland, optiland/psf/fft.py (`ScalarFFTPSF`: the square pupil grid,
// the zero-padded FFT and the Strehl normalisation) and optiland/mtf/fft.py
// (`_get_mtf_frequency_steps`): translated, not copied.
//! Point spread functions: the geometric spot density and the diffraction PSF.
//!
//! Two different objects share the name. The **geometric** PSF is the density of
//! the traced rays over a grid on the image plane: it says where the light
//! *rays* land, and it is the quantity a spot diagram samples. The
//! **diffraction** PSF is the squared modulus of the Fourier transform of the
//! complex pupil function, so it says where the light *field* goes; a perfect
//! system's is the Airy pattern, which no ray grid can show.
//!
//! # The pupil function
//!
//! [`PupilFunction`] samples the pupil on a square grid of `size × size` points
//! over the normalized pupil disc — the grid Optiland's `ScalarFFTPSF` builds,
//! so a row of it is a sagittal line and a column a tangential one. Each sample
//! carries
//!
//! - **amplitude** from the vignetting mask: `1` where the traced ray reached
//!   the image inside the nominal pupil disc, `0` elsewhere. No Fresnel,
//!   coating or apodisation amplitude is modelled, because none of the traced
//!   quantities carries one;
//! - **phase** `−2π·OPD` in waves of the trace wavelength, which is Optiland's
//!   sign ([`Wavefront`](super::Wavefront) already reports Optiland's OPD sign,
//!   see [`opd`](super::opd)).
//!
//! # The frequency scale
//!
//! A pupil lag of one grid step maps to a direction-cosine lag of
//! `bandwidth / (size − 1)`, where `bandwidth` is the difference between the two
//! marginal rays' direction cosines along that axis — `2·NA` of the image-space
//! cone, measured by tracing the four rim rays rather than by trusting the
//! paraxial model. That is Optiland's calibration, and it is why the grid's
//! last lag is exactly the diffraction cutoff `n·bandwidth / λ` and the Fourier
//! pixel is `λ·(size − 1) / (grid_size·n·bandwidth)` millimetres.
//!
//! On a **curved image** these are millimetres of a flat image parallel to the plane
//! of its vertex: the bandwidth is the part of the direction cosines in that plane.
//! [`PupilFunction::compute_on_surface`] takes the part in the tangent plane at the
//! chief ray's image point instead. The same field then has its pixels, its
//! frequencies and its cutoff along the surface.

use core::f64::consts::TAU;

use taffeta_core::nalgebra::Complex;
use taffeta_core::polarization::JonesVector;
use taffeta_core::types::{Vec2, Vec3};

use crate::aiming::Launcher;
use crate::error::{Result, SeqError};
use crate::field::{Field, Pupil};

use super::sampling::PupilPattern;
use super::spot::SpotDiagram;
use super::tangent::{MARGINAL, TangentPlane};

/// The vacuum wavelength a synthetic pupil is reported at, in nm: the helium d
/// line, so a pupil built by [`PupilFunction::ideal`] carries a plausible
/// wavelength for its frequency axis. Only the *shape* of an ideal pupil's PSF
/// and MTF is physical; the absolute scale is not.
const REFERENCE_NM: f64 = 587.5618;

/// The complex pupil function on a square grid over the normalized pupil.
///
/// Row-major with the **row index along pupil `y`** and the column index along
/// pupil `x`, so `samples[row * size + column]`. The centre of the grid is the
/// pupil's centre and the rim of the disc is the grid's edge.
#[derive(Debug, Clone, PartialEq)]
pub struct PupilFunction {
    /// Samples across the pupil diameter; the grid is `size × size`.
    pub size: usize,
    /// The complex samples, `amplitude · exp(−2πi·OPD)` in waves.
    pub samples: Vec<Complex<f64>>,
    /// Number of transmitting samples (those with a non-zero amplitude).
    pub transmitting: usize,
    /// Refractive index of the image space, which sets the momentum of the
    /// image-space cone.
    pub n_image: f64,
    /// Direction-cosine difference between the two marginal rays of each pupil
    /// axis, `(x, y)`: the sagittal and tangential bandwidths, dimensionless.
    pub bandwidth: Vec2,
    /// The field the pupil was traced at.
    pub field: Field,
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
}

impl PupilFunction {
    /// Traces the pupil of `launcher`'s system at `field`.
    ///
    /// `size × size` rays are launched on Optiland's uniform grid over
    /// `[-1, 1]²` and masked to the disc; each sample's amplitude is the
    /// vignetting mask and its phase the traced OPD. The bandwidth comes from
    /// the four rim rays of the same field.
    ///
    /// # Errors
    /// The aiming, trace and OPD errors of
    /// [`Wavefront::compute_with`](super::Wavefront::compute_with), plus
    /// [`SeqError::Analysis`] when no sample reaches the image at all, or when
    /// the marginal rays leave the image-space index undefined.
    pub fn compute(launcher: &Launcher<'_>, field: Field, size: usize) -> Result<Self> {
        Self::compute_in(launcher, field, size, None)
    }

    /// [`Self::compute`] with the frequency scale along a curved image: the
    /// bandwidth is measured in the [`TangentPlane`] of the field. The samples are
    /// the same.
    ///
    /// # Errors
    /// As [`Self::compute`] and [`TangentPlane::at_field`].
    pub fn compute_on_surface(launcher: &Launcher<'_>, field: Field, size: usize) -> Result<Self> {
        let plane = TangentPlane::at_field(launcher, field)?;
        Self::compute_in(launcher, field, size, Some(&plane))
    }

    fn compute_in(launcher: &Launcher<'_>, field: Field, size: usize, plane: Option<&TangentPlane>) -> Result<Self> {
        if size < 2 {
            return Err(SeqError::Analysis(
                "a pupil function needs at least two samples across the diameter".into(),
            ));
        }
        let wavefront = super::Wavefront::compute_with(launcher, field, PupilPattern::rectangular(size, size))?;
        let mut samples = vec![Complex::new(0.0, 0.0); size * size];
        let mut transmitting = 0;
        for sample in &wavefront.samples {
            if !sample.pupil.is_inside() {
                continue;
            }
            let Some(opd) = sample.opd_waves else { continue };
            if !opd.is_finite() {
                continue;
            }
            let column = grid_index(sample.pupil.px, size);
            let row = grid_index(sample.pupil.py, size);
            let phase = -TAU * opd;
            samples[row * size + column] = Complex::new(phase.cos(), phase.sin());
            transmitting += 1;
        }
        if transmitting == 0 {
            return Err(SeqError::Analysis(
                "no pupil sample reaches the image, so there is no pupil function".into(),
            ));
        }
        let bandwidth = image_bandwidth(launcher, field, plane)?;
        Ok(Self {
            size,
            samples,
            transmitting,
            n_image: image_index(launcher)?,
            bandwidth,
            field,
            wavelength_nm: launcher.wavelength_nm(),
        })
    }

    /// The unaberrated reference pupil: unit amplitude on the disc, zero phase.
    ///
    /// Its image-space cone has a unit numerical aperture (`bandwidth = 2`,
    /// `n_image = 1`) at 587.5618 nm, so its diffraction cutoff is
    /// `2 / λ ≈ 3404` cycles/mm. An ideal pupil is the reference a real one is
    /// compared with: its Strehl ratio is exactly one and its MTF is the
    /// diffraction-limited curve [`diffraction_limited_mtf`](super::diffraction_limited_mtf).
    #[must_use]
    pub fn ideal(size: usize) -> Self {
        let grid = size.max(2);
        let mut samples = vec![Complex::new(0.0, 0.0); grid * grid];
        let mut transmitting = 0;
        for row in 0..grid {
            for column in 0..grid {
                let point = grid_pupil(column, row, grid);
                if point.is_inside() {
                    samples[row * grid + column] = Complex::new(1.0, 0.0);
                    transmitting += 1;
                }
            }
        }
        Self {
            size: grid,
            samples,
            transmitting,
            n_image: 1.0,
            bandwidth: Vec2::new(2.0, 2.0),
            field: Field::on_axis(),
            wavelength_nm: REFERENCE_NM,
        }
    }

    /// The sample at `column`, `row`, or zero outside the grid.
    #[must_use]
    pub fn at(&self, column: usize, row: usize) -> Complex<f64> {
        if column >= self.size || row >= self.size {
            return Complex::new(0.0, 0.0);
        }
        self.samples.get(row * self.size + column).copied().unwrap_or_default()
    }

    /// The normalized pupil coordinate of a grid sample, `(x, y)`.
    #[must_use]
    pub fn pupil_at(&self, column: usize, row: usize) -> Pupil {
        grid_pupil(column, row, self.size)
    }

    /// Whether the sample at `column`, `row` transmits light.
    #[must_use]
    pub fn is_transmitting(&self, column: usize, row: usize) -> bool {
        self.at(column, row).norm_sqr() > 0.0
    }

    /// The image-space refractive index and wavelength as a momentum, `n/λ` in
    /// cycles per millimetre per unit direction cosine.
    #[must_use]
    pub fn momentum_per_cosine(&self) -> f64 {
        self.n_image / (self.wavelength_nm * 1e-6)
    }

    /// The frequency step of one pupil lag, in cycles/mm, `(sagittal, tangential)`.
    ///
    /// Zero for a degenerate one-sample pupil, which cannot be built here.
    #[must_use]
    pub fn frequency_step_cpmm(&self) -> Vec2 {
        let steps = (self.size.saturating_sub(1)).max(1) as f64;
        self.bandwidth * (self.momentum_per_cosine() / steps)
    }

    /// The diffraction cutoff `n·bandwidth / λ` in cycles/mm, `(sagittal, tangential)`.
    ///
    /// This is the frequency of the pupil's last lag: no interference of two
    /// pupil points can produce a higher one.
    #[must_use]
    pub fn cutoff_cpmm(&self) -> Vec2 {
        self.bandwidth * self.momentum_per_cosine()
    }
}

/// A sampled complex field in a common transverse Jones basis.
///
/// The grid and frequency calibration follow [`PupilFunction`]. Each sample
/// includes its propagation phase and amplitude for one launch polarization.
/// A zero vector represents an obscured or vignetted sample.
#[derive(Debug, Clone, PartialEq)]
pub struct JonesPupil {
    components: [PupilFunction; 2],
}

impl JonesPupil {
    /// Builds a Jones pupil from row-major samples with the column along pupil x.
    ///
    /// `bandwidth` gives the image-space direction-cosine span along each axis.
    /// Both field components must be in the same basis at every sample.
    ///
    /// # Errors
    /// Returns [`SeqError::Analysis`] if the grid is smaller than 2 × 2, the
    /// number of samples differs from the grid area, a sample is non-finite,
    /// the pupil is dark, or the wavelength or calibration is invalid.
    pub fn new(
        size: usize,
        samples: &[JonesVector],
        field: Field,
        wavelength_nm: f64,
        n_image: f64,
        bandwidth: Vec2,
    ) -> Result<Self> {
        if size < 2 || size.checked_mul(size) != Some(samples.len()) {
            return Err(SeqError::Analysis("Jones pupil samples must fill a square grid".into()));
        }
        if ![wavelength_nm, n_image, bandwidth.x, bandwidth.y]
            .into_iter()
            .all(|value| value.is_finite() && value > 0.0)
        {
            return Err(SeqError::Analysis(
                "Jones pupil calibration must be finite and positive".into(),
            ));
        }
        let mut transmitting = 0;
        let mut x = Vec::with_capacity(samples.len());
        let mut y = Vec::with_capacity(samples.len());
        for sample in samples {
            let intensity = sample.intensity();
            if !intensity.is_finite() {
                return Err(SeqError::Analysis("Jones pupil sample intensity must be finite".into()));
            }
            transmitting += usize::from(intensity > 0.0);
            x.push(sample.ex);
            y.push(sample.ey);
        }
        if transmitting == 0 {
            return Err(SeqError::Analysis("Jones pupil has no transmitting samples".into()));
        }
        // Both components use the same transmitting mask for the PSF's
        // unit-amplitude reference peak.
        let component = |samples| PupilFunction {
            size,
            samples,
            transmitting,
            n_image,
            bandwidth,
            field,
            wavelength_nm,
        };
        Ok(Self {
            components: [component(x), component(y)],
        })
    }

    pub(super) fn components(&self) -> [&PupilFunction; 2] {
        [&self.components[0], &self.components[1]]
    }
}

/// The geometric (spot-density) point spread function: where the traced rays
/// land, as a fraction of the rays per cell.
#[derive(Debug, Clone, PartialEq)]
pub struct GeometricPsf {
    /// The field the diagram was traced for.
    pub field: Field,
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// Cells along `x`; the grid is square, so also along `y`.
    pub cells: usize,
    /// The fraction of the binned rays in each cell, row-major; these sum to one.
    pub samples: Vec<f64>,
    /// Cell size in mm.
    pub spacing_mm: f64,
    /// The grid's centre in image-local mm.
    pub origin: Vec2,
    /// Number of rays binned (the unblocked samples inside the pupil disc).
    pub rays: usize,
}

impl GeometricPsf {
    /// Traces a spot diagram and bins it.
    ///
    /// # Errors
    /// The errors of [`SpotDiagram::compute`].
    pub fn compute(
        system: &crate::system::ResolvedSystem,
        field: Field,
        wavelength_nm: f64,
        cells: usize,
        pattern: PupilPattern,
        mode: crate::aiming::AimingMode,
    ) -> Result<Self> {
        let launcher = Launcher::new(system, wavelength_nm)?.with_mode(mode);
        Self::compute_with(&launcher, field, cells, pattern)
    }

    /// Traces a spot diagram with a prepared launcher and bins it.
    ///
    /// # Errors
    /// The errors of [`SpotDiagram::compute_with`].
    pub fn compute_with(launcher: &Launcher<'_>, field: Field, cells: usize, pattern: PupilPattern) -> Result<Self> {
        let spot = SpotDiagram::compute_with(launcher, field, pattern)?;
        Ok(Self::from_spot(&spot, cells))
    }

    /// Bins an existing spot diagram, without tracing anything.
    ///
    /// The grid is the square that contains every unblocked sample inside the
    /// pupil disc, centred on that bounding box, so a centred or decentred spot
    /// is measured in its own coordinates.
    #[must_use]
    pub fn from_spot(spot: &SpotDiagram, cells: usize) -> Self {
        let cells = cells.max(1);
        let points: Vec<Vec2> = spot
            .points
            .iter()
            .filter(|point| point.pupil.is_inside())
            .filter_map(|point| point.point)
            .collect();
        let mut samples = vec![0.0; cells * cells];
        let (mut low, mut high) = (Vec2::repeat(f64::INFINITY), Vec2::repeat(f64::NEG_INFINITY));
        for point in &points {
            low = Vec2::new(low.x.min(point.x), low.y.min(point.y));
            high = Vec2::new(high.x.max(point.x), high.y.max(point.y));
        }
        let mut side = if points.is_empty() { 0.0 } else { (high - low).max() };
        if side <= 0.0 || side.is_nan() {
            // A single point, or a perfectly collapsed spot: a delta function
            // one cell wide, which needs a finite cell size to report.
            side = 1.0e-6;
        }
        let origin = if points.is_empty() {
            Vec2::zeros()
        } else {
            (low + high) * 0.5
        };
        let spacing_mm = side / cells as f64;
        let mut binned = 0;
        for point in &points {
            let column = cell_index(point.x, origin.x, spacing_mm, cells);
            let row = cell_index(point.y, origin.y, spacing_mm, cells);
            samples[row * cells + column] += 1.0;
            binned += 1;
        }
        if binned > 0 {
            let scale = 1.0 / binned as f64;
            for value in &mut samples {
                *value *= scale;
            }
        }
        Self {
            field: spot.field,
            wavelength_nm: spot.wavelength_nm,
            cells,
            samples,
            spacing_mm,
            origin,
            rays: binned,
        }
    }

    /// The value of a cell, or zero outside the grid.
    #[must_use]
    pub fn at(&self, column: usize, row: usize) -> f64 {
        if column >= self.cells || row >= self.cells {
            return 0.0;
        }
        self.samples.get(row * self.cells + column).copied().unwrap_or(0.0)
    }

    /// The fraction of the rays in the fullest cell.
    #[must_use]
    pub fn peak(&self) -> f64 {
        self.samples.iter().copied().fold(0.0, f64::max)
    }

    /// The same grid as a density in rays per mm² (the fractions divided by the
    /// cell area).
    #[must_use]
    pub fn density_per_mm2(&self) -> Vec<f64> {
        let area = self.spacing_mm * self.spacing_mm;
        self.samples.iter().map(|value| value / area).collect()
    }
}

/// The diffraction point spread function: the squared modulus of the Fourier
/// transform of the complex pupil, zero-padded, with the peak at the grid's
/// centre.
#[derive(Debug, Clone, PartialEq)]
pub struct DiffractionPsf {
    /// The field the pupil was traced at.
    pub field: Field,
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// Pupil samples across the diameter.
    pub pupil_size: usize,
    /// The FFT grid, which is the zero-padded pupil.
    pub grid_size: usize,
    /// Intensities, row-major `grid_size × grid_size`, centred so that the
    /// zero-frequency sample is at `(grid_size / 2, grid_size / 2)`. Normalised
    /// so that an unaberrated pupil with the same mask peaks at exactly one.
    pub samples: Vec<f64>,
    /// Pixel spacing in mm, `(x, y)`.
    pub spacing_mm: Vec2,
    /// Strehl ratio: the peak intensity, which the normalisation makes the ratio
    /// to the diffraction-limited peak of the same pupil mask.
    pub strehl: f64,
}

impl DiffractionPsf {
    /// Traces the pupil and transforms it.
    ///
    /// # Errors
    /// As [`PupilFunction::compute`], plus [`SeqError::Analysis`] from
    /// [`DiffractionPsf::from_pupil`] for a grid that is not a power of two or
    /// is smaller than the pupil.
    pub fn compute(launcher: &Launcher<'_>, field: Field, pupil_size: usize, grid_size: usize) -> Result<Self> {
        let pupil = PupilFunction::compute(launcher, field, pupil_size)?;
        Self::from_pupil(&pupil, grid_size)
    }

    /// Transforms an existing pupil function.
    ///
    /// The pupil is zero-padded to `grid_size × grid_size` around its centre —
    /// padding interpolates the PSF rather than sharpening it — and transformed
    /// with an in-crate radix-2 FFT, so `grid_size` must be a power of two.
    ///
    /// # Errors
    /// [`SeqError::Analysis`] when `grid_size` is not a power of two or is
    /// smaller than the pupil.
    pub fn from_pupil(pupil: &PupilFunction, grid_size: usize) -> Result<Self> {
        if !grid_size.is_power_of_two() {
            return Err(SeqError::Analysis(format!(
                "the PSF grid size must be a power of two, got {grid_size}"
            )));
        }
        if grid_size < pupil.size {
            return Err(SeqError::Analysis(format!(
                "the PSF grid ({grid_size}) must be at least the pupil sampling ({})",
                pupil.size
            )));
        }
        let mut buffer = vec![Complex::new(0.0, 0.0); grid_size * grid_size];
        let offset = (grid_size - pupil.size) / 2;
        for row in 0..pupil.size {
            let target = (row + offset) * grid_size + offset;
            let source = row * pupil.size;
            buffer[target..target + pupil.size].copy_from_slice(&pupil.samples[source..source + pupil.size]);
        }
        fft_2d(&mut buffer, grid_size);
        // |u|², shifted so that the zero frequency sits at grid_size / 2, and
        // divided by the peak an unaberrated pupil of the same mask would have.
        let ideal_peak = (pupil.transmitting as f64) * (pupil.transmitting as f64);
        let scale = 1.0 / ideal_peak;
        let centre = grid_size / 2;
        let mut samples = vec![0.0; grid_size * grid_size];
        let mut strehl: f64 = 0.0;
        for row in 0..grid_size {
            let shifted_row = (row + centre) % grid_size;
            for column in 0..grid_size {
                let value = buffer[row * grid_size + column].norm_sqr() * scale;
                let shifted_column = (column + centre) % grid_size;
                samples[shifted_row * grid_size + shifted_column] = value;
                strehl = strehl.max(value);
            }
        }
        let denominator = pupil.momentum_per_cosine();
        let steps = (pupil.size.saturating_sub(1)).max(1) as f64;
        let spacing_mm = Vec2::new(
            steps / (grid_size as f64 * denominator * pupil.bandwidth.x.max(f64::MIN_POSITIVE)),
            steps / (grid_size as f64 * denominator * pupil.bandwidth.y.max(f64::MIN_POSITIVE)),
        );
        Ok(Self {
            field: pupil.field,
            wavelength_nm: pupil.wavelength_nm,
            pupil_size: pupil.size,
            grid_size,
            samples,
            spacing_mm,
            strehl,
        })
    }

    /// Transforms a Jones pupil and adds the intensities of its orthogonal
    /// components using the shared unit-amplitude pupil mask as the reference.
    ///
    /// # Errors
    /// As [`Self::from_pupil`].
    pub fn from_jones_pupil(pupil: &JonesPupil, grid_size: usize) -> Result<Self> {
        let [x, y] = pupil.components();
        let mut psf = Self::from_pupil(x, grid_size)?;
        let other = Self::from_pupil(y, grid_size)?;
        psf.strehl = 0.0;
        for (sample, other_sample) in psf.samples.iter_mut().zip(other.samples) {
            *sample += other_sample;
            psf.strehl = psf.strehl.max(*sample);
        }
        Ok(psf)
    }

    /// The intensity at a pixel, or zero outside the grid.
    #[must_use]
    pub fn at(&self, column: usize, row: usize) -> f64 {
        if column >= self.grid_size || row >= self.grid_size {
            return 0.0;
        }
        self.samples.get(row * self.grid_size + column).copied().unwrap_or(0.0)
    }

    /// The brightest pixel, `(column, row)`.
    #[must_use]
    pub fn peak_index(&self) -> (usize, usize) {
        let mut best = (0usize, 0usize, f64::NEG_INFINITY);
        for row in 0..self.grid_size {
            for column in 0..self.grid_size {
                let value = self.at(column, row);
                if value > best.2 {
                    best = (column, row, value);
                }
            }
        }
        (best.0, best.1)
    }

    /// The total intensity over the grid: `grid_size² / transmitting` by
    /// Parseval, which is a check on the transform rather than a physically
    /// scaled number (the intensities are divided by the ideal peak).
    #[must_use]
    pub fn total(&self) -> f64 {
        self.samples.iter().sum()
    }
}

/// The normalized pupil coordinate of a grid sample: `linspace(-1, 1, size)`
/// along both axes, which is Optiland's grid.
fn grid_pupil(column: usize, row: usize, size: usize) -> Pupil {
    let step = |index: usize| {
        if size <= 1 {
            0.0
        } else {
            -1.0 + 2.0 * index as f64 / (size - 1) as f64
        }
    };
    Pupil::new(step(column), step(row))
}

/// The grid sample nearest a normalized pupil coordinate.
fn grid_index(coordinate: f64, size: usize) -> usize {
    if size <= 1 {
        return 0;
    }
    let raw = (coordinate + 1.0) * 0.5 * (size - 1) as f64;
    (raw.round().max(0.0) as usize).min(size - 1)
}

/// The cell nearest a point of the geometric PSF's grid.
fn cell_index(coordinate: f64, origin: f64, spacing: f64, cells: usize) -> usize {
    let raw = (coordinate - origin) / spacing + 0.5 * (cells as f64 - 1.0);
    (raw.round().max(0.0) as usize).min(cells - 1)
}

/// The image-space index of the launcher's system at the trace wavelength.
pub(super) fn image_index(launcher: &Launcher<'_>) -> Result<f64> {
    let system = launcher.system();
    let index = system
        .image_index()
        .ok_or(SeqError::NoSurfaces)
        .and_then(|image| system.index_after(image, launcher.wavelength_nm()))?;
    if index.is_finite() && index > 0.0 {
        Ok(index)
    } else {
        Err(SeqError::Analysis(format!(
            "the image-space index is {index}, so the pupil has no momentum"
        )))
    }
}

/// The direction-cosine difference between the two marginal rays of each pupil
/// axis, measured by tracing them.
///
/// This is Optiland's `_get_mtf_frequency_steps`: the difference of the two
/// rim rays' direction cosines, projected onto the image's vertex plane, or onto
/// `plane`. A marginal ray that does not reach the image falls back to the
/// paraxial marginal slope of the same field, which is the same quantity to
/// first order; in a tangent plane it is foreshortened by the chief ray's tilt.
///
/// # Errors
/// The launch errors of [`Launcher::trace`], and [`SeqError::Analysis`] when
/// the fallback in a tangent plane has no chief ray.
pub(super) fn image_bandwidth(launcher: &Launcher<'_>, field: Field, plane: Option<&TangentPlane>) -> Result<Vec2> {
    let system = launcher.system();
    let normal = system
        .image()
        .map(|image| image.frame().axis())
        .filter(|axis| axis.norm() > 0.0)
        .unwrap_or_else(Vec3::z);
    let normal = normal / normal.norm();
    let frame = system.image().map(crate::system::ResolvedSurface::frame);
    let normal = match (plane, frame) {
        (Some(plane), Some(frame)) => frame.to_global_direction(plane.axes.z),
        _ => normal,
    };
    let mut bandwidth = Vec2::zeros();
    let traces = launcher.trace_pupils(field, &MARGINAL)?;
    for (axis, pair) in traces.as_chunks::<2>().0.iter().enumerate() {
        let value = match (pair[0].image.map(|r| r.direction), pair[1].image.map(|r| r.direction)) {
            (Some(first), Some(second)) => {
                let difference = second - first;
                let projected = difference - normal * difference.dot(&normal);
                projected.norm()
            }
            _ => {
                let span = 2.0 * paraxial_slope(launcher);
                match (plane, frame) {
                    (Some(plane), Some(frame)) => {
                        let along = if axis == 0 { plane.axes.x } else { plane.axes.y };
                        span * foreshortening(launcher, field, &frame.to_global_direction(along), &normal)?
                    }
                    _ => span,
                }
            }
        };
        bandwidth[axis] = value;
    }
    Ok(bandwidth)
}

/// How much of a small change of the chief ray's direction, towards `along`, lies in
/// the plane with `normal`.
fn foreshortening(launcher: &Launcher<'_>, field: Field, along: &Vec3, normal: &Vec3) -> Result<f64> {
    let chief = launcher
        .trace_pupils(field, &[Pupil::on_axis()])?
        .first()
        .and_then(|result| result.image)
        .ok_or_else(|| SeqError::Analysis("too few rays of the field reach the image to find its bandwidth".into()))?
        .direction;
    let turn = along - chief * along.dot(&chief);
    let turn = turn / turn.norm();
    Ok((turn - normal * turn.dot(normal)).norm())
}

/// The image-space marginal slope of the paraxial model, `|u|`.
fn paraxial_slope(launcher: &Launcher<'_>) -> f64 {
    launcher
        .paraxial()
        .marginal_states()
        .last()
        .map_or(0.0, |state| state.1.abs())
}

/// An in-place forward radix-2 complex FFT, `Σ_k u_k·exp(−2πi·km/n)`.
///
/// `buffer`'s length must be a power of two; the transform is in place and the
/// output is *not* shifted, so index zero is the zero frequency.
fn fft_1d(buffer: &mut [Complex<f64>]) {
    let n = buffer.len();
    if n < 2 {
        return;
    }
    // Bit-reversal permutation.
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j |= bit;
        if i < j {
            buffer.swap(i, j);
        }
    }
    // Butterflies, one twiddle per stage and a complex recurrence inside it.
    let mut span = 2usize;
    while span <= n {
        let half = span / 2;
        let (sin, cos) = (-TAU / span as f64).sin_cos();
        let twiddle = Complex::new(cos, sin);
        let mut start = 0usize;
        while start < n {
            let mut factor = Complex::new(1.0, 0.0);
            for k in 0..half {
                let left = buffer[start + k];
                let right = buffer[start + k + half] * factor;
                buffer[start + k] = left + right;
                buffer[start + k + half] = left - right;
                factor *= twiddle;
            }
            start += span;
        }
        span <<= 1;
    }
}

/// A forward two-dimensional FFT of a square, row-major buffer: every row, then
/// every column.
///
/// The input is a pupil zero-padded into a larger grid, so most lines are exactly
/// zero and transform to zero: they are skipped, which is the difference between
/// transforming the pupil and transforming its padding. At a `64`-sample pupil in
/// a `256`-sample grid that is `128` one-dimensional transforms instead of `512`.
fn fft_2d(buffer: &mut [Complex<f64>], size: usize) {
    let is_zero = |line: &[Complex<f64>]| line.iter().all(|value| *value == Complex::new(0.0, 0.0));
    for row in 0..size {
        let line = &mut buffer[row * size..(row + 1) * size];
        if !is_zero(line) {
            fft_1d(line);
        }
    }
    let mut column = vec![Complex::new(0.0, 0.0); size];
    for index in 0..size {
        if (0..size).all(|row| buffer[row * size + index] == Complex::new(0.0, 0.0)) {
            continue;
        }
        for (row, value) in column.iter_mut().enumerate() {
            *value = buffer[row * size + index];
        }
        fft_1d(&mut column);
        for (row, value) in column.iter().enumerate() {
            buffer[row * size + index] = *value;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_fft_of_a_delta_function_is_flat() {
        let mut buffer = vec![Complex::new(0.0, 0.0); 16];
        buffer[0] = Complex::new(1.0, 0.0);
        fft_1d(&mut buffer);
        for value in &buffer {
            assert!((*value - Complex::new(1.0, 0.0)).norm() < 1e-12, "{value:?}");
        }
    }

    #[test]
    fn the_fft_of_a_constant_is_a_single_spike() {
        let mut buffer = vec![Complex::new(1.0, 0.0); 8];
        fft_1d(&mut buffer);
        assert!((buffer[0] - Complex::new(8.0, 0.0)).norm() < 1e-12);
        for value in &buffer[1..] {
            assert!(value.norm() < 1e-12, "{value:?}");
        }
    }

    #[test]
    fn the_two_dimensional_fft_transforms_rows_then_columns() {
        // A separable input: a constant along x on row 0, zero elsewhere, so the
        // transform is `size` on the zero-x-frequency column and zero elsewhere.
        let size = 8;
        let mut buffer = vec![Complex::new(0.0, 0.0); size * size];
        for value in buffer.iter_mut().take(size) {
            *value = Complex::new(1.0, 0.0);
        }
        fft_2d(&mut buffer, size);
        for row in 0..size {
            for column in 0..size {
                let want = if column == 0 { size as f64 } else { 0.0 };
                assert!((buffer[row * size + column] - Complex::new(want, 0.0)).norm() < 1e-12);
            }
        }
    }

    #[test]
    fn an_ideal_pupil_is_a_disc_of_unit_amplitude() {
        let pupil = PupilFunction::ideal(64);
        assert_eq!(pupil.transmitting, disc_count(64));
        assert!(!pupil.is_transmitting(0, 0), "the corner is outside the disc");
        assert!(pupil.is_transmitting(32, 32), "the centre transmits");
        let cutoff = pupil.cutoff_cpmm();
        assert!((cutoff.x - 2.0 / (REFERENCE_NM * 1e-6)).abs() < 1e-9);
    }

    #[test]
    fn the_grid_runs_from_minus_one_to_one_and_nothing_past_its_edge() {
        let pupil = PupilFunction::ideal(8);
        let corner = pupil.pupil_at(0, 0);
        assert!((corner.px + 1.0).abs() < 1e-15 && (corner.py + 1.0).abs() < 1e-15);
        let far = pupil.pupil_at(7, 7);
        assert!((far.px - 1.0).abs() < 1e-15 && (far.py - 1.0).abs() < 1e-15);
        let middle = pupil.pupil_at(4, 0);
        // `-1 + 2·4/7`: an even grid puts no sample on the axis, so the PSF of an
        // even-sized pupil peaked between pixels and zero padding is what shows it.
        assert!((middle.px - 1.0 / 7.0).abs() < 1e-15, "{}", middle.px);
        assert!(
            (pupil.at(8, 0) - Complex::new(0.0, 0.0)).norm() < 1e-15,
            "past the edge"
        );
        assert!((pupil.at(0, 8) - Complex::new(0.0, 0.0)).norm() < 1e-15);
    }

    fn disc_count(size: usize) -> usize {
        let mut count = 0;
        for row in 0..size {
            for column in 0..size {
                if super::grid_pupil(column, row, size).is_inside() {
                    count += 1;
                }
            }
        }
        count
    }
}
