//! Eyebox maps: where the delivered light lands, and how even it is.
//!
//! An eye is a small aperture somewhere in front of the plate, and the two
//! numbers an AR waveguide is judged on are the fraction of the source flux
//! that reaches it (*efficiency*, `Φ_eye / Φ_in`) and how flat that flux is
//! across its area (*uniformity*, `min/max` and the nine-point ratio), per
//! field angle and per wavelength (MANIFEST §5.5). Neither collected source
//! has that: `nonseq/detector.rs` is a flat irradiance grid and Optiland's
//! detectors are sequential.
//!
//! [`Eyebox`] is the accumulator. It takes a detector surface of the
//! [`Scene`] — a plane in a [`Frame`], whose local (x, y)
//! *is* the eyebox coordinate — and bins the delivered energy by field,
//! wavelength and (x, y) cell. The map is radiometric because the source
//! weights are ([`SourceGrid`]), and the metrics are ratios of those weights,
//! so the answer does not depend on the flux scale.
//!
//! The detector may be curved. A cell is then a cell of the projection along the
//! detector's axis, and holds the power that lands on the surface in it. Two
//! things follow. Equal cells cover unequal surface areas, so the uniformity
//! metrics and the irradiance maps are per *projected* area; divide a map by
//! [`sensor_cell_areas_mm2`](crate::sensor_cell_areas_mm2) for the irradiance on
//! the surface. And [`Eyebox::stokes_map`] still describes the arriving light in
//! the axes of the detector's vertex; what a curved sensor reads is the business
//! of [`SensorMap`](crate::SensorMap).
//!
//! By default a hit lands in the one cell that contains it. At low ray counts
//! that under-samples the map — a cell either holds a whole ray or nothing —
//! so [`SubBin::CloudInCell`] can spread each hit over the up-to-four cells
//! whose corners surround it, with bilinear weights by its position in its
//! cell. The total weight is unchanged either way; only its distribution is
//! smoother.
//!
//! The algorithm follows the beam-tracing model of
//! *Optimizing the uniformity and efficiency of AR waveguide displays with an
//! open-source beam tracing method*, Opt. Express, doi 10.1364/OE.570463
//! (cited, no code taken), which optimises exactly these two quantities over
//! an eyebox sweep.
//!
//! Cloud-in-cell deposition is the standard particle-mesh assignment of the
//! same name (Birdsall & Fuss, *Plasma Physics via Computer Simulation*,
//! §8-3): linear weight to the nearest two cells per axis, which conserves the
//! deposited quantity exactly and damps the grid noise of a sparse set of
//! hits.

use rayon::prelude::*;
pub use taffeta_core::irradiance::SubBin;
use taffeta_core::irradiance::{
    BatchIrradianceAccumulator, BatchIrradianceEstimate, DifferentialEstimator, DifferentialHit, Estimator,
    IrradianceMap, MapGrid, SheetHit, TubeMesh, deposit_with,
};
use taffeta_core::polarization::{Stokes, sp_basis_of_unit};
use taffeta_core::{Frame, Vec2, Vec3};

use crate::error::{Error, Result, positive};
use crate::scene::{Rehit, Scene};
use crate::source::SourceGrid;
use crate::trace::{DetectorHit, PolarizedTraceResult, TraceResult};

/// Read detector x/y in the ray's transverse plane, using the inverse of
/// the shortest rotation from the ray to detector +z.
pub(crate) fn detector_axes(frame: &Frame, direction: Vec3) -> (Vec3, Vec3) {
    let k = frame.to_local_direction(direction).normalize();
    let cos = k.z;
    let sin_squared = k.x * k.x + k.y * k.y;
    let (x, y) = if sin_squared <= (8.0 * f64::EPSILON).powi(2) {
        // For incidence along -z use the half-turn about detector x.
        (Vec3::x(), Vec3::y() * cos)
    } else {
        // The inverse shortest rotation's xy block is I - vv^T/(1 + cos),
        // with v = (kx, ky). Use the equivalent (1 - cos)/sin² near -z.
        let scale = if cos >= 0.0 {
            1.0 / (1.0 + cos)
        } else {
            (1.0 - cos) / sin_squared
        };
        let xy = -k.x * k.y * scale;
        (
            Vec3::new(1.0 - k.x * k.x * scale, xy, -k.x),
            Vec3::new(xy, 1.0 - k.y * k.y * scale, -k.y),
        )
    };
    (frame.to_global_direction(x), frame.to_global_direction(y))
}

/// A hit direction as its exact bit patterns.
fn direction_bits(direction: &Vec3) -> [u64; 3] {
    [direction.x.to_bits(), direction.y.to_bits(), direction.z.to_bits()]
}

/// The map from incidence-basis to detector-frame Stokes for one direction.
///
/// It is linear and leaves `s0` alone, so it can be applied to a sum of
/// Stokes vectors that share the direction.
#[derive(Clone, Copy, Default)]
struct StokesRotation {
    /// `cos(2ψ)` between the transported incident `ŝ` and detector x.
    cos_2psi: f64,
    /// `sin(2ψ)` between the transported incident `ŝ` and detector x.
    sin_2psi: f64,
    /// Orientation of the transported incident `(ŝ, p̂)` against detector
    /// `(x, y)`: `+1` if right-handed, `-1` if handedness is flipped.
    handedness: f64,
}

impl StokesRotation {
    #[inline]
    fn apply(&self, incident: &Stokes) -> Stokes {
        let Self {
            cos_2psi,
            sin_2psi,
            handedness,
        } = *self;
        if cos_2psi == 1.0 && sin_2psi == 0.0 {
            if handedness > 0.0 {
                return *incident;
            }
            return Stokes {
                s0: incident.s0,
                s1: incident.s1,
                s2: -incident.s2,
                s3: -incident.s3,
            };
        }
        Stokes {
            s0: incident.s0,
            s1: cos_2psi * incident.s1 - handedness * sin_2psi * incident.s2,
            s2: sin_2psi * incident.s1 + handedness * cos_2psi * incident.s2,
            s3: handedness * incident.s3,
        }
    }
}

#[derive(Clone, Copy, Default)]
struct StokesCacheEntry {
    direction: [u64; 3],
    /// Detector x in the ray's transverse plane; retained alongside the
    /// rotation coefficients it defines.
    #[allow(dead_code)]
    x: Vec3,
    /// Detector y in the ray's transverse plane.
    #[allow(dead_code)]
    y: Vec3,
    rotation: StokesRotation,
    occupied: bool,
}

#[derive(Default)]
struct DetectorAxesCache {
    slots: [StokesCacheEntry; 16],
}

impl DetectorAxesCache {
    /// The rotation for a unit `direction` whose bit patterns are `bits`.
    fn rotation(&mut self, frame: &Frame, direction: Vec3, bits: [u64; 3]) -> StokesRotation {
        let hash = bits[0].wrapping_mul(0x9e37_79b9_7f4a_7c15)
            ^ bits[1].wrapping_mul(0xbf58_476d_1ce4_e5b9)
            ^ bits[2].wrapping_mul(0x94d0_49bb_1331_11eb);
        let slot_idx = ((hash >> 56) as usize) & 15;
        let slot = &mut self.slots[slot_idx];
        if !(slot.occupied && slot.direction == bits) {
            let (x, y) = detector_axes(frame, direction);
            // The tracer evaluates `DetectorHit::stokes` in the incidence pair
            // `sp_basis_of_unit(direction, normal)` of the flat detector.
            let (s_hat, p_hat) = sp_basis_of_unit(&direction, &frame.axis());
            let sx = s_hat.dot(&x);
            let sy = s_hat.dot(&y);
            let px = p_hat.dot(&x);
            let py = p_hat.dot(&y);
            *slot = StokesCacheEntry {
                direction: bits,
                x,
                y,
                rotation: StokesRotation {
                    cos_2psi: sx * sx - sy * sy,
                    sin_2psi: 2.0 * sx * sy,
                    handedness: if sx * py - sy * px < 0.0 { -1.0 } else { 1.0 },
                },
                occupied: true,
            };
        }
        slot.rotation
    }

    /// The detector-frame Stokes vector of one hit.
    fn stokes(&mut self, frame: &Frame, hit: &DetectorHit) -> Option<Stokes> {
        let incident = hit.stokes?;
        let rotation = self.rotation(frame, hit.direction, direction_bits(&hit.direction));
        Some(rotation.apply(&incident))
    }
}

/// Rotates an incidence-basis sum into the detector frame and adds it to its
/// cell, whose `s0` the sum already carries.
#[inline]
fn close_stokes_sum(cell: &mut Stokes, rotation: &StokesRotation, sum: &Stokes) {
    let rotated = rotation.apply(sum);
    cell.s0 = rotated.s0;
    cell.s1 += rotated.s1;
    cell.s2 += rotated.s2;
    cell.s3 += rotated.s3;
}

/// The detector-frame Stokes vector of one hit, from its field.
///
/// [`DetectorAxesCache`] gives the same numbers on a flat detector, where one
/// normal serves every hit. On a curved one `DetectorHit::stokes` is written in
/// the incidence pair of the *local* normal, so the field is read directly.
fn stokes_by_field_projection(frame: &Frame, hit: &DetectorHit) -> Option<Stokes> {
    let field = hit.field.as_ref()?;
    let power = hit.stokes?.s0;
    let (x, y) = detector_axes(frame, hit.direction);
    let mut stokes = Stokes::from_field(field, &x, &y);
    if stokes.s0 > 0.0 {
        let scale = power / stokes.s0;
        stokes.s1 *= scale;
        stokes.s2 *= scale;
        stokes.s3 *= scale;
    }
    stokes.s0 = power;
    Some(stokes)
}

/// The fractional positions of the nine points of the ISO/ANSI uniformity
/// ratio, i.e. 10 %, 50 % and 90 % of each axis.
const NINE_POINT: [f64; 3] = [0.1, 0.5, 0.9];

/// The share of a map a bin must carry to be reported by [`MapError`] and
/// [`MapSpread`]: 1 %.
///
/// A bin holding a part in 10^4 of the map is a handful of rare deposits, and an
/// error measured on it measures the handful rather than the map. The threshold
/// is the one the report's §17 tables use, and it is applied to the *reference*
/// of an error and to the *mean* of a spread.
pub const REPORT_THRESHOLD: f64 = 0.01;

/// The error of one eyebox map against another.
///
/// The error of a bin is relative to the reference's own energy, and the rows
/// are reduced over the bins holding at least [`REPORT_THRESHOLD`] of the
/// reference, so a dark corner neither hides nor manufactures an error.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct MapError {
    /// Energy-weighted RMS relative error over the reported bins.
    pub rms: f64,
    /// Worst relative error over the same bins.
    pub worst: f64,
    /// Bins the two were taken over.
    pub bins: usize,
}

impl MapError {
    /// The error of `map` against `reference`, over the bins holding at least
    /// [`REPORT_THRESHOLD`] of the reference's energy.
    ///
    /// The RMS weights each bin's squared relative error by the reference's
    /// energy in it and divides by the reference's total, so it is the
    /// fractional error of the whole map that the reported bins account for.
    #[must_use]
    pub fn of(map: &[f64], reference: &[f64]) -> Self {
        let total: f64 = reference.iter().sum();
        let threshold = REPORT_THRESHOLD * total;
        let mut worst: f64 = 0.0;
        let mut weighted = 0.0;
        let mut bins = 0;
        for (&value, &exact) in map.iter().zip(reference) {
            if total <= 0.0 || exact <= 0.0 || exact < threshold {
                continue;
            }
            let relative = (value - exact).abs() / exact;
            worst = worst.max(relative);
            weighted += exact * relative * relative;
            bins += 1;
        }
        Self {
            rms: if total > 0.0 { (weighted / total).sqrt() } else { 0.0 },
            worst,
            bins,
        }
    }
}

/// The spread of a set of eyebox maps, accumulated batch by batch: their mean,
/// and the estimated standard error of that mean.
///
/// This is what makes an error *knowable*: a roulette map carries no exact
/// answer to compare itself with, so the only honest statement about its error
/// is the one the batches make between themselves. The mean of `B` independent
/// batches has a variance `s²/B` per bin, with `s²` the sample variance over the
/// batches, and the RMS of the per-bin relative errors is the number
/// [`TargetError`](crate::trace::TargetError) can be held to.
///
/// The estimator is Welford's, so a long loop neither stores its batches nor
/// loses precision to a sum of squares.
///
/// Nothing here is a statement about the *bias* of a draw: a spread of zero
/// means every batch agreed, not that they are right. The bias is a property of
/// the sampler, and `tests/facet_array.rs` measures it against a converged
/// deterministic map.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct MapSpread {
    /// Batches accumulated.
    batches: usize,
    /// Their mean, bin by bin.
    mean: Vec<f64>,
    /// Their summed squared deviations from the mean, bin by bin.
    m2: Vec<f64>,
}

impl MapSpread {
    /// An accumulator for maps of `bins` bins.
    #[must_use]
    pub fn new(bins: usize) -> Self {
        Self {
            batches: 0,
            mean: vec![0.0; bins],
            m2: vec![0.0; bins],
        }
    }

    /// Folds one more batch in.
    ///
    /// # Errors
    /// [`Error::ShapeMismatch`] if `map` is not as long as the accumulator.
    pub fn push(&mut self, map: &[f64]) -> Result<()> {
        if map.len() != self.mean.len() {
            return Err(Error::ShapeMismatch(format!(
                "a map of {} bins against an accumulator of {}",
                map.len(),
                self.mean.len()
            )));
        }
        self.batches += 1;
        #[allow(clippy::cast_precision_loss)]
        let count = self.batches as f64;
        for (index, slot) in self.mean.iter_mut().enumerate() {
            let delta = map[index] - *slot;
            *slot += delta / count;
            self.m2[index] += delta * (map[index] - *slot);
        }
        Ok(())
    }

    /// Batches folded in.
    #[must_use]
    pub fn batches(&self) -> usize {
        self.batches
    }

    /// The mean map.
    #[must_use]
    pub fn mean(&self) -> &[f64] {
        &self.mean
    }

    /// The estimated standard error of the mean, per bin.
    ///
    /// Zero for every bin until two batches have been folded in: one batch has
    /// no spread to estimate, which is why
    /// [`TargetError::min_batches`](crate::trace::TargetError::min_batches) has a
    /// floor.
    #[must_use]
    pub fn standard_error(&self) -> Vec<f64> {
        (0..self.mean.len()).map(|index| self.error_at(index)).collect()
    }

    /// The estimated standard error of the mean relative to the bin's own mean,
    /// per bin; zero where the bin's mean is not positive.
    #[must_use]
    pub fn relative(&self) -> Vec<f64> {
        self.mean
            .iter()
            .enumerate()
            .map(
                |(index, mean)| {
                    if *mean > 0.0 { self.error_at(index) / mean } else { 0.0 }
                },
            )
            .collect()
    }

    /// Bins holding at least [`REPORT_THRESHOLD`] of the mean map, i.e. the ones
    /// [`MapSpread::rms`] is taken over.
    #[must_use]
    pub fn reported_bins(&self) -> usize {
        let total: f64 = self.mean.iter().sum();
        if total <= 0.0 {
            return 0;
        }
        let threshold = REPORT_THRESHOLD * total;
        self.mean
            .iter()
            .filter(|mean| **mean > 0.0 && **mean >= threshold)
            .count()
    }

    /// The estimated relative RMS error of the mean map, over the bins holding
    /// at least [`REPORT_THRESHOLD`] of it.
    ///
    /// [`f64::INFINITY`] when the estimate cannot be made — fewer than two
    /// batches, an empty map, or a map so flat that no bin holds 1 % of it
    /// (more than a hundred bins is enough) — so a caller comparing it with a
    /// target never reads "no information" as "met".
    #[must_use]
    pub fn rms(&self) -> f64 {
        if self.batches < 2 {
            return f64::INFINITY;
        }
        let total: f64 = self.mean.iter().sum();
        if total <= 0.0 {
            return f64::INFINITY;
        }
        let threshold = REPORT_THRESHOLD * total;
        let mut weighted = 0.0;
        let mut bins = 0;
        for (index, mean) in self.mean.iter().enumerate() {
            if *mean <= 0.0 || *mean < threshold {
                continue;
            }
            let relative = self.error_at(index) / mean;
            weighted += mean * relative * relative;
            bins += 1;
        }
        if bins == 0 {
            f64::INFINITY
        } else {
            (weighted / total).sqrt()
        }
    }

    /// The standard error of one bin, `sqrt(m2 / (B (B − 1)))`.
    fn error_at(&self, index: usize) -> f64 {
        if self.batches < 2 {
            return 0.0;
        }
        #[allow(clippy::cast_precision_loss)]
        let count = self.batches as f64;
        (self.m2.get(index).copied().unwrap_or(0.0) / (count * (count - 1.0))).sqrt()
    }
}

/// A flatness figure of merit over an eyebox map.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Uniformity {
    /// Smallest occupied bin.
    pub min: f64,
    /// Largest bin.
    pub max: f64,
    /// `min / max`, i.e. 1.0 for a perfectly flat map; 0 when empty.
    pub min_over_max: f64,
    /// `min / max` over the nine points at 10 %, 50 % and 90 % of each axis.
    pub nine_point: f64,
    /// Coefficient of variation (`std / mean`) over the occupied bins; 0 when
    /// empty or perfectly flat.
    pub cv: f64,
    /// Bins holding any energy.
    pub occupied: usize,
    /// Total bins in the map.
    pub bins: usize,
}

impl Uniformity {
    /// Computes the metrics of one map, laid out row-major with `bins_y` rows.
    ///
    /// `min` and `max` are taken over the *occupied* bins — a completely dark
    /// corner is not a brightness variation but a different failure, and
    /// [`Uniformity::occupied`] against [`Uniformity::bins`] reports it. The
    /// nine-point ratio does count a dark sample as zero, so a comb of lit
    /// teeth among dark gaps fails it.
    #[must_use]
    pub fn of(map: &[f64], bins_x: usize, bins_y: usize) -> Self {
        let occupied = map.iter().filter(|v| **v > 0.0).count();
        let max = map.iter().copied().fold(0.0_f64, f64::max);
        let min = map.iter().filter(|v| **v > 0.0).fold(f64::INFINITY, |a, b| a.min(*b));
        let min = if occupied == 0 { 0.0 } else { min };
        let min_over_max = if max > 0.0 { min / max } else { 0.0 };
        let mut nine = Vec::with_capacity(9);
        for fy in NINE_POINT {
            for fx in NINE_POINT {
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let ix = ((fx * (bins_x.saturating_sub(1)) as f64).round() as usize).min(bins_x.saturating_sub(1));
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let iy = ((fy * (bins_y.saturating_sub(1)) as f64).round() as usize).min(bins_y.saturating_sub(1));
                nine.push(map.get(iy * bins_x + ix).copied().unwrap_or(0.0));
            }
        }
        let nine_max = nine.iter().copied().fold(0.0_f64, f64::max);
        let nine_min = nine.iter().copied().fold(f64::INFINITY, f64::min);
        let nine_point = if nine_max > 0.0 { nine_min / nine_max } else { 0.0 };
        let cv = if occupied > 0 {
            #[allow(clippy::cast_precision_loss)]
            let n = occupied as f64;
            let mean = map.iter().filter(|v| **v > 0.0).sum::<f64>() / n;
            if mean > 0.0 {
                let var = map
                    .iter()
                    .filter(|v| **v > 0.0)
                    .map(|v| (v - mean).powi(2))
                    .sum::<f64>()
                    / n;
                var.sqrt() / mean
            } else {
                0.0
            }
        } else {
            0.0
        };
        Self {
            min,
            max,
            min_over_max,
            nine_point,
            cv,
            occupied,
            bins: map.len(),
        }
    }

    /// Computes uniformity directly from a reconstructed [`IrradianceMap`].
    ///
    /// For a deterministic [`RayTubes`](taffeta_core::irradiance::RayTubes)
    /// map there is no sampling noise, so no batches are needed.
    #[must_use]
    pub fn from_irradiance(map: &IrradianceMap) -> Self {
        Self::of(&map.values, map.grid.nx, map.grid.ny)
    }
}

/// Exact power collected by a circular eye pupil of `radius` (mm) centred at
/// `centre = (cx, cy)` (mm) in detector-local coordinates, integrated over an
/// [`IrradianceMap`].
///
/// Each grid cell contributes `values[iy * nx + ix] * area(cell ∩ disc)`,
/// using the exact closed-form circle–rectangle intersection area so there is
/// no stair-step aliasing as the pupil moves across cells.
#[must_use]
pub fn pupil_power_from_map(map: &IrradianceMap, centre: (f64, f64), radius: f64) -> f64 {
    let (cx, cy) = centre;
    if !(radius > 0.0 && radius.is_finite() && cx.is_finite() && cy.is_finite()) {
        return 0.0;
    }
    let grid = &map.grid;
    if grid.is_empty() || map.values.len() < grid.len() {
        return 0.0;
    }
    let dx = grid.dx();
    let dy = grid.dy();
    let inv_dx = 1.0 / dx;
    let inv_dy = 1.0 / dy;

    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let ix_start = (((cx - radius - grid.x_mm.0) * inv_dx).floor().max(0.0) as usize).min(grid.nx);
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let ix_end = (((cx + radius - grid.x_mm.0) * inv_dx).ceil().max(0.0) as usize).min(grid.nx);
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let iy_start = (((cy - radius - grid.y_mm.0) * inv_dy).floor().max(0.0) as usize).min(grid.ny);
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let iy_end = (((cy + radius - grid.y_mm.0) * inv_dy).ceil().max(0.0) as usize).min(grid.ny);

    let r2 = radius * radius;
    let cell_area = dx * dy;
    let mut total = 0.0_f64;

    for iy in iy_start..iy_end {
        #[allow(clippy::cast_precision_loss)]
        let y0 = grid.y_mm.0 + iy as f64 * dy;
        let y1 = y0 + dy;
        let row = iy * grid.nx;
        for ix in ix_start..ix_end {
            let val = map.values[row + ix];
            if val == 0.0 {
                continue;
            }
            #[allow(clippy::cast_precision_loss)]
            let x0 = grid.x_mm.0 + ix as f64 * dx;
            let x1 = x0 + dx;
            let overlap = rect_circle_overlap_area(x0 - cx, x1 - cx, y0 - cy, y1 - cy, radius, r2, cell_area);
            if overlap > 0.0 {
                total += val * overlap;
            }
        }
    }
    total
}

/// Evaluates [`pupil_power_from_map`] at every eye-pupil position in
/// `positions` in parallel using `rayon`, preserving input order.
#[must_use]
pub fn pupil_sweep_from_map(map: &IrradianceMap, positions: &[(f64, f64)], radius: f64) -> Vec<f64> {
    positions
        .par_iter()
        .map(|&pos| pupil_power_from_map(map, pos, radius))
        .collect()
}

/// Exact area of `[ax, bx] × [ay, by]` intersected with the origin-centred disc
/// of radius `r` (`r2 = r * r`).
#[inline]
fn rect_circle_overlap_area(ax: f64, bx: f64, ay: f64, by: f64, r: f64, r2: f64, full_area: f64) -> f64 {
    // Fast-path: nearest point outside or farthest corner inside.
    let near_x = 0.0_f64.clamp(ax, bx);
    let near_y = 0.0_f64.clamp(ay, by);
    if near_x * near_x + near_y * near_y >= r2 {
        return 0.0;
    }
    let far_x = ax.abs().max(bx.abs());
    let far_y = ay.abs().max(by.abs());
    if far_x * far_x + far_y * far_y <= r2 {
        return full_area;
    }

    // Split along x = 0 and y = 0 into up to 4 single-quadrant rectangles and
    // fold each into the first quadrant [x0, x1] × [y0, y1] (0 <= x0 < x1).
    let mut area = 0.0_f64;
    let x_parts = split_at_zero(ax, bx);
    let y_parts = split_at_zero(ay, by);
    for &(x0, x1) in &x_parts {
        if x1 <= x0 {
            continue;
        }
        for &(y0, y1) in &y_parts {
            if y1 <= y0 {
                continue;
            }
            area += first_quadrant_rect_circle_area(x0, x1, y0, y1, r, r2);
        }
    }
    area
}

/// Splits `[a, b]` at `0.0` into up to two non-negative intervals `(lo, hi)`
/// after reflection into `[0, ∞)`.
#[inline]
fn split_at_zero(a: f64, b: f64) -> [(f64, f64); 2] {
    if b <= 0.0 {
        [(-b, -a), (0.0, 0.0)]
    } else if a >= 0.0 {
        [(a, b), (0.0, 0.0)]
    } else {
        [(0.0, -a), (0.0, b)]
    }
}

/// Exact intersection area of `[x0, x1] × [y0, y1]` (with `0 <= x0 < x1` and
/// `0 <= y0 < y1`) with the origin-centred disc of radius `r`.
#[inline]
fn first_quadrant_rect_circle_area(x0: f64, x1: f64, y0: f64, y1: f64, r: f64, r2: f64) -> f64 {
    if x0 * x0 + y0 * y0 >= r2 {
        return 0.0;
    }
    if x1 * x1 + y1 * y1 <= r2 {
        return (x1 - x0) * (y1 - y0);
    }
    let x_top = if y1 < r {
        (r2 - y1 * y1).max(0.0).sqrt().clamp(x0, x1)
    } else {
        x0
    };
    let x_bot = if y0 < r {
        (r2 - y0 * y0).max(0.0).sqrt().clamp(x0, x1)
    } else {
        x0
    };
    let mut area = (x_top - x0) * (y1 - y0);
    if x_bot > x_top {
        area += circle_integral(x_bot, r, r2) - circle_integral(x_top, r, r2) - y0 * (x_bot - x_top);
    }
    area.max(0.0)
}

/// Antiderivative `∫ sqrt(r² - x²) dx = 0.5 * (x * sqrt(r² - x²) + r² * asin(x / r))`.
#[inline]
fn circle_integral(x: f64, r: f64, r2: f64) -> f64 {
    let s = (r2 - x * x).max(0.0).sqrt();
    let ratio = (x / r).clamp(-1.0, 1.0);
    0.5 * (x * s + r2 * ratio.asin())
}

/// Which uniformity metric a stopping rule or error-bar query selects.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UniformityMetric {
    /// `min / max` over occupied bins.
    MinOverMax,
    /// `min / max` over the nine ISO/ANSI sample points.
    NinePoint,
    /// Coefficient of variation (`std / mean`) over occupied bins.
    Cv,
}

/// Minimum number of independent batches recommended for jackknife uniformity
/// error bars and enforced by [`crate::Tracer::trace_to_target_sampled`] when
/// stopping on a [`UniformityMetric`].
pub const MIN_UNIFORMITY_BATCHES: usize = 8;

/// Pooled-map [`Uniformity`] together with leave-one-batch-out jackknife
/// standard errors over independent batches.
///
/// The figures in [`Self::value`] are computed on the **pooled (mean) map**
/// rather than averaged across noisy per-batch uniformity values, avoiding the
/// finite-sample Jensen bias of `min / max` and `std / mean`. Standard errors
/// come from the leave-one-batch-out jackknife ([`UniformitySpread`]): unlike
/// the delta method, the jackknife handles arbitrary bin-to-bin correlations
/// without requiring a full bin covariance matrix, and avoids the negative
/// per-batch bias of `min / max`.
///
/// # Method limits for `min / max` and `nine_point`
///
/// `min / max` and `nine_point` are extreme (order-statistic) functionals. The
/// delete-one jackknife is asymptotically exact for smooth statistics like `cv`
/// and remains well-calibrated for `min / max` when the minimum and maximum
/// bins are separated from their neighbours, but can lose accuracy or become
/// noisy when very few batches are used (`B < 8`) or when two bins are nearly
/// tied at the extreme so the argmin/argmax switches across leave-one-out
/// subsamples. Use at least [`MIN_UNIFORMITY_BATCHES`] (`8`) independent
/// batches before relying on uniformity error bars or stopping on a uniformity
/// target.
///
/// Empty bins do not count towards `min`. So when only one or two batches reach
/// a bin at all, leaving one out can empty it, the minimum jumps to another
/// bin, and the error bars of `min / max` and `cv` say nothing.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UniformityEstimate {
    /// Uniformity computed on the pooled mean map across all batches.
    pub value: Uniformity,
    /// Jackknife standard error of `value.min_over_max` (`0.0` until 2 batches).
    pub min_over_max_se: f64,
    /// Jackknife standard error of `value.nine_point` (`0.0` until 2 batches).
    pub nine_point_se: f64,
    /// Jackknife standard error of `value.cv` (`0.0` until 2 batches).
    pub cv_se: f64,
    /// Number of independent batches folded into this estimate.
    pub batches: usize,
}

impl UniformityEstimate {
    /// Pooled-map value of `metric`.
    #[must_use]
    pub fn metric_value(&self, metric: UniformityMetric) -> f64 {
        match metric {
            UniformityMetric::MinOverMax => self.value.min_over_max,
            UniformityMetric::NinePoint => self.value.nine_point,
            UniformityMetric::Cv => self.value.cv,
        }
    }

    /// Jackknife absolute standard error of `metric`, or [`f64::INFINITY`]
    /// when fewer than two batches have been folded in.
    #[must_use]
    pub fn absolute_se(&self, metric: UniformityMetric) -> f64 {
        if self.batches < 2 {
            return f64::INFINITY;
        }
        match metric {
            UniformityMetric::MinOverMax => self.min_over_max_se,
            UniformityMetric::NinePoint => self.nine_point_se,
            UniformityMetric::Cv => self.cv_se,
        }
    }

    /// Jackknife relative standard error `SE(metric) / |metric|`, or
    /// [`f64::INFINITY`] when fewer than two batches are in or the pooled
    /// metric is not positive.
    #[must_use]
    pub fn relative_se(&self, metric: UniformityMetric) -> f64 {
        let se = self.absolute_se(metric);
        let val = self.metric_value(metric).abs();
        if !se.is_finite() || val <= 0.0 {
            f64::INFINITY
        } else {
            se / val
        }
    }
}

/// Accumulator of independent eyebox batch maps producing pooled-map
/// [`UniformityEstimate`] with leave-one-batch-out jackknife standard errors
/// and per-batch [`Uniformity`] history.
///
/// For `B >= 2` independent batch maps `M_0, ..., M_{B-1}` with sum `S = Σ M_b`,
/// each leave-one-out mean map is `M̄_{(-b)} = (S - M_b) / (B - 1)`. Evaluating
/// `θ_{(-b)} = θ(M̄_{(-b)})` yields the jackknife standard error
///
/// ```text
/// SE_jack(θ) = sqrt(((B - 1) / B) * Σ_b (θ_{(-b)} - θ̄_J)^2).
/// ```
///
/// This directly estimates the standard error of the pooled-map estimator
/// `θ(M̄)` for nonlinear and non-smooth metrics (`min/max`, `nine_point`, `cv`).
#[derive(Debug, Clone, PartialEq)]
pub struct UniformitySpread {
    bins_x: usize,
    bins_y: usize,
    sum: Vec<f64>,
    batches: Vec<Vec<f64>>,
    per_batch: Vec<Uniformity>,
}

impl UniformitySpread {
    /// Creates an accumulator for `bins_x × bins_y` eyebox maps.
    #[must_use]
    pub fn new(bins_x: usize, bins_y: usize) -> Self {
        Self {
            bins_x,
            bins_y,
            sum: vec![0.0; bins_x * bins_y],
            batches: Vec::new(),
            per_batch: Vec::new(),
        }
    }

    /// Folds one independent batch map in and returns that batch's own
    /// [`Uniformity`].
    ///
    /// # Errors
    /// [`Error::ShapeMismatch`] if `map.len() != bins_x * bins_y`.
    pub fn push(&mut self, map: &[f64]) -> Result<Uniformity> {
        if map.len() != self.sum.len() {
            return Err(Error::ShapeMismatch(format!(
                "uniformity batch map has {} bins, expected {}",
                map.len(),
                self.sum.len()
            )));
        }
        for (slot, &val) in self.sum.iter_mut().zip(map) {
            *slot += val;
        }
        let u = Uniformity::of(map, self.bins_x, self.bins_y);
        self.batches.push(map.to_vec());
        self.per_batch.push(u);
        Ok(u)
    }

    /// Number of batches folded in.
    #[must_use]
    pub fn batches(&self) -> usize {
        self.batches.len()
    }

    /// Per-batch uniformity figures in push order.
    #[must_use]
    pub fn per_batch(&self) -> &[Uniformity] {
        &self.per_batch
    }

    /// Computes the pooled-map [`Uniformity`] and its leave-one-batch-out
    /// jackknife standard errors.
    #[must_use]
    pub fn estimate(&self) -> UniformityEstimate {
        let b = self.batches.len();
        if b == 0 {
            return UniformityEstimate {
                value: Uniformity::of(&self.sum, self.bins_x, self.bins_y),
                min_over_max_se: 0.0,
                nine_point_se: 0.0,
                cv_se: 0.0,
                batches: 0,
            };
        }
        #[allow(clippy::cast_precision_loss)]
        let inv_b = 1.0 / b as f64;
        let pooled: Vec<f64> = self.sum.iter().map(|&s| s * inv_b).collect();
        let value = Uniformity::of(&pooled, self.bins_x, self.bins_y);
        if b < 2 {
            return UniformityEstimate {
                value,
                min_over_max_se: 0.0,
                nine_point_se: 0.0,
                cv_se: 0.0,
                batches: b,
            };
        }

        #[allow(clippy::cast_precision_loss)]
        let inv_bm1 = 1.0 / (b - 1) as f64;
        let mut loo_map = vec![0.0; self.sum.len()];
        let mut mm_loo = Vec::with_capacity(b);
        let mut np_loo = Vec::with_capacity(b);
        let mut cv_loo = Vec::with_capacity(b);

        for batch in &self.batches {
            for ((slot, &s), &v) in loo_map.iter_mut().zip(&self.sum).zip(batch) {
                *slot = (s - v) * inv_bm1;
            }
            let u = Uniformity::of(&loo_map, self.bins_x, self.bins_y);
            mm_loo.push(u.min_over_max);
            np_loo.push(u.nine_point);
            cv_loo.push(u.cv);
        }

        UniformityEstimate {
            value,
            min_over_max_se: jackknife_se(&mm_loo),
            nine_point_se: jackknife_se(&np_loo),
            cv_se: jackknife_se(&cv_loo),
            batches: b,
        }
    }
}

/// Leave-one-out jackknife standard error `sqrt(((B - 1) / B) * Σ (x_i - mean)^2)`.
fn jackknife_se(loo: &[f64]) -> f64 {
    let b = loo.len();
    if b < 2 {
        return 0.0;
    }
    #[allow(clippy::cast_precision_loss)]
    let bf = b as f64;
    let mean = loo.iter().sum::<f64>() / bf;
    let ss: f64 = loo.iter().map(|&x| (x - mean).powi(2)).sum();
    (((bf - 1.0) / bf) * ss).sqrt()
}

/// Delivered energy binned by field, wavelength and eyebox position.
#[derive(Debug, Clone)]
pub struct Eyebox {
    /// Surface id of the detector plane in the scene.
    pub detector: usize,
    /// Cells along the detector's local x.
    pub bins_x: usize,
    /// Cells along the detector's local y.
    pub bins_y: usize,
    /// Eyebox extent along local x, mm.
    pub extent_x_mm: (f64, f64),
    /// Eyebox extent along local y, mm.
    pub extent_y_mm: (f64, f64),
    /// Field samples.
    pub n_fields: usize,
    /// Wavelength samples.
    pub n_wavelengths: usize,
    /// How a hit is deposited into a map.
    pub sub_bin: SubBin,
    /// Whether the accumulator carries Stokes parameters; see
    /// [`Eyebox::with_stokes`].
    pub polarized: bool,
    /// `[field][λ][iy·bins_x + ix]` energies.
    bins: Vec<f64>,
    /// `[field][λ]` energy delivered to the detector, inside the extent or not.
    delivered: Vec<f64>,
    /// `[field][λ]` energy launched.
    launched: Vec<f64>,
    /// `[field][λ][iy·bins_x + ix]` Stokes vectors, when [`Eyebox::polarized`].
    stokes: Option<Vec<Stokes>>,
    /// Energy delivered outside the extent.
    outside: f64,
}

impl Eyebox {
    /// An accumulator for a detector surface and a rectangular eyebox.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if a bin count is zero or an extent is
    /// empty or not finite.
    pub fn new(
        detector: usize,
        bins_x: usize,
        bins_y: usize,
        extent_x_mm: (f64, f64),
        extent_y_mm: (f64, f64),
        n_fields: usize,
        n_wavelengths: usize,
    ) -> Result<Self> {
        if bins_x == 0 || bins_y == 0 {
            return Err(Error::InvalidParameter("eyebox needs at least one bin per axis".into()));
        }
        if n_fields == 0 || n_wavelengths == 0 {
            return Err(Error::InvalidParameter(
                "eyebox needs at least one field and wavelength".into(),
            ));
        }
        positive(extent_x_mm.1 - extent_x_mm.0, "eyebox x extent")?;
        positive(extent_y_mm.1 - extent_y_mm.0, "eyebox y extent")?;
        if !(extent_x_mm.0.is_finite()
            && extent_y_mm.0.is_finite()
            && extent_x_mm.1.is_finite()
            && extent_y_mm.1.is_finite())
        {
            return Err(Error::InvalidParameter("eyebox extent must be finite".into()));
        }
        let cells = n_fields * n_wavelengths;
        Ok(Self {
            detector,
            bins_x,
            bins_y,
            extent_x_mm,
            extent_y_mm,
            n_fields,
            n_wavelengths,
            sub_bin: SubBin::default(),
            polarized: false,
            bins: vec![0.0; cells * bins_x * bins_y],
            delivered: vec![0.0; cells],
            launched: vec![0.0; cells],
            stokes: None,
            outside: 0.0,
        })
    }

    /// Chooses how a hit is deposited into a map; [`SubBin::Nearest`] is the
    /// default.
    #[must_use]
    pub fn with_sub_bin(mut self, sub_bin: SubBin) -> Self {
        self.sub_bin = sub_bin;
        self
    }

    /// Spreads each hit over the neighbouring cells by its position within its
    /// cell; the short form of [`Eyebox::with_sub_bin`] with
    /// [`SubBin::CloudInCell`].
    #[must_use]
    pub fn with_sub_bin_spreading(self) -> Self {
        self.with_sub_bin(SubBin::CloudInCell)
    }

    /// Also accumulates the **Stokes parameters** of the delivered light, cell by
    /// cell.
    ///
    /// Polarized hits are read in the detector frame described by
    /// [`Eyebox::stokes_map`], then deposited with the same binning weights
    /// as the energy. For an absorbing detector, the `S₀` map equals the
    /// energy map. Scalar hits contribute only to the energy map.
    #[must_use]
    pub fn with_stokes(mut self) -> Self {
        let cells = self.n_fields * self.n_wavelengths * self.bins_x * self.bins_y;
        self.stokes = Some(vec![Stokes::default(); cells]);
        self.polarized = true;
        self
    }

    /// Clears the accumulated samples while keeping the map definition.
    pub(crate) fn clear(&mut self) {
        self.bins.fill(0.0);
        self.delivered.fill(0.0);
        self.launched.fill(0.0);
        if let Some(stokes) = &mut self.stokes {
            stokes.fill(Stokes::default());
        }
        self.outside = 0.0;
    }

    /// Builds one [`Eyebox`] per eye-pupil position `(cx_mm, cy_mm)` on the
    /// same `detector` surface, each spanning
    /// `[cx - half_width_mm, cx + half_width_mm] × [cy - half_height_mm, cy + half_height_mm]`
    /// with `bins_x × bins_y` cells (for one field and one wavelength slot).
    ///
    /// Intended for use with [`crate::Tracer::trace_sampled_positions`].
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `positions_mm` is empty, any position is
    /// non-finite, or any extent/bin count is invalid.
    pub fn at_positions(
        detector: usize,
        positions_mm: &[(f64, f64)],
        half_width_mm: f64,
        half_height_mm: f64,
        bins_x: usize,
        bins_y: usize,
    ) -> Result<Vec<Self>> {
        if positions_mm.is_empty() {
            return Err(Error::InvalidParameter(
                "at least one eye-pupil position is required".into(),
            ));
        }
        positive(half_width_mm, "eye-pupil half-width")?;
        positive(half_height_mm, "eye-pupil half-height")?;
        let mut out = Vec::with_capacity(positions_mm.len());
        for &(cx, cy) in positions_mm {
            if !(cx.is_finite() && cy.is_finite()) {
                return Err(Error::InvalidParameter("eye-pupil position must be finite".into()));
            }
            out.push(Self::new(
                detector,
                bins_x,
                bins_y,
                (cx - half_width_mm, cx + half_width_mm),
                (cy - half_height_mm, cy + half_height_mm),
                1,
                1,
            )?);
        }
        Ok(out)
    }

    /// An accumulator for a detector and a source grid, taking the bin counts
    /// and the eye relief from the arguments.
    ///
    /// # Errors
    /// See [`Eyebox::new`].
    pub fn from_source(
        detector: usize,
        grid: &SourceGrid,
        bins_x: usize,
        bins_y: usize,
        half_width_mm: f64,
        half_height_mm: f64,
    ) -> Result<Self> {
        let half_width_mm = positive(half_width_mm, "eyebox half-width")?;
        let half_height_mm = positive(half_height_mm, "eyebox half-height")?;
        Self::new(
            detector,
            bins_x,
            bins_y,
            (-half_width_mm, half_width_mm),
            (-half_height_mm, half_height_mm),
            grid.n_fields(),
            grid.n_wavelengths(),
        )
    }

    /// Index of the flat `[field][λ]` vector.
    fn slot(&self, field: usize, wavelength: usize) -> Option<usize> {
        if field >= self.n_fields || wavelength >= self.n_wavelengths {
            return None;
        }
        Some(field * self.n_wavelengths + wavelength)
    }

    /// The offset of one (field, λ) map in [`Eyebox::bins`].
    fn offset(&self, slot: usize) -> usize {
        slot * self.bins_x * self.bins_y
    }

    /// Bins one trace's delivered energy, using the scene to localise the
    /// detector hits.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the detector id is not in the scene.
    pub fn accumulate(&mut self, scene: &Scene, result: &TraceResult, field: usize, wavelength: usize) -> Result<()> {
        let Some(slot) = self.slot(field, wavelength) else {
            return Err(Error::InvalidParameter(format!(
                "field {field} or wavelength {wavelength} is outside the eyebox grid"
            )));
        };
        let Some(detector) = scene.surface(self.detector) else {
            return Err(Error::InvalidParameter(format!("no surface with id {}", self.detector)));
        };
        let frame = &detector.surface.frame;
        self.launched[slot] += result.input;
        let curved = self.stokes.is_some() && Rehit::of(&detector.surface) == Rehit::Possible;
        if self.stokes.is_some() && self.sub_bin == SubBin::Nearest && !curved {
            self.deposit_stokes_runs(slot, frame, &result.detector_hits);
            return Ok(());
        }
        let mut detector_axes = DetectorAxesCache::default();
        for hit in &result.detector_hits {
            if hit.surface != self.detector {
                continue;
            }
            self.delivered[slot] += hit.energy;
            let local = frame.to_local_point(hit.point);
            let stokes = if curved {
                stokes_by_field_projection(frame, hit)
            } else if self.stokes.is_some() {
                detector_axes.stokes(frame, hit)
            } else {
                None
            };
            self.deposit(slot, &local, hit.energy, stokes);
        }
        Ok(())
    }

    /// The polarized [`SubBin::Nearest`] deposit: sums Stokes vectors per
    /// (beam, bin) in the incidence basis and rotates each sum once.
    ///
    /// The hits of one beam share their direction, bit for bit, and arrive one
    /// after another, so a sum needs no per-beam map: it is closed when the
    /// direction or the bin changes. A beam that returns to a bin later opens a
    /// second sum, which costs one more rotation and is otherwise harmless.
    ///
    /// Energy and `S₀` do not depend on the basis. They continue from the map's
    /// own value hit by hit, in hit order, so they are bit-identical to adding
    /// each hit to the map.
    // Out of line, so that the scalar deposit loop compiles as it does alone.
    #[inline(never)]
    fn deposit_stokes_runs(&mut self, slot: usize, frame: &Frame, hits: &[DetectorHit]) {
        let grid = self.map_grid();
        let cells = self.offset(slot)..self.offset(slot + 1);
        let Some(map) = &mut self.stokes else {
            return;
        };
        let map = &mut map[cells.clone()];
        let bins = &mut self.bins[cells];
        let mut axes = DetectorAxesCache::default();
        let mut delivered = self.delivered[slot];

        let mut direction = [0_u64; 3];
        let mut rotation = StokesRotation::default();
        // The open cell: its running energy and `s0`, taken over from the map,
        // and the incidence-basis sums of `s1..s3`, started at zero.
        let mut open = usize::MAX;
        let mut energy = 0.0;
        let mut sum = Stokes::default();
        for hit in hits {
            if hit.surface != self.detector {
                continue;
            }
            delivered += hit.energy;
            let local = frame.to_local_point(hit.point);
            let mut cell = usize::MAX;
            deposit_with(&grid, SubBin::Nearest, Vec2::new(local.x, local.y), |index, _| {
                cell = index
            });
            if cell == usize::MAX {
                self.outside += hit.energy;
                continue;
            }
            let bits = direction_bits(&hit.direction);
            if cell != open || bits != direction {
                if open != usize::MAX {
                    bins[open] = energy;
                    close_stokes_sum(&mut map[open], &rotation, &sum);
                }
                if bits != direction {
                    rotation = axes.rotation(frame, hit.direction, bits);
                    direction = bits;
                }
                open = cell;
                energy = bins[cell];
                sum = Stokes {
                    s0: map[cell].s0,
                    ..Stokes::default()
                };
            }
            energy += hit.energy;
            // A scalar hit contributes only to the energy.
            if let Some(incident) = &hit.stokes {
                sum.add(incident);
            }
        }
        if open != usize::MAX {
            bins[open] = energy;
            close_stokes_sum(&mut map[open], &rotation, &sum);
        }
        self.delivered[slot] = delivered;
    }

    /// The detector grid descriptor shared with `taffeta_core::irradiance`.
    #[must_use]
    #[inline]
    pub fn grid(&self) -> MapGrid {
        self.map_grid()
    }

    /// The detector grid descriptor shared with `taffeta_core::irradiance`.
    #[inline]
    fn map_grid(&self) -> MapGrid {
        MapGrid {
            x_mm: self.extent_x_mm,
            y_mm: self.extent_y_mm,
            nx: self.bins_x,
            ny: self.bins_y,
        }
    }

    /// Reconstructs an [`IrradianceMap`] for `(field, wavelength)` from a
    /// [`SourceGrid`] trace using `estimator` (such as
    /// [`RayTubes`](taffeta_core::irradiance::RayTubes) or
    /// [`Binning`](taffeta_core::irradiance::Binning)).
    ///
    /// Detector hits on [`Self::detector`] are grouped by
    /// [`DetectorHit::path_key`](crate::trace::DetectorHit::path_key) into
    /// path-signature sheets, paired with the source-plane [`TubeMesh`] built
    /// from [`SourceGrid::pupil`] topology (never from the hits), and passed to
    /// [`Estimator::estimate_sheets`].
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `(field, wavelength)` is out of range or
    /// the detector surface is not in `scene`; [`Error::ShapeMismatch`] if
    /// `results.len()` does not match `source`'s ray count; or any error from
    /// [`PupilGrid::tube_mesh`](crate::PupilGrid::tube_mesh) or `estimator`.
    pub fn irradiance_map(
        &self,
        estimator: &dyn Estimator,
        scene: &Scene,
        source: &SourceGrid,
        results: &[TraceResult],
        field: usize,
        wavelength: usize,
    ) -> Result<IrradianceMap> {
        let mesh = source.pupil.tube_mesh()?;
        self.irradiance_map_with_mesh(estimator, scene, source, results, &mesh, field, wavelength)
    }

    /// Reconstructs one [`IrradianceMap`] per `(field, wavelength)` in
    /// `[field * n_wavelengths + wavelength]` order, sharing the source-plane
    /// [`TubeMesh`] across every slot.
    ///
    /// # Errors
    /// See [`Self::irradiance_map`].
    pub fn irradiance_maps(
        &self,
        estimator: &dyn Estimator,
        scene: &Scene,
        source: &SourceGrid,
        results: &[TraceResult],
    ) -> Result<Vec<IrradianceMap>> {
        let mesh = source.pupil.tube_mesh()?;
        let mut out = Vec::with_capacity(self.n_fields * self.n_wavelengths);
        for field in 0..self.n_fields {
            for wavelength in 0..self.n_wavelengths {
                out.push(self.irradiance_map_with_mesh(estimator, scene, source, results, &mesh, field, wavelength)?);
            }
        }
        Ok(out)
    }

    /// Shared implementation of [`Self::irradiance_map`] reusing a prebuilt
    /// source-plane [`TubeMesh`].
    #[allow(clippy::too_many_arguments)]
    fn irradiance_map_with_mesh(
        &self,
        estimator: &dyn Estimator,
        scene: &Scene,
        source: &SourceGrid,
        results: &[TraceResult],
        mesh: &TubeMesh,
        field: usize,
        wavelength: usize,
    ) -> Result<IrradianceMap> {
        if self.slot(field, wavelength).is_none() {
            return Err(Error::InvalidParameter(format!(
                "field {field} or wavelength {wavelength} is outside the eyebox grid"
            )));
        }
        if field >= source.n_fields() || wavelength >= source.n_wavelengths() {
            return Err(Error::InvalidParameter(format!(
                "field {field} or wavelength {wavelength} is outside the source grid ({} × {})",
                source.n_fields(),
                source.n_wavelengths()
            )));
        }
        let expected_rays = source.n_fields() * source.n_pupil() * source.n_wavelengths();
        if results.len() != expected_rays {
            return Err(Error::ShapeMismatch(format!(
                "{expected_rays} source rays against {} results",
                results.len()
            )));
        }
        let Some(det_surface) = scene.surface(self.detector) else {
            return Err(Error::InvalidParameter(format!("no surface with id {}", self.detector)));
        };
        let frame = &det_surface.surface.frame;
        let n_pupil = source.n_pupil();
        // `SourceGrid::rays()` iterates wavelength (outer), field (middle), pupil (inner).
        let start = (wavelength * source.n_fields() + field) * n_pupil;
        let slot_results = &results[start..start + n_pupil];

        let grid = self.map_grid();
        if estimator.prefers_differentials() {
            return self.collect_and_estimate_differentials(estimator, frame, slot_results, &grid);
        }

        // Group detector hits into a single flat buffer sorted by `(path_key, vertex)`
        // to avoid per-sheet heap allocations and guarantee deterministic order.
        let mut total_hits = 0_usize;
        for r in slot_results {
            total_hits += r.detector_hits.len();
        }
        let mut keyed: Vec<(u64, SheetHit)> = Vec::with_capacity(total_hits);
        for (pupil_idx, res) in slot_results.iter().enumerate() {
            #[allow(clippy::cast_possible_truncation)]
            let vertex = pupil_idx as u32;
            for hit in &res.detector_hits {
                if hit.surface != self.detector {
                    continue;
                }
                let local = frame.to_local_point(hit.point);
                keyed.push((
                    hit.path_key,
                    SheetHit {
                        vertex,
                        hit: Vec2::new(local.x, local.y),
                        energy: hit.energy,
                    },
                ));
            }
        }
        if keyed.len() >= 4096 {
            keyed.par_sort_unstable_by_key(|&(k, h)| (k, h.vertex));
        } else {
            keyed.sort_unstable_by_key(|&(k, h)| (k, h.vertex));
        }

        let mut hits_buf: Vec<SheetHit> = Vec::with_capacity(keyed.len());
        let mut ranges: Vec<(u64, usize, usize)> = Vec::new();
        let mut i = 0_usize;
        while i < keyed.len() {
            let key = keyed[i].0;
            let seg_start = hits_buf.len();
            while i < keyed.len() && keyed[i].0 == key {
                hits_buf.push(keyed[i].1);
                i += 1;
            }
            ranges.push((key, seg_start, hits_buf.len()));
        }

        let sheets: Vec<(u64, &[SheetHit])> = ranges.iter().map(|&(k, s, e)| (k, &hits_buf[s..e])).collect();

        let grid = self.map_grid();
        Ok(estimator.estimate_sheets(&grid, &source.pupil.points, &sheets, Some(mesh))?)
    }

    /// Reconstructs an [`IrradianceMap`] from any slice of [`TraceResult`]s
    /// whose detector hits carry ray-differential footprints (from
    /// [`Tracer::with_differentials`](crate::Tracer::with_differentials),
    /// [`Tracer::with_differential_cell_area`](crate::Tracer::with_differential_cell_area),
    /// or [`Tracer::trace_with_differentials`](crate::Tracer::trace_with_differentials)).
    ///
    /// Works for deterministic, Russian-roulette (K1), weight-window (M3), and
    /// Sobol [`StochasticSource`](crate::StochasticSource) (K3) traces without
    /// requiring a [`SourceGrid`] or [`TubeMesh`].
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the detector surface is not in `scene`,
    /// any hit on the detector lacks a differential footprint, or `estimator`
    /// rejects the grid/kernel parameters.
    pub fn irradiance_map_differentials(
        &self,
        estimator: &DifferentialEstimator,
        scene: &Scene,
        results: &[TraceResult],
    ) -> Result<IrradianceMap> {
        let Some(det_surface) = scene.surface(self.detector) else {
            return Err(Error::InvalidParameter(format!("no surface with id {}", self.detector)));
        };
        let grid = self.map_grid();
        self.collect_and_estimate_differentials(estimator, &det_surface.surface.frame, results, &grid)
    }

    /// Reconstructs a stochastic [`BatchIrradianceEstimate`] with per-cell
    /// Student-t 95 % confidence intervals across `batches` independent
    /// differential trace batches (e.g. scrambled Sobol or independent roulette
    /// seeds).
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if fewer than 2 batches are supplied, the
    /// detector surface is not in `scene`, or any batch fails differential
    /// estimation.
    pub fn irradiance_map_batches(
        &self,
        estimator: &DifferentialEstimator,
        scene: &Scene,
        batches: &[Vec<TraceResult>],
    ) -> Result<BatchIrradianceEstimate> {
        let grid = self.map_grid();
        let mut acc = BatchIrradianceAccumulator::new(grid)?;
        for batch in batches {
            let map = self.irradiance_map_differentials(estimator, scene, batch)?;
            acc.push(&map)?;
        }
        Ok(acc.finish()?)
    }

    /// Reconstructs an [`IrradianceMap`] from polarized waveguide trace results
    /// carrying ray-differential footprints.
    ///
    /// # Errors
    /// As [`Self::irradiance_map_differentials`].
    pub fn irradiance_map_polarized_differentials(
        &self,
        estimator: &DifferentialEstimator,
        scene: &Scene,
        results: &[PolarizedTraceResult],
    ) -> Result<IrradianceMap> {
        let Some(det_surface) = scene.surface(self.detector) else {
            return Err(Error::InvalidParameter(format!("no surface with id {}", self.detector)));
        };
        let grid = self.map_grid();
        let mut total_hits = 0_usize;
        for r in results {
            total_hits += r.trace.detector_hits.len();
        }
        let mut hits = Vec::with_capacity(total_hits);
        let frame = &det_surface.surface.frame;
        for res in results {
            let fps = res.trace.detector_footprints();
            if !res.trace.detector_hits.is_empty() && fps.len() != res.trace.detector_hits.len() {
                return Err(Error::InvalidParameter(
                    "detector hit has no ray differential footprint; enable Tracer::with_differentials".into(),
                ));
            }
            for (hit, &footprint) in res.trace.detector_hits.iter().zip(fps) {
                if hit.surface != self.detector {
                    continue;
                }
                let local = frame.to_local_point(hit.point);
                hits.push(DifferentialHit {
                    hit: Vec2::new(local.x, local.y),
                    energy: hit.energy,
                    footprint,
                });
            }
        }
        Ok(estimator.estimate_differentials(&grid, &hits)?)
    }

    /// Reconstructs a stochastic [`BatchIrradianceEstimate`] with per-cell
    /// Student-t 95 % confidence intervals across `batches` independent
    /// polarized differential trace batches.
    ///
    /// # Errors
    /// As [`Self::irradiance_map_batches`].
    pub fn irradiance_map_polarized_batches(
        &self,
        estimator: &DifferentialEstimator,
        scene: &Scene,
        batches: &[Vec<PolarizedTraceResult>],
    ) -> Result<BatchIrradianceEstimate> {
        let grid = self.map_grid();
        let mut acc = BatchIrradianceAccumulator::new(grid)?;
        for batch in batches {
            let map = self.irradiance_map_polarized_differentials(estimator, scene, batch)?;
            acc.push(&map)?;
        }
        Ok(acc.finish()?)
    }

    fn collect_and_estimate_differentials(
        &self,
        estimator: &dyn Estimator,
        frame: &taffeta_core::Frame,
        results: &[TraceResult],
        grid: &MapGrid,
    ) -> Result<IrradianceMap> {
        let mut total_hits = 0_usize;
        for r in results {
            total_hits += r.detector_hits.len();
        }
        let mut hits = Vec::with_capacity(total_hits);
        for res in results {
            let fps = res.detector_footprints();
            if !res.detector_hits.is_empty() && fps.len() != res.detector_hits.len() {
                return Err(Error::InvalidParameter(
                    "detector hit has no ray differential footprint; enable Tracer::with_differentials".into(),
                ));
            }
            for (hit, &footprint) in res.detector_hits.iter().zip(fps) {
                if hit.surface != self.detector {
                    continue;
                }
                let local = frame.to_local_point(hit.point);
                hits.push(DifferentialHit {
                    hit: Vec2::new(local.x, local.y),
                    energy: hit.energy,
                    footprint,
                });
            }
        }
        Ok(estimator.estimate_differentials(grid, &hits)?)
    }

    /// Deposits `energy` — and the Stokes vector that came with it — at `local`
    /// using [`Self::sub_bin`], or books it outside when the point is off the
    /// eyebox.
    ///
    /// Delegates to [`taffeta_core::irradiance::deposit_with`] so the eyebox
    /// and core [`Binning`](taffeta_core::irradiance::Binning) share one
    /// deposition kernel.
    fn deposit(&mut self, slot: usize, local: &Vec3, energy: f64, stokes: Option<Stokes>) {
        let grid = self.map_grid();
        let offset = self.offset(slot);
        let point = Vec2::new(local.x, local.y);
        let bins = &mut self.bins;
        let stokes_map = &mut self.stokes;
        let inside = deposit_with(&grid, self.sub_bin, point, |cell, weight| {
            let index = offset + cell;
            bins[index] += energy * weight;
            if let (Some(map), Some(stokes)) = (stokes_map.as_mut(), stokes)
                && let Some(slot_cell) = map.get_mut(index)
            {
                let mut part = stokes;
                part.s0 *= weight;
                part.s1 *= weight;
                part.s2 *= weight;
                part.s3 *= weight;
                slot_cell.add(&part);
            }
        });
        if !inside {
            self.outside += energy;
        }
    }

    /// Bins a whole batch of traces against a source's rays.
    ///
    /// # Errors
    /// [`Error::ShapeMismatch`] if the batch and the ray list differ in
    /// length; see [`Eyebox::accumulate`].
    pub fn accumulate_batch(
        &mut self,
        scene: &Scene,
        rays: &[crate::source::SourceRay],
        results: &[TraceResult],
    ) -> Result<()> {
        if rays.len() != results.len() {
            return Err(Error::ShapeMismatch(format!(
                "{} source rays against {} results",
                rays.len(),
                results.len()
            )));
        }
        for (source_ray, result) in rays.iter().zip(results) {
            self.accumulate(scene, result, source_ray.field, source_ray.wavelength)?;
        }
        Ok(())
    }

    /// Whether a local detector hit can contribute energy to this map.
    pub(crate) fn contains(&self, local: &Vec3) -> bool {
        self.map_grid().contains(Vec2::new(local.x, local.y))
    }

    /// The map of one field and wavelength, row-major with [`Eyebox::bins_y`]
    /// rows.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the indices are outside the grid.
    pub fn map(&self, field: usize, wavelength: usize) -> Result<&[f64]> {
        let slot = self
            .slot(field, wavelength)
            .ok_or_else(|| Error::InvalidParameter("map index outside the eyebox grid".into()))?;
        let offset = self.offset(slot);
        let len = self.bins_x * self.bins_y;
        self.bins
            .get(offset..offset + len)
            .ok_or_else(|| Error::InvalidParameter("map slice outside the accumulator".into()))
    }

    /// Every bin of the accumulator, laid out `[slot][iy * bins_x + ix]` with
    /// `slot = field * n_wavelengths + wavelength`.
    ///
    /// The one-map accessors ([`Eyebox::map`], [`Eyebox::stokes_map`]) are what a
    /// study reads; this is what a cross-map estimator
    /// ([`MapSpread`], [`MapError`]) folds over.
    #[must_use]
    pub fn bins(&self) -> &[f64] {
        &self.bins
    }

    /// Every detector-frame Stokes bin of the accumulator, laid out like
    /// [`Eyebox::bins`], or `None` without [`Eyebox::with_stokes`].
    #[must_use]
    pub fn stokes_bins(&self) -> Option<&[Stokes]> {
        self.stokes.as_deref()
    }

    /// Total energy delivered to the detector for one field and wavelength,
    /// including hits outside the eyebox extent.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the indices are outside the grid.
    pub fn delivered(&self, field: usize, wavelength: usize) -> Result<f64> {
        let slot = self
            .slot(field, wavelength)
            .ok_or_else(|| Error::InvalidParameter("delivered index outside the eyebox grid".into()))?;
        Ok(self.delivered[slot])
    }

    /// Energy launched for one field and wavelength.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the indices are outside the grid.
    pub fn launched(&self, field: usize, wavelength: usize) -> Result<f64> {
        let slot = self
            .slot(field, wavelength)
            .ok_or_else(|| Error::InvalidParameter("launched index outside the eyebox grid".into()))?;
        Ok(self.launched[slot])
    }

    /// Energy delivered outside the eyebox extent, over the whole run.
    #[must_use]
    pub fn outside(&self) -> f64 {
        self.outside
    }

    /// The Stokes map of one field and wavelength, row-major like
    /// [`Eyebox::map`], or `None` when the accumulator was built without
    /// [`Eyebox::with_stokes`].
    ///
    /// Each hit's Stokes vector is taken in its incident `(ŝ, p̂)` pair and
    /// rotated into the detector's local x and y axes (x × y = +z) by the
    /// shortest rotation from its propagation direction to detector-local +z,
    /// including the handedness flip between the incident pair and detector
    /// axes. For an arrival along -z, the rotation is a half-turn about x.
    /// This power-preserving transport applies at every angle. The cells sum the
    /// resulting Stokes vectors incoherently.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the indices are outside the grid.
    pub fn stokes_map(&self, field: usize, wavelength: usize) -> Result<Option<&[Stokes]>> {
        let slot = self
            .slot(field, wavelength)
            .ok_or_else(|| Error::InvalidParameter("stokes index outside the eyebox grid".into()))?;
        let Some(map) = self.stokes.as_ref() else {
            return Ok(None);
        };
        let offset = self.offset(slot);
        let len = self.bins_x * self.bins_y;
        match map.get(offset..offset + len) {
            Some(slice) => Ok(Some(slice)),
            None => Err(Error::InvalidParameter("stokes slice outside the accumulator".into())),
        }
    }

    /// The Stokes vector of everything delivered to the eyebox for one field and
    /// wavelength, summed over its cells in detector coordinates. For an
    /// absorbing detector, `S₀` is the energy in the extent.
    ///
    /// # Errors
    /// See [`Eyebox::stokes_map`].
    pub fn stokes_total(&self, field: usize, wavelength: usize) -> Result<Option<Stokes>> {
        let Some(map) = self.stokes_map(field, wavelength)? else {
            return Ok(None);
        };
        let mut total = Stokes::default();
        for cell in map {
            total.add(cell);
        }
        Ok(Some(total))
    }

    /// The degree of polarization of everything delivered for one field and
    /// wavelength, in `[0, 1]`; `None` when the accumulator has no Stokes map or
    /// delivered nothing.
    ///
    /// # Errors
    /// See [`Eyebox::stokes_map`].
    pub fn polarization_degree(&self, field: usize, wavelength: usize) -> Result<Option<f64>> {
        let Some(total) = self.stokes_total(field, wavelength)? else {
            return Ok(None);
        };
        if total.s0 <= f64::MIN_POSITIVE {
            return Ok(None);
        }
        Ok(Some(total.degree_of_polarization()))
    }

    /// `Φ_eye / Φ_in` for one field and wavelength.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the indices are outside the grid.
    pub fn efficiency(&self, field: usize, wavelength: usize) -> Result<f64> {
        let delivered = self.delivered(field, wavelength)?;
        let launched = self.launched(field, wavelength)?;
        Ok(if launched > 0.0 { delivered / launched } else { 0.0 })
    }

    /// `Φ_eye / Φ_in` over the whole run.
    #[must_use]
    pub fn efficiency_all(&self) -> f64 {
        let delivered: f64 = self.delivered.iter().sum();
        let launched: f64 = self.launched.iter().sum();
        if launched > 0.0 { delivered / launched } else { 0.0 }
    }

    /// Uniformity of one field and wavelength.
    ///
    /// # Errors
    /// See [`Eyebox::map`].
    pub fn uniformity(&self, field: usize, wavelength: usize) -> Result<Uniformity> {
        Ok(Uniformity::of(self.map(field, wavelength)?, self.bins_x, self.bins_y))
    }

    /// Uniformity across `λ` of one field: the min/max of the per-wavelength
    /// efficiencies, which is the colour-uniformity figure a waveguide is
    /// judged on.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the field is outside the grid.
    pub fn wavelength_uniformity(&self, field: usize) -> Result<Uniformity> {
        let mut values = Vec::with_capacity(self.n_wavelengths);
        for wavelength in 0..self.n_wavelengths {
            values.push(self.efficiency(field, wavelength)?);
        }
        let max = values.iter().copied().fold(0.0_f64, f64::max);
        let min = values.iter().copied().fold(f64::INFINITY, f64::min);
        Ok(Uniformity {
            min,
            max,
            min_over_max: if max > 0.0 { min / max } else { 0.0 },
            nine_point: if max > 0.0 { min / max } else { 0.0 },
            cv: {
                let occ = values.iter().filter(|v| **v > 0.0).count();
                if occ > 0 {
                    #[allow(clippy::cast_precision_loss)]
                    let n = occ as f64;
                    let mean = values.iter().filter(|v| **v > 0.0).sum::<f64>() / n;
                    if mean > 0.0 {
                        let var = values
                            .iter()
                            .filter(|v| **v > 0.0)
                            .map(|v| (v - mean).powi(2))
                            .sum::<f64>()
                            / n;
                        var.sqrt() / mean
                    } else {
                        0.0
                    }
                } else {
                    0.0
                }
            },
            occupied: values.iter().filter(|v| **v > 0.0).count(),
            bins: values.len(),
        })
    }

    /// Whether the delivered energy of every field and wavelength plus what
    /// landed outside the extent equals what the traces reported delivered.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the indices are outside the grid.
    pub fn closes(&self, tolerance: f64, reference: f64) -> bool {
        (self.delivered.iter().sum::<f64>() + self.outside - reference).abs() <= tolerance
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    use taffeta_core::geometry::Conic;
    use taffeta_core::interaction::Absorbing;
    use taffeta_core::material::Constant;
    use taffeta_core::{Aperture, Frame, Material, Ray, Surface};

    use crate::scene::SceneSurface;
    use crate::source::{FieldGrid, PupilGrid};
    use crate::trace::{TraceConfig, Tracer};

    fn air() -> Arc<dyn Material> {
        Arc::new(Constant::real("air", 1.0))
    }

    fn scene_with_detector() -> Result<(Scene, usize)> {
        let mut scene = Scene::new();
        let detector = scene.push(
            SceneSurface::new(
                Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                    .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 10.0))?)
                    .with_aperture(Aperture::rectangular(50.0, 50.0)),
                air(),
                air(),
            )
            .detector(),
        );
        Ok((scene, detector))
    }

    /// The trace of one ray launched at a detector point.
    fn land_on(scene: &Scene, x: f64, y: f64) -> Result<TraceResult> {
        let ray = Ray::new(Vec3::new(x, y, 0.0), Vec3::z(), 532.0, 1.0)?;
        Tracer::new(scene, &TraceConfig::deterministic()).trace_one(&ray, 1)
    }

    struct Rng(u64);

    impl Rng {
        fn next(&mut self) -> u64 {
            let mut x = self.0;
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            self.0 = x;
            x
        }

        fn unit(&mut self) -> f64 {
            #[allow(clippy::cast_precision_loss)]
            let value = (self.next() >> 11) as f64;
            value / 9_007_199_254_740_992.0
        }

        fn signed(&mut self) -> f64 {
            2.0 * self.unit() - 1.0
        }
    }

    /// A 4 × 4 eyebox over ±5 mm, i.e. 2.5 mm cells with centres at ±1.25 and
    /// ±3.75 and corners on the multiples of 2.5.
    fn four_by_four(detector: usize, mode: SubBin) -> Result<Eyebox> {
        Ok(Eyebox::new(detector, 4, 4, (-5.0, 5.0), (-5.0, 5.0), 1, 1)?.with_sub_bin(mode))
    }

    #[test]
    fn a_flat_map_has_unit_uniformity() -> Result<()> {
        let uniformity = Uniformity::of(&[1.0; 16], 4, 4);
        assert!((uniformity.min_over_max - 1.0).abs() < 1e-15);
        assert!((uniformity.nine_point - 1.0).abs() < 1e-15);
        assert_eq!(uniformity.occupied, 16);
        assert_eq!(uniformity.bins, 16);
        Ok(())
    }

    #[test]
    fn a_comb_map_is_caught_by_the_nine_point_ratio() {
        let mut map = vec![0.0; 16];
        map[5] = 1.0;
        let uniformity = Uniformity::of(&map, 4, 4);
        // One lit bin of sixteen: brightness over the lit bins is flat, but
        // every nine-point sample is dark.
        assert!((uniformity.min_over_max - 1.0).abs() < 1e-15);
        assert_eq!(uniformity.occupied, 1);
        assert_eq!(uniformity.bins, 16);
        assert!((uniformity.nine_point).abs() < 1e-15);
    }

    #[test]
    fn delivered_energy_lands_in_the_right_cell() -> Result<()> {
        let (scene, detector) = scene_with_detector()?;
        let grid = SourceGrid::new(Vec3::new(3.0, -2.0, 0.0), Vec3::z(), vec![532.0])?
            .with_fields(FieldGrid::axial())?
            .with_pupil(PupilGrid::point())?;
        let rays = grid.rays()?;
        let results = Tracer::new(&scene, &TraceConfig::deterministic())
            .trace(&rays.iter().map(|r| r.ray).collect::<Vec<_>>())?;
        let mut eyebox = Eyebox::new(detector, 5, 5, (-5.0, 5.0), (-5.0, 5.0), 1, 1)?;
        eyebox.accumulate_batch(&scene, &rays, &results)?;
        assert!((eyebox.efficiency(0, 0)? - 1.0).abs() < 1e-12);
        let map = eyebox.map(0, 0)?;
        assert_eq!(map.iter().filter(|v| **v > 0.0).count(), 1);
        // x = 3 mm of a [-5, 5] extent over 5 bins: bin 4; y = -2 mm: bin 1.
        assert!((map[9] - 1.0).abs() < 1e-12);
        assert!((eyebox.outside()).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn hits_outside_the_extent_are_counted_separately() -> Result<()> {
        let (scene, detector) = scene_with_detector()?;
        let grid = SourceGrid::new(Vec3::new(30.0, 0.0, 0.0), Vec3::z(), vec![532.0])?;
        let rays = grid.rays()?;
        let results = Tracer::new(&scene, &TraceConfig::deterministic())
            .trace(&rays.iter().map(|r| r.ray).collect::<Vec<_>>())?;
        let mut eyebox = Eyebox::new(detector, 4, 4, (-5.0, 5.0), (-5.0, 5.0), 1, 1)?;
        eyebox.accumulate_batch(&scene, &rays, &results)?;
        assert!((eyebox.outside() - 1.0).abs() < 1e-12);
        assert!((eyebox.efficiency(0, 0)? - 1.0).abs() < 1e-12);
        assert!(eyebox.map(0, 0)?.iter().all(|v| *v == 0.0));
        Ok(())
    }

    #[test]
    fn a_spread_of_two_maps_has_the_sample_variance_in_closed_form() -> Result<()> {
        // For two batches the sample variance is (a − b)²/2, so the standard
        // error of their mean is |a − b|/2 — no statistics library needed to know
        // the right answer.
        let mut spread = MapSpread::new(2);
        spread.push(&[1.0, 2.0])?;
        spread.push(&[3.0, 2.0])?;
        let error = spread.standard_error();
        assert!((error[0] - 1.0).abs() < 1e-15, "{error:?}");
        assert!(error[1].abs() < 1e-15, "{error:?}");
        assert!((spread.mean()[0] - 2.0).abs() < 1e-15);
        assert_eq!(spread.batches(), 2);
        // Both bins hold half of the mean map, so both are reported: bin 0 is out
        // by half its own value and bin 1 is exact.
        assert_eq!(spread.reported_bins(), 2);
        let expected = (0.5 * 0.25_f64).sqrt();
        assert!((spread.rms() - expected).abs() < 1e-15, "{}", spread.rms());
        // One batch has no spread, and says so rather than reporting zero error.
        let mut single = MapSpread::new(1);
        single.push(&[1.0])?;
        assert!(single.rms().is_infinite());
        assert_eq!(single.standard_error(), vec![0.0]);
        assert!(single.push(&[1.0, 2.0]).is_err(), "the width is not negotiable");
        Ok(())
    }

    #[test]
    fn a_map_error_is_relative_to_the_reference_and_reported_where_the_light_is() {
        // Bin 0 is out by 10 %, bin 1 exactly; both hold light, so the RMS weights
        // the first by its own energy.
        let error = MapError::of(&[1.1, 2.0], &[1.0, 2.0]);
        assert_eq!(error.bins, 2);
        assert!((error.worst - 0.1).abs() < 1e-15);
        assert!((error.rms - (0.01 / 3.0_f64).sqrt()).abs() < 1e-15, "{}", error.rms);
        // A bin holding a part in 10^4 of the map is not reported at all, however
        // wrong it is.
        let dark = MapError::of(&[1.0, 5.0], &[1.0, 1e-4]);
        assert_eq!(dark.bins, 1);
        assert!(dark.worst.abs() < 1e-15);
    }

    #[test]
    fn spreading_is_off_unless_asked_for() -> Result<()> {
        let (_, detector) = scene_with_detector()?;
        let eyebox = Eyebox::new(detector, 4, 4, (-5.0, 5.0), (-5.0, 5.0), 1, 1)?;
        assert_eq!(eyebox.sub_bin, SubBin::Nearest);
        assert_eq!(eyebox.with_sub_bin_spreading().sub_bin, SubBin::CloudInCell);
        Ok(())
    }

    #[test]
    fn a_hit_at_a_bin_centre_stays_in_one_bin() -> Result<()> {
        let (scene, detector) = scene_with_detector()?;
        // Cell (2, 1) of 2.5 mm cells over ±5 mm has its centre at
        // (1.25, −1.25).
        let traced = land_on(&scene, 1.25, -1.25)?;
        let mut eyebox = four_by_four(detector, SubBin::CloudInCell)?;
        eyebox.accumulate(&scene, &traced, 0, 0)?;
        let map = eyebox.map(0, 0)?;
        assert_eq!(map.iter().filter(|v| **v > 0.0).count(), 1, "{map:?}");
        assert!((map[4 + 2] - 1.0).abs() < 1e-15, "{map:?}");
        Ok(())
    }

    #[test]
    fn a_hit_on_a_bin_corner_splits_four_ways() -> Result<()> {
        let (scene, detector) = scene_with_detector()?;
        // The origin is the corner of the four central cells.
        let traced = land_on(&scene, 0.0, 0.0)?;
        let mut eyebox = four_by_four(detector, SubBin::CloudInCell)?;
        eyebox.accumulate(&scene, &traced, 0, 0)?;
        let map = eyebox.map(0, 0)?;
        for (ix, iy) in [(1, 1), (2, 1), (1, 2), (2, 2)] {
            assert!((map[iy * 4 + ix] - 0.25).abs() < 1e-15, "cell ({ix}, {iy}): {map:?}");
        }
        assert_eq!(map.iter().filter(|v| **v > 0.0).count(), 4, "{map:?}");
        Ok(())
    }

    #[test]
    fn spreading_conserves_the_weight_and_touches_more_cells() -> Result<()> {
        let (scene, detector) = scene_with_detector()?;
        let traced = land_on(&scene, 0.6, 0.3)?;
        let mut nearest = four_by_four(detector, SubBin::Nearest)?;
        let mut spread = four_by_four(detector, SubBin::CloudInCell)?;
        nearest.accumulate(&scene, &traced, 0, 0)?;
        spread.accumulate(&scene, &traced, 0, 0)?;

        let total = |eyebox: &Eyebox| -> f64 { eyebox.map(0, 0).map(|m| m.iter().sum()).unwrap_or(f64::NAN) };
        assert!((total(&nearest) - 1.0).abs() < 1e-15, "nearest {}", total(&nearest));
        assert!((total(&spread) - 1.0).abs() < 1e-15, "spread {}", total(&spread));
        // The same energy, deposited over four cells instead of one.
        assert_eq!(nearest.map(0, 0)?.iter().filter(|v| **v > 0.0).count(), 1);
        assert_eq!(spread.map(0, 0)?.iter().filter(|v| **v > 0.0).count(), 4);
        assert!((spread.delivered(0, 0)? - 1.0).abs() < 1e-15);
        assert!(spread.outside().abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn a_hit_in_the_border_half_cell_keeps_all_its_weight() -> Result<()> {
        let (scene, detector) = scene_with_detector()?;
        // The low corner of the eyebox: the outer cell's neighbour is off the
        // grid, so that share has to be folded back rather than dropped.
        let traced = land_on(&scene, -5.0, -5.0)?;
        let mut eyebox = four_by_four(detector, SubBin::CloudInCell)?;
        eyebox.accumulate(&scene, &traced, 0, 0)?;
        let map = eyebox.map(0, 0)?;
        let total: f64 = map.iter().sum();
        assert!((total - 1.0).abs() < 1e-15, "{map:?}");
        assert!(eyebox.outside().abs() < 1e-15, "inside the extent is not outside");
        Ok(())
    }

    #[test]
    fn core_binning_matches_eyebox_per_cell_energies_in_both_modes() -> Result<()> {
        use taffeta_core::irradiance::{Binning, Estimator, MapGrid, RaySample};

        let (scene, detector) = scene_with_detector()?;
        let hits = [
            (1.25, -1.25, 1.0), // exact bin centre
            (0.0, 0.0, 0.8),    // exact bin corner
            (0.6, 0.3, 1.3),    // interior off-centre
            (-5.0, -5.0, 0.5),  // low border corner (folded)
            (4.9, 4.9, 0.7),    // high border half-cell (folded)
            (8.0, 0.0, 0.4),    // outside extent
        ];

        let grid = MapGrid::new((-5.0, 5.0), (-5.0, 5.0), 4, 4)?;
        let cell_area = grid.cell_area();

        for mode in [SubBin::Nearest, SubBin::CloudInCell] {
            let mut eyebox = four_by_four(detector, mode)?;
            let mut samples = Vec::with_capacity(hits.len());
            for &(x, y, e) in &hits {
                let ray = Ray::new(Vec3::new(x, y, 0.0), Vec3::z(), 532.0, e)?;
                let traced = Tracer::new(&scene, &TraceConfig::deterministic()).trace_one(&ray, 1)?;
                eyebox.accumulate(&scene, &traced, 0, 0)?;
                samples.push(RaySample {
                    source: Vec2::new(x, y),
                    hit: Some(Vec2::new(x, y)),
                    energy: e,
                    sheet: 0,
                });
            }

            let map = Binning::new(mode).estimate(&grid, &samples, None)?;
            let eye_cells = eyebox.map(0, 0)?;
            for (i, (&val, &expected_e)) in map.values.iter().zip(eye_cells).enumerate() {
                let bin_e = val * cell_area;
                assert!(
                    (bin_e - expected_e).abs() < 1e-14,
                    "mode={mode:?} cell {i}: core={bin_e}, eyebox={expected_e}"
                );
            }
            assert!(
                (map.energy_report.outside_energy - eyebox.outside()).abs() < 1e-15,
                "mode={mode:?} outside mismatch"
            );
        }
        Ok(())
    }

    /// The deposit as it was before the (beam, bin) sums: rotate every hit,
    /// then add its weighted parts.
    fn per_hit_stokes_map(eyebox: &Eyebox, frame: &Frame, traces: &[TraceResult]) -> Vec<Stokes> {
        let mut map = vec![Stokes::default(); eyebox.bins_x * eyebox.bins_y];
        for trace in traces {
            let mut cache = DetectorAxesCache::default();
            for hit in &trace.detector_hits {
                let Some(rotated) = cache.stokes(frame, hit) else {
                    continue;
                };
                let local = frame.to_local_point(hit.point);
                deposit_with(
                    &eyebox.map_grid(),
                    eyebox.sub_bin,
                    Vec2::new(local.x, local.y),
                    |cell, weight| {
                        map[cell].add(&Stokes {
                            s0: rotated.s0 * weight,
                            s1: rotated.s1 * weight,
                            s2: rotated.s2 * weight,
                            s3: rotated.s3 * weight,
                        });
                    },
                );
            }
        }
        map
    }

    /// Random beams, each a direction shared by many hits. They overlap in a
    /// 4 × 3 map, arrive at up to 89° and from both sides, and come in three
    /// orders: beam after beam, interleaved (every sum is one hit long), and
    /// shuffled with unpolarized-record and off-extent hits in between.
    #[test]
    fn summing_per_beam_and_bin_matches_the_per_hit_deposit() -> Result<()> {
        use taffeta_core::fresnel::Index;

        const BEAMS: usize = 24;
        const HITS: usize = 40;

        let frames = [
            Frame::identity(),
            Frame::from_tilts_deg(Vec3::new(1.0, -2.0, 3.0), 23.0, -37.0, 11.0)?,
            Frame::from_tilts_deg(Vec3::new(-4.0, 5.0, -1.0), -112.0, 61.0, 173.0)?,
        ];
        let mut rng = Rng(0x2545_f491_4f6c_dd1d);
        let mut worst = 0.0_f64;
        for frame in frames {
            let mut scene = Scene::new();
            let detector = scene.push(
                SceneSurface::new(
                    Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing)).with_frame(frame),
                    air(),
                    air(),
                )
                .detector(),
            );
            let mut hits = Vec::new();
            for beam in 0..BEAMS {
                let local = match beam {
                    0 => Vec3::z(),
                    1 => -Vec3::z(),
                    _ => {
                        let theta = (89.0 * rng.unit()).to_radians();
                        let phi = std::f64::consts::TAU * rng.unit();
                        let side = if beam % 2 == 0 { 1.0 } else { -1.0 };
                        Vec3::new(theta.sin() * phi.cos(), theta.sin() * phi.sin(), side * theta.cos())
                    }
                };
                let direction = frame.to_global_direction(local);
                for index in 0..HITS {
                    let mut unit = || rng.signed();
                    let mut stokes = Stokes::from_sp(Index::new(unit(), unit()), Index::new(unit(), unit()));
                    // Partially polarized, as well as pure, states.
                    if index % 3 == 0 {
                        stokes.s0 *= 1.5;
                    }
                    let point = frame.to_global_point(Vec3::new(5.5 * unit(), 5.5 * unit(), 0.0));
                    hits.push(DetectorHit {
                        surface: detector,
                        point,
                        direction,
                        energy: stokes.s0,
                        tir_count: 0,
                        depth: 0,
                        field: None,
                        stokes: (index % 13 != 12).then_some(stokes),
                        path_key: 0,
                    });
                }
            }
            let interleaved: Vec<_> = (0..HITS)
                .flat_map(|hit| (0..BEAMS).map(move |beam| beam * HITS + hit))
                .map(|index| hits[index].clone())
                .collect();
            let mut shuffled = hits.clone();
            for last in (1..shuffled.len()).rev() {
                #[allow(clippy::cast_possible_truncation)]
                let other = (rng.next() % (last as u64 + 1)) as usize;
                shuffled.swap(last, other);
            }

            for order in [hits, interleaved, shuffled] {
                // Two traces, so that a sum left open by the first would show.
                let (first, second) = order.split_at(order.len() / 2 + 7);
                let traces = [first, second].map(|part| TraceResult {
                    detector_hits: part.to_vec(),
                    ..TraceResult::default()
                });
                for mode in [SubBin::Nearest, SubBin::CloudInCell] {
                    let mut eyebox = Eyebox::new(detector, 4, 3, (-5.0, 5.0), (-5.0, 5.0), 1, 1)?
                        .with_sub_bin(mode)
                        .with_stokes();
                    let mut scalar = Eyebox::new(detector, 4, 3, (-5.0, 5.0), (-5.0, 5.0), 1, 1)?.with_sub_bin(mode);
                    for trace in &traces {
                        eyebox.accumulate(&scene, trace, 0, 0)?;
                        scalar.accumulate(&scene, trace, 0, 0)?;
                    }
                    assert!(eyebox.outside() > 0.0, "some hits must miss the extent");
                    for (got, want) in eyebox.bins().iter().zip(scalar.bins()) {
                        assert_eq!(got.to_bits(), want.to_bits(), "energy changed");
                    }
                    let oracle = per_hit_stokes_map(&eyebox, &frame, &traces);
                    let Some(map) = eyebox.stokes_map(0, 0)? else {
                        panic!("Stokes map missing");
                    };
                    for (cell, (got, want)) in map.iter().zip(&oracle).enumerate() {
                        assert!(want.s0 > 0.0, "cell {cell} is empty");
                        assert_eq!(got.s0.to_bits(), want.s0.to_bits(), "S0 changed in cell {cell}");
                        for (name, got, want_part) in [
                            ("S1", got.s1, want.s1),
                            ("S2", got.s2, want.s2),
                            ("S3", got.s3, want.s3),
                        ] {
                            let relative = (got - want_part).abs() / want.s0;
                            worst = worst.max(relative);
                            assert!(
                                relative <= 1e-14,
                                "{mode:?} {name} cell {cell}: {got:e} against {want_part:e} ({relative:e} of S0)"
                            );
                        }
                    }
                }
            }
        }
        println!("per-beam against per-hit Stokes: worst S0-scaled difference {worst:e}");
        Ok(())
    }

    #[test]
    fn rotating_incidence_stokes_matches_field_projection_for_random_states() -> Result<()> {
        use taffeta_core::fresnel::Index;
        use taffeta_core::polarization::as_complex;

        let frames = [
            Frame::identity(),
            Frame::from_tilts_deg(Vec3::new(1.0, -2.0, 3.0), 23.0, -37.0, 11.0)?,
            Frame::from_tilts_deg(Vec3::new(-4.0, 5.0, -1.0), -112.0, 61.0, 173.0)?,
        ];
        let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
        let mut worst = 0.0_f64;
        let mut checked = 0_usize;

        for frame in &frames {
            let mut cache = DetectorAxesCache::default();
            for direction_index in 0..256 {
                let local = match direction_index {
                    0 => Vec3::z(),
                    1 => -Vec3::z(),
                    2 => Vec3::new(1e-13, -2e-13, 1.0).normalize(),
                    3 => Vec3::new(0.6, 0.0, -0.8),
                    _ => {
                        let cos = rng.signed();
                        let radial = (1.0 - cos * cos).max(0.0).sqrt();
                        let phi = std::f64::consts::TAU * rng.unit();
                        Vec3::new(radial * phi.cos(), radial * phi.sin(), cos)
                    }
                };
                let direction = frame.to_global_direction(local);
                let (s_hat, p_hat) = sp_basis_of_unit(&direction, &frame.axis());
                for _ in 0..8 {
                    let amplitude = 0.25 + 2.0 * rng.unit();
                    let es = Index::new(amplitude * rng.signed(), amplitude * rng.signed());
                    let ep = Index::new(amplitude * rng.signed(), amplitude * rng.signed());
                    let stokes = Stokes::from_sp(es, ep);
                    let field = as_complex(&s_hat) * es + as_complex(&p_hat) * ep;
                    let hit = DetectorHit {
                        surface: 0,
                        point: Vec3::zeros(),
                        direction,
                        energy: stokes.s0,
                        tir_count: 0,
                        depth: 0,
                        field: Some(field),
                        stokes: Some(stokes),
                        path_key: 0,
                    };
                    let Some(rotated) = cache.stokes(frame, &hit) else {
                        panic!("rotated Stokes missing");
                    };
                    let Some(projected) = stokes_by_field_projection(frame, &hit) else {
                        panic!("projected Stokes missing");
                    };
                    assert_eq!(
                        rotated.s0.to_bits(),
                        projected.s0.to_bits(),
                        "S0 changed at direction {direction:?}"
                    );
                    let scale = projected.s0.abs().max(1e-30);
                    for (name, got, want) in [
                        ("S1", rotated.s1, projected.s1),
                        ("S2", rotated.s2, projected.s2),
                        ("S3", rotated.s3, projected.s3),
                    ] {
                        let relative = (got - want).abs() / scale;
                        worst = worst.max(relative);
                        assert!(
                            relative <= 1e-14,
                            "{name} at direction {direction:?}: rotated {got:?}, projected {want:?}, S0-scaled difference {relative:e}"
                        );
                    }
                    checked += 1;
                }
            }
        }
        assert_eq!(checked, 3 * 256 * 8);
        println!("randomized Stokes rotation: worst S0-scaled difference {worst:e} over {checked} hits");
        assert!(worst <= 1e-14, "worst rotation mismatch {worst:e}");
        Ok(())
    }
}
