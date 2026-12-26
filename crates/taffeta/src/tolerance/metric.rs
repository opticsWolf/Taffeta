//! What is measured on every build, and how the image is refocused first.

use std::fmt;
use std::sync::Arc;

use taffeta_core::types::Vec2;
use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::analysis::{Mtf, PupilPattern, SampledMtf, Sequence, SpotDiagram, Wavefront, statistics};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::{BlockReason, Field, Pupil, ResolvedSystem, SequentialSystem, SurfacePerturbation};

use crate::{Error, Result};

/// The direction an MTF is read in.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MtfDirection {
    /// Along the field's own plane.
    Tangential,
    /// Across it.
    Sagittal,
    /// The lower of the two.
    Lowest,
}

/// A figure measured on every build.
#[derive(Debug, Clone, PartialEq)]
pub enum Metric {
    /// RMS spot radius about the centroid, in mm, all wavelengths together.
    RmsSpot {
        /// The field.
        field: Field,
        /// Vacuum wavelengths in nm.
        wavelengths_nm: Vec<f64>,
    },
    /// RMS wavefront error about its mean, in waves.
    RmsWavefront {
        /// The field.
        field: Field,
        /// Vacuum wavelength in nm.
        wavelength_nm: f64,
    },
    /// Geometric MTF at one spatial frequency.
    Mtf {
        /// The field.
        field: Field,
        /// Vacuum wavelength in nm.
        wavelength_nm: f64,
        /// Spatial frequency in cycles/mm.
        frequency_cpmm: f64,
        /// Which direction.
        direction: MtfDirection,
    },
    /// Effective focal length in mm.
    FocalLength {
        /// Vacuum wavelength in nm.
        wavelength_nm: f64,
    },
    /// Distance from the last optical surface to the paraxial focus, in mm.
    BackFocus {
        /// Vacuum wavelength in nm.
        wavelength_nm: f64,
    },
    /// Distance in mm the chief ray's image point moves from the nominal one.
    Boresight {
        /// The field.
        field: Field,
        /// Vacuum wavelength in nm.
        wavelength_nm: f64,
    },
}

impl Metric {
    /// Whether a larger value is a better one.
    #[must_use]
    pub fn larger_is_better(&self) -> bool {
        matches!(self, Self::Mtf { .. })
    }
}

/// The rays every build is measured with. They are the same for all builds, so
/// a difference between two builds comes from their errors alone.
#[derive(Debug, Clone, PartialEq)]
pub struct MetricRays {
    /// Pupil points of spots and wavefronts.
    pub pupil: PupilPattern,
    /// How rays are aimed at the stop.
    pub aiming: AimingMode,
    /// Sampling of the MTF.
    pub mtf: SampledMtf,
}

impl Default for MetricRays {
    /// 128 pupil points spread over the disc. Rings would put a whole ring on
    /// the stop's rim, where a small error decides whether it is blocked, and
    /// the metric would jump from build to build.
    fn default() -> Self {
        Self {
            pupil: PupilPattern::Sobol { points: 128, seed: 0 },
            aiming: AimingMode::Paraxial,
            mtf: SampledMtf {
                points: 256,
                scrambles: 2,
                sequence: Sequence::Sobol,
            },
        }
    }
}

/// One measured value, and the share of its rays that reached the image.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Reading {
    pub(crate) value: f64,
    pub(crate) transmitted: f64,
}

impl MetricRays {
    /// Image point of the chief ray, which [`Metric::Boresight`] is measured from.
    pub(crate) fn chief(&self, metric: &Metric, system: &ResolvedSystem) -> Result<Option<Vec2>> {
        let Metric::Boresight { field, wavelength_nm } = metric else {
            return Ok(None);
        };
        let launcher = Launcher::new(system, *wavelength_nm)?.with_mode(self.aiming);
        let result = launcher.trace(*field, Pupil::on_axis())?;
        if matches!(result.blocked, Some(BlockReason::Unreachable { .. })) {
            return Err(Error::InvalidParameter(
                "the chief ray is unreachable: real aiming found no ray through the centre of the stop".into(),
            ));
        }
        let point = result
            .record_at_image(system)
            .filter(|_| result.blocked.is_none())
            .map(|record| Vec2::new(record.local.x, record.local.y));
        point
            .map(Some)
            .ok_or_else(|| Error::InvalidParameter("the chief ray does not reach the image".into()))
    }

    /// Measures one metric. `chief` is the nominal chief-ray point.
    pub(crate) fn measure(&self, metric: &Metric, system: &ResolvedSystem, chief: Option<Vec2>) -> Result<Reading> {
        let launcher = |wavelength_nm: f64| -> Result<Launcher<'_>> {
            Ok(Launcher::new(system, wavelength_nm)?.with_mode(self.aiming))
        };
        let no_rays = || Error::InvalidParameter("no ray reaches the image".into());
        let no_focus = || Error::InvalidParameter("the system has no single focus".into());
        let whole = |value: f64| Reading {
            value,
            transmitted: 1.0,
        };
        let reading = match metric {
            Metric::RmsSpot { field, wavelengths_nm } => {
                let (mut points, mut launched) = (Vec::new(), 0);
                for &wavelength_nm in wavelengths_nm {
                    let spot = SpotDiagram::compute_with(&launcher(wavelength_nm)?, *field, self.pupil)?;
                    launched += spot.points.len();
                    points.extend(spot.coordinates());
                }
                if points.is_empty() {
                    return Err(no_rays());
                }
                Reading {
                    value: statistics(&points).1,
                    transmitted: points.len() as f64 / launched as f64,
                }
            }
            Metric::RmsWavefront { field, wavelength_nm } => {
                let wavefront = Wavefront::compute_with(&launcher(*wavelength_nm)?, *field, self.pupil)?;
                Reading {
                    value: wavefront.rms_waves.ok_or_else(no_rays)?,
                    transmitted: wavefront.used() as f64 / wavefront.samples.len() as f64,
                }
            }
            Metric::Mtf {
                field,
                wavelength_nm,
                frequency_cpmm,
                direction,
            } => {
                let launcher = launcher(*wavelength_nm)?;
                let result = Mtf::geometric_sampled(&launcher, *field, &[*frequency_cpmm], &self.mtf)?;
                let first = |values: &[f64]| values.first().copied().ok_or_else(no_rays);
                let tangential = first(&result.mtf.tangential.values)?;
                let sagittal = first(&result.mtf.sagittal.values)?;
                Reading {
                    value: match direction {
                        MtfDirection::Tangential => tangential,
                        MtfDirection::Sagittal => sagittal,
                        MtfDirection::Lowest => tangential.min(sagittal),
                    },
                    transmitted: result.image_hits as f64 / (result.points * result.scrambles) as f64,
                }
            }
            Metric::FocalLength { wavelength_nm } => {
                let paraxial = ParaxialSystem::new(system, *wavelength_nm)?;
                whole(paraxial.efl().ok_or_else(no_focus)?)
            }
            Metric::BackFocus { wavelength_nm } => {
                let paraxial = ParaxialSystem::new(system, *wavelength_nm)?;
                whole(paraxial.bfl().ok_or_else(no_focus)?)
            }
            Metric::Boresight { .. } => {
                let point = self.chief(metric, system)?;
                whole(point.zip(chief).map(|(a, b)| (a - b).norm()).ok_or_else(no_rays)?)
            }
        };
        if reading.value.is_finite() {
            Ok(reading)
        } else {
            Err(Error::InvalidParameter(format!(
                "the metric is not a number: {metric:?}"
            )))
        }
    }
}

/// An adjustment made to every build before it is measured.
pub trait Compensator: fmt::Debug + Send + Sync {
    /// The adjusted system, and the size of the adjustment in mm.
    ///
    /// # Errors
    /// When the build cannot be adjusted. It then counts as a failed build.
    fn compensate(
        &self,
        nominal: &SequentialSystem,
        build: SequentialSystem,
        rays: &MetricRays,
    ) -> Result<(SequentialSystem, f64)>;
}

/// Leaves the image plane where the errors put it.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct NoCompensation;

impl Compensator for NoCompensation {
    fn compensate(
        &self,
        _nominal: &SequentialSystem,
        build: SequentialSystem,
        _rays: &MetricRays,
    ) -> Result<(SequentialSystem, f64)> {
        Ok((build, 0.0))
    }
}

/// Moves the image plane along the axis.
///
/// The reported adjustment is the change of the distance between the last
/// optical surface and the image, against the nominal system.
#[derive(Debug, Clone, PartialEq)]
pub enum BackFocus {
    /// Follows the paraxial focus, keeping any offset the nominal design has
    /// from it. The paraxial focus does not see irregularity.
    Paraxial {
        /// Vacuum wavelength in nm.
        wavelength_nm: f64,
    },
    /// Searches for the image position with the best value of a metric.
    Best {
        /// What to optimise: a spot, a wavefront or an MTF.
        metric: Metric,
        /// How far from the paraxial focus the search starts, in mm. It widens
        /// by itself when the best position lies further out.
        range_mm: f64,
    },
}

/// Points of the first scan of a focus search.
const SCAN: i32 = 4;
/// How often a scan may move on, with twice the step, before the search is given up.
const MAX_SCANS: usize = 10;
/// Final focus resolution as a fraction of the starting range.
const FOCUS_TOLERANCE: f64 = 1e-5;

/// The last optical row, the image row, and the signed distance between them.
fn image_space(system: &SequentialSystem) -> Result<(usize, usize, f64)> {
    let last = system.surfaces.iter().rposition(|surface| surface.role.is_optical());
    match (last, system.image_index()) {
        (Some(last), Some(image)) if last < image => {
            let distance = system.surfaces[last..image].iter().map(|s| s.thickness_mm).sum();
            Ok((last, image, distance))
        }
        _ => Err(Error::InvalidParameter(
            "refocusing needs an image plane behind the last optical surface".into(),
        )),
    }
}

fn focus(system: &SequentialSystem, wavelength_nm: f64) -> Result<f64> {
    let paraxial = ParaxialSystem::new(&system.resolve()?, wavelength_nm)?;
    paraxial
        .bfl()
        .or_else(|| Some(0.5 * (paraxial.bfl_x()? + paraxial.bfl_y()?)))
        .ok_or_else(|| Error::InvalidParameter("the system has no focus to follow".into()))
}

/// `system` with the gap in front of the image changed by `change_mm`.
fn moved(system: &SequentialSystem, image: usize, change_mm: f64) -> Result<SequentialSystem> {
    if change_mm == 0.0 {
        return Ok(system.clone());
    }
    let gap = system.surfaces[image - 1].thickness_mm + change_mm;
    Ok(system.try_perturbed(&[SurfacePerturbation::new(image - 1).with_thickness_mm(gap)])?)
}

/// The change of the image gap that keeps the image at its nominal offset from
/// the paraxial focus.
fn follow_focus(nominal: &SequentialSystem, build: &SequentialSystem, wavelength_nm: f64) -> Result<f64> {
    let (_, _, nominal_distance) = image_space(nominal)?;
    let (_, _, distance) = image_space(build)?;
    let shift = focus(build, wavelength_nm)? - focus(nominal, wavelength_nm)?;
    // After an odd number of mirrors the gaps run backwards.
    let direction = if nominal_distance < 0.0 { -1.0 } else { 1.0 };
    Ok((nominal_distance - distance) + direction * shift)
}

impl BackFocus {
    /// The best focus for `metric`, searched from ±0.1 mm.
    #[must_use]
    pub fn best(metric: Metric) -> Self {
        Self::Best { metric, range_mm: 0.1 }
    }
}

impl Compensator for BackFocus {
    fn compensate(
        &self,
        nominal: &SequentialSystem,
        build: SequentialSystem,
        rays: &MetricRays,
    ) -> Result<(SequentialSystem, f64)> {
        let (_, image, distance) = image_space(&build)?;
        let nominal_distance = image_space(nominal)?.2;
        let done = |change_mm: f64| -> Result<(SequentialSystem, f64)> {
            Ok((
                moved(&build, image, change_mm)?,
                distance + change_mm - nominal_distance,
            ))
        };
        match self {
            Self::Paraxial { wavelength_nm } => done(follow_focus(nominal, &build, *wavelength_nm)?),
            Self::Best { metric, range_mm } => {
                let wavelength_nm = match metric {
                    Metric::RmsSpot { wavelengths_nm, .. } => wavelengths_nm.first().copied(),
                    Metric::RmsWavefront { wavelength_nm, .. } | Metric::Mtf { wavelength_nm, .. } => {
                        Some(*wavelength_nm)
                    }
                    _ => None,
                };
                let Some(wavelength_nm) = wavelength_nm.filter(|_| *range_mm > 0.0 && range_mm.is_finite()) else {
                    return Err(Error::InvalidParameter(
                        "a focus search needs a spot, wavefront or MTF metric and a positive range".into(),
                    ));
                };
                let start = follow_focus(nominal, &build, wavelength_nm)?;
                let sign = if metric.larger_is_better() { -1.0 } else { 1.0 };
                let cost = |change_mm: f64| -> f64 {
                    moved(&build, image, change_mm)
                        .and_then(|system| rays.measure(metric, &system.resolve()?, None))
                        .map_or(f64::INFINITY, |reading| sign * reading.value)
                };
                done(minimise(cost, start, *range_mm)?)
            }
        }
    }
}

/// The lowest point of `cost` near `start`: a scan that walks until the lowest
/// sample is inside it, then a golden-section search around that sample.
fn minimise(cost: impl Fn(f64) -> f64, start: f64, range: f64) -> Result<f64> {
    let mut step = range / f64::from(SCAN);
    let mut centre = start;
    let mut bracket = None;
    for _ in 0..MAX_SCANS {
        let (best, lowest) =
            (-SCAN..=SCAN)
                .map(|i| (i, cost(centre + step * f64::from(i))))
                .fold(
                    (0, f64::INFINITY),
                    |best, sample| {
                        if sample.1 < best.1 { sample } else { best }
                    },
                );
        if lowest == f64::INFINITY {
            return Err(Error::InvalidParameter(
                "no image position in the focus range can be measured".into(),
            ));
        }
        centre += step * f64::from(best);
        if best.abs() < SCAN {
            bracket = Some((centre - step, centre + step));
            break;
        }
        step *= 2.0;
    }
    let (mut low, mut high) =
        bracket.ok_or_else(|| Error::InvalidParameter("the focus search found no best position".into()))?;
    let ratio = 0.5 * (5.0_f64.sqrt() - 1.0);
    let (mut left, mut right) = (high - ratio * (high - low), low + ratio * (high - low));
    let (mut at_left, mut at_right) = (cost(left), cost(right));
    while high - low > FOCUS_TOLERANCE * range {
        if at_left <= at_right {
            (high, right, at_right) = (right, left, at_left);
            left = high - ratio * (high - low);
            at_left = cost(left);
        } else {
            (low, left, at_left) = (left, right, at_right);
            right = low + ratio * (high - low);
            at_right = cost(right);
        }
    }
    Ok(0.5 * (low + high))
}

/// What to measure on every build, and what to adjust first.
#[derive(Debug, Clone)]
pub struct Evaluation {
    /// The figures to measure.
    pub metrics: Vec<Metric>,
    /// The adjustment before measuring.
    pub compensator: Arc<dyn Compensator>,
    /// The rays to measure with.
    pub rays: MetricRays,
}

/// One measured build.
#[derive(Debug, Clone, PartialEq)]
pub struct Measured {
    /// One value per metric.
    pub values: Vec<f64>,
    /// The compensator's adjustment in mm.
    pub adjustment_mm: f64,
    /// The smallest share of launched rays that reached the image, over the
    /// metrics that trace a pupil.
    pub transmitted: f64,
}

/// An evaluation with its nominal reference worked out.
#[derive(Debug, Clone)]
pub(crate) struct Prepared {
    evaluation: Evaluation,
    chiefs: Vec<Option<Vec2>>,
    pub(crate) nominal: Measured,
}

impl Evaluation {
    /// Measures `metrics` after refocusing to the paraxial focus at
    /// `wavelength_nm`.
    #[must_use]
    pub fn new(metrics: Vec<Metric>, wavelength_nm: f64) -> Self {
        Self {
            metrics,
            compensator: Arc::new(BackFocus::Paraxial { wavelength_nm }),
            rays: MetricRays::default(),
        }
    }

    /// The same measurement with another compensator.
    #[must_use]
    pub fn with_compensator(mut self, compensator: impl Compensator + 'static) -> Self {
        self.compensator = Arc::new(compensator);
        self
    }

    /// Measures one system by itself, as its own nominal. A boresight is then
    /// zero.
    ///
    /// # Errors
    /// When there is no metric, or one that cannot be measured.
    pub fn measure(&self, system: &SequentialSystem) -> Result<Measured> {
        Ok(self.prepare(system)?.nominal)
    }

    pub(crate) fn prepare(&self, nominal: &SequentialSystem) -> Result<Prepared> {
        if self.metrics.is_empty() {
            return Err(Error::InvalidParameter(
                "a tolerance analysis needs at least one metric".into(),
            ));
        }
        let (system, _) = self.compensator.compensate(nominal, nominal.clone(), &self.rays)?;
        let resolved = system.resolve()?;
        let chiefs = self
            .metrics
            .iter()
            .map(|metric| self.rays.chief(metric, &resolved))
            .collect::<Result<Vec<_>>>()?;
        let mut prepared = Prepared {
            evaluation: self.clone(),
            chiefs,
            nominal: Measured {
                values: Vec::new(),
                adjustment_mm: 0.0,
                transmitted: 1.0,
            },
        };
        prepared.nominal = prepared.measure(nominal, nominal.clone())?;
        Ok(prepared)
    }
}

impl Prepared {
    pub(crate) fn measure(&self, nominal: &SequentialSystem, build: SequentialSystem) -> Result<Measured> {
        let Evaluation {
            metrics,
            compensator,
            rays,
        } = &self.evaluation;
        let (system, adjustment_mm) = compensator.compensate(nominal, build, rays)?;
        let resolved = system.resolve()?;
        let mut measured = Measured {
            values: Vec::with_capacity(metrics.len()),
            adjustment_mm,
            transmitted: 1.0,
        };
        for (metric, chief) in metrics.iter().zip(&self.chiefs) {
            let reading = rays.measure(metric, &resolved, *chief)?;
            measured.values.push(reading.value);
            measured.transmitted = measured.transmitted.min(reading.transmitted);
        }
        Ok(measured)
    }
}
