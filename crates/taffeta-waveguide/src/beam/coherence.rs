//! Coherent and partially coherent detector-cell summation for M1 beams.
//!
//! [`BeamTracer::trace_field_with_phase`](crate::BeamTracer::trace_field_with_phase)
//! gives each detector footprint an affine optical path and the world-frame
//! complex field. This module turns a sequence of such traces into a detector
//! cell map in one of three opt-in [`CoherenceMode`]s:
//!
//! - [`CoherenceMode::Incoherent`] (the default): add powers cell by cell,
//!   bit-identical to [`beam::eyebox::cell_map`](crate::beam::eyebox::cell_map).
//! - [`CoherenceMode::Coherent`]: sum the complex Jones fields per detector
//!   cell, including the phase `exp(i 2π OPL / λ)` carried by each path.
//! - [`CoherenceMode::PartiallyCoherent`]: weight each pair of paths by the
//!   spectral degree of coherence of a Gaussian line of the given FWHM width.
//!
//! # Incoherence boundaries
//!
//! Fields from different vacuum wavelengths, different source points, or
//! independent (for example the two orthogonal states of unpolarized) launch
//! polarization states never interfere. [`CoherenceDetector::accumulate`]
//! takes a `source_point` and a `polarization_state` tag, and the trace's own
//! wavelength is part of the isolation key. Only beams with all three keys
//! equal can contribute a cross term; every other pair adds only its powers.
//!
//! # What is stored
//!
//! In the coherent modes each cell holds one 2×2 coherency matrix. A deposit
//! adds the new beams' own powers and their interference with each other and
//! with the beams kept under the same key, so earlier work is never repeated.
//! [`CoherenceDetector::accumulate`] has to keep its beams, because a later call
//! may use the same key. [`CoherenceDetector::accumulate_complete_group`] takes
//! everything belonging to one source point and polarization state at once and
//! keeps nothing but the keys, so its memory does not grow with the beams.
//!
//! # Detector frame and normalization
//!
//! Each beam's world-frame field is rotated into the detector's local `(x, y)`
//! transverse pair with the same inverse-shortest-rotation convention as
//! [`Eyebox::stokes_map`](crate::Eyebox::stokes_map). A beam of power `P`
//! covering detector footprint area `A` contributes the field density
//! `E / sqrt(A)` (with `|E|² = P`), so integrating `|E|²` over a cell gives the
//! same energy as the incoherent polygon deposit and leaves interference
//! energy conserved on average over a fringe.
//!
//! # Flat detectors only
//!
//! A footprint is a polygon in the detector's plane, and its optical path is linear
//! there. On a curved detector neither holds: the border is a curve, and the path
//! follows the sag, which bends the phase by many turns within one cell. Such a
//! detector is refused in every mode.
//!
//! # Projecting sensor
//!
//! By default a beam's field is *rotated* into the detector plane and keeps all
//! of its power. That answers "what arrives", but it gives crossing p-polarized
//! beams too much fringe contrast. [`CoherenceDetector::with_sensor`] makes the
//! detector a flat [`ProjectingSensor`] instead: each beam's field passes the
//! sensor's response, the projection on the detector plane and the square root
//! of the obliquity factor *before* the fields are summed.
//!
//! - [`energy_map`](CoherenceDetector::energy_map) and
//!   [`stokes_map`](CoherenceDetector::stokes_map) are the exposure in front of
//!   the analyzers. [`signal_map`](CoherenceDetector::signal_map) applies each
//!   cell's analyzer, and [`channel`](CoherenceDetector::channel) any other one.
//! - The sensor's axes are the detector's own `(x, y)` from either side. For
//!   normal arrival along local `+z` the rotated frame above agrees. For arrival
//!   along `−z` it is `(x, −y)`, so `S₂` and `S₃` change sign with a sensor.
//!   Without a sensor, beams arriving from opposite sides are therefore summed
//!   in different axes, and only a sensor gives their interference correctly.
//! - [`ledger`](CoherenceDetector::ledger) books every loss, and the energy that
//!   interference moved into or out of the map. See [`CoherenceLedger`].
//!
//! # Cell integration
//!
//! Diagonal (power) terms use the exact polygon-rectangle overlap area, as
//! `cell_map` does. A pair's cross term is integrated over the exact polygon
//! intersection of the two footprints with the cell. The optical-path difference
//! of two plane waves is linear there, so its phase is integrated exactly too,
//! whether a cell holds a small part of a fringe or many fringes:
//!
//! - in [`CoherenceMode::Coherent`] by a closed form over the polygon's edges,
//!   or by a power series where that form would cancel;
//! - in [`CoherenceMode::PartiallyCoherent`] by Gauss-Legendre quadrature along
//!   the path gradient, converged to round-off. Paths beyond nine coherence
//!   lengths are left out. Their weight is below `2.6e-18`. The cost grows with
//!   the number of fringes inside that window.
//!
//! The total energy therefore does not depend on the cell size. What remains is
//! the round-off of the path difference itself: one unit in the last place of a
//! path difference of 1 mm is `3e-12` rad at 500 nm.

use core::borrow::Borrow;
use core::ops::Range;
use std::collections::{BTreeMap, HashMap};

use taffeta_core::fresnel::Index;
use taffeta_core::polarization::{Stokes, dot_real};

use crate::beam::DetectorBeamPhase;
use crate::beam::PhasedBeamResult;
use crate::beam::decay::Decay;
use crate::beam::poly::{MIN_AREA, Poly2, intersect_shapes};
use crate::error::{Error, Result, positive};
use crate::eyebox::detector_axes;
use crate::scene::{Rehit, Scene};
use crate::sensor::{Analyzer, ProjectingSensor, SensorLedger, plain_detector};

#[cfg(test)]
mod oracle;

/// FWHM-to-standard-deviation factor for a Gaussian, `1 / (2 sqrt(2 ln 2))`.
const FWHM_TO_SIGMA: f64 = 0.424_660_900_144_009_53;

/// How a [`CoherenceDetector`] sums fields deposited into its detector cells.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum CoherenceMode {
    /// Incoherent power summation. This is the default and matches
    /// [`beam::eyebox::cell_map`](crate::beam::eyebox::cell_map) bit for bit.
    #[default]
    Incoherent,
    /// Sum complex Jones fields within each `(wavelength, source point,
    /// polarization state)` group, carrying each path's optical path.
    Coherent,
    /// Like [`Self::Coherent`], with each pair weighted by the Gaussian
    /// spectral degree of coherence of a line whose FWHM spectral width is
    /// `spectral_width_nm` (in nm). The width is converted to wavenumber with
    /// the narrowband relation `Δ(1/λ) = Δλ / λ²`; the envelope is
    /// `exp(-2 π² σ_ν̃² ΔOPL²)` with
    /// `σ_ν̃ = (Δλ / λ²) / (2 sqrt(2 ln 2))`. As the width tends to zero this
    /// approaches [`Self::Coherent`]; an unbounded width approaches
    /// [`Self::Incoherent`] for any non-zero path difference.
    PartiallyCoherent {
        /// FWHM spectral width of the Gaussian line in nm (`> 0` and finite).
        spectral_width_nm: f64,
    },
}

impl CoherenceMode {
    /// Constructs a [`CoherenceMode::PartiallyCoherent`] mode, validating the
    /// spectral width.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `spectral_width_nm` is not positive and
    /// finite.
    pub fn partially_coherent(spectral_width_nm: f64) -> Result<Self> {
        if !(spectral_width_nm.is_finite() && spectral_width_nm > 0.0) {
            return Err(Error::InvalidParameter(format!(
                "partial-coherence spectral width must be positive and finite, got {spectral_width_nm}"
            )));
        }
        Ok(Self::PartiallyCoherent { spectral_width_nm })
    }

    fn validate(self) -> Result<Self> {
        match self {
            Self::PartiallyCoherent { spectral_width_nm } => Self::partially_coherent(spectral_width_nm),
            other => Ok(other),
        }
    }
}

/// Magnitude of the Gaussian spectral degree of coherence after removing the
/// central carrier phase, `|μ(ΔL)|`.
///
/// For a line of Gaussian FWHM `spectral_width_nm` centred at
/// `wavelength_nm`, the coherence length in the
/// `exp(-ΔL² / (2 L_c²))` convention is
/// `L_c = sqrt(2 ln 2) / π · λ² / Δλ` (see
/// [`gaussian_coherence_length_mm`]). Zero width returns `1` (the coherent
/// limit); infinite width returns `0` for any non-zero `delta_opl_mm`.
#[must_use]
pub fn gaussian_coherence_weight(delta_opl_mm: f64, wavelength_nm: f64, spectral_width_nm: f64) -> f64 {
    if !(wavelength_nm.is_finite() && wavelength_nm > 0.0 && spectral_width_nm >= 0.0) || delta_opl_mm.is_nan() {
        return f64::NAN;
    }
    if spectral_width_nm == 0.0 || delta_opl_mm == 0.0 {
        return 1.0;
    }
    if spectral_width_nm.is_infinite() || delta_opl_mm.is_infinite() {
        return 0.0;
    }
    let phase_sigma = (core::f64::consts::TAU * FWHM_TO_SIGMA)
        * (delta_opl_mm / (wavelength_nm * 1e-6))
        * (spectral_width_nm / wavelength_nm);
    (-0.5 * phase_sigma.powi(2)).exp()
}

/// Gaussian coherence length in mm, `L_c = sqrt(2 ln 2) / π · λ² / Δλ`, in the
/// convention `|μ(ΔL)| = exp(-ΔL² / (2 L_c²))`.
///
/// `wavelength_nm` is the centre wavelength and `spectral_width_nm` the
/// Gaussian FWHM width, both in nm. A zero width returns infinity.
#[must_use]
pub fn gaussian_coherence_length_mm(wavelength_nm: f64, spectral_width_nm: f64) -> f64 {
    if spectral_width_nm == 0.0 {
        return f64::INFINITY;
    }
    if !(wavelength_nm.is_finite() && wavelength_nm > 0.0 && spectral_width_nm.is_finite() && spectral_width_nm > 0.0) {
        return f64::NAN;
    }
    let lambda_mm = wavelength_nm * 1e-6;
    let width_mm = spectral_width_nm * 1e-6;
    (2.0 * 2.0_f64.ln()).sqrt() / core::f64::consts::PI * lambda_mm * lambda_mm / width_mm
}

/// Isolation key of one independently phased source point, wavelength and
/// launch polarization state.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct TraceKey {
    wavelength_bits: u64,
    source_point: usize,
    polarization_state: usize,
}

/// What the detector remembers about one key.
#[derive(Debug, Clone)]
enum Group {
    /// Fed by [`CoherenceDetector::accumulate`]: later calls may add to it, so
    /// its beams are kept. Incoherent deposits keep none.
    Open(Vec<FieldBeam>),
    /// Fed by [`CoherenceDetector::accumulate_complete_group`]: closed.
    Completed,
}

/// One detector footprint prepared for coherent summation.
#[derive(Debug, Clone)]
struct FieldBeam {
    polygon: Poly2,
    /// Complex field density in the detector frame, `E / sqrt(A)`; where the
    /// power falls off, its value at the brightest point.
    density: [Index; 2],
    /// How the power falls off across the beam.
    decay: Decay,
    phase: DetectorBeamPhase,
}

/// One detector footprint prepared for incoherent summation.
#[derive(Debug, Clone)]
struct PowerBeam {
    polygon: Poly2,
    /// How the power falls off across the beam.
    decay: Decay,
    /// The integral of `decay`; the area of a uniform beam.
    measure: f64,
    /// Power per area, where the beam is brightest.
    density: f64,
    /// Stokes vector of the whole beam in the detector frame.
    stokes: Option<Stokes>,
}

/// The footprints of one or more traces, ready to deposit without failing.
#[derive(Debug)]
struct Prepared {
    beams: PreparedBeams,
    /// Power booked before the cells are reached; used with a sensor only.
    booked: SensorLedger,
}

#[derive(Debug)]
enum PreparedBeams {
    Power(Vec<PowerBeam>),
    Field(Vec<FieldBeam>),
}

/// Where the power sent to a [`CoherenceDetector`] with a sensor went.
///
/// Response, projection, obliquity and the part outside the map are booked per
/// beam, before beams are summed. Interference then moves energy between cells,
/// and into or out of the map, so the exposed energy of the cells is not the sum
/// of the beams' powers. [`Self::interference`] is that difference, taken in
/// front of the analyzers. The analyzer loss and the recorded signal are read
/// from the summed cells, interference included.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct CoherenceLedger {
    /// The same destinations as in a [`SensorMap`](crate::SensorMap).
    pub power: SensorLedger,
    /// Energy that interference added to all cells together. Negative where it
    /// is mostly destructive, and zero in [`CoherenceMode::Incoherent`]. It
    /// tends to zero when the map holds many whole fringes.
    pub interference: f64,
}

impl CoherenceLedger {
    /// The sum of every destination less the interference energy; equal to the
    /// incident power to round-off.
    #[must_use]
    pub fn accounted(&self) -> f64 {
        self.power.accounted() - self.interference
    }
}

/// The Hermitian 2×2 coherency matrix `Σ E E†` of one cell.
#[derive(Debug, Clone, Copy, Default)]
struct Coherency {
    xx: f64,
    yy: f64,
    xy: Index,
}

impl Coherency {
    /// Adds `e ⊗ e† · area`.
    fn add_power(&mut self, e: &[Index; 2], area: f64) {
        self.xx += e[0].norm_sqr() * area;
        self.yy += e[1].norm_sqr() * area;
        self.xy += e[0] * e[1].conj() * area;
    }

    /// Adds `a ⊗ b† · factor` and its Hermitian conjugate. Returns the energy
    /// this adds.
    fn add_cross(&mut self, a: &[Index; 2], b: &[Index; 2], factor: Index) -> f64 {
        let xx = 2.0 * (a[0] * b[0].conj() * factor).re;
        let yy = 2.0 * (a[1] * b[1].conj() * factor).re;
        self.xx += xx;
        self.yy += yy;
        self.xy += a[0] * b[1].conj() * factor + b[0] * a[1].conj() * factor.conj();
        xx + yy
    }

    fn add(&mut self, other: &Self) {
        self.xx += other.xx;
        self.yy += other.yy;
        self.xy += other.xy;
    }

    fn stokes(&self) -> Stokes {
        Stokes {
            s0: self.xx + self.yy,
            s1: self.xx - self.yy,
            s2: 2.0 * self.xy.re,
            s3: -2.0 * self.xy.im,
        }
    }
}

/// Detector-cell accumulator with opt-in coherent or partially coherent Jones
/// summation.
///
/// Feed it one [`PhasedBeamResult`] per independently phased source point,
/// wavelength and launch polarization state. The map contains the sum over all
/// deposited groups: fields interfere only inside a group with equal
/// `source_point`, equal `polarization_state` and identical wavelength.
#[derive(Debug, Clone)]
pub struct CoherenceDetector {
    detector: usize,
    bins_x: usize,
    bins_y: usize,
    extent_x_mm: (f64, f64),
    extent_y_mm: (f64, f64),
    mode: CoherenceMode,
    energy: Vec<f64>,
    stokes: Vec<Stokes>,
    /// Cell coherency matrices; empty in incoherent mode.
    coherency: Vec<Coherency>,
    groups: HashMap<TraceKey, Group>,
    sensor: Option<ProjectingSensor>,
    /// Per-beam bookings of the sensor. The entries read from the cells,
    /// `recorded` and `analyzer_loss`, stay zero here.
    booked: SensorLedger,
    /// Energy added by all cross terms.
    interference: f64,
}

impl CoherenceDetector {
    /// An accumulator for one detector surface and rectangular cell grid.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if a bin count is zero, an extent is empty
    /// or not finite, or a partial-coherence spectral width is invalid.
    pub fn new(
        detector: usize,
        bins_x: usize,
        bins_y: usize,
        extent_x_mm: (f64, f64),
        extent_y_mm: (f64, f64),
        mode: CoherenceMode,
    ) -> Result<Self> {
        if bins_x == 0 || bins_y == 0 {
            return Err(Error::InvalidParameter(
                "coherence detector needs at least one bin per axis".into(),
            ));
        }
        positive(extent_x_mm.1 - extent_x_mm.0, "coherence detector x extent")?;
        positive(extent_y_mm.1 - extent_y_mm.0, "coherence detector y extent")?;
        if !(extent_x_mm.0.is_finite()
            && extent_x_mm.1.is_finite()
            && extent_y_mm.0.is_finite()
            && extent_y_mm.1.is_finite())
        {
            return Err(Error::InvalidParameter(
                "coherence detector extent must be finite".into(),
            ));
        }
        let mode = mode.validate()?;
        let cells = bins_x
            .checked_mul(bins_y)
            .filter(|&cells| cells <= isize::MAX as usize / size_of::<Stokes>())
            .ok_or_else(|| Error::InvalidParameter("coherence detector grid is too large".into()))?;
        Ok(Self {
            detector,
            bins_x,
            bins_y,
            extent_x_mm,
            extent_y_mm,
            mode,
            energy: vec![0.0; cells],
            stokes: vec![Stokes::default(); cells],
            coherency: if mode == CoherenceMode::Incoherent {
                Vec::new()
            } else {
                vec![Coherency::default(); cells]
            },
            groups: HashMap::new(),
            sensor: None,
            booked: SensorLedger::default(),
            interference: 0.0,
        })
    }

    /// Reads the detector as a flat [`ProjectingSensor`].
    ///
    /// Each beam's field passes the sensor's response, the projection on the
    /// detector plane and the obliquity factor before it is summed with others.
    /// This works in every [`CoherenceMode`]. See the
    /// [module documentation](self) for the axes and for what each map holds.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] after the first deposit: the angles of beams
    /// already summed are lost.
    pub fn with_sensor(mut self, sensor: ProjectingSensor) -> Result<Self> {
        if !self.groups.is_empty() {
            return Err(Error::InvalidParameter(
                "a coherence detector's sensor must be set before the first deposit".into(),
            ));
        }
        self.sensor = Some(sensor);
        Ok(self)
    }

    /// The sensor model, if one was set.
    #[must_use]
    pub fn sensor(&self) -> Option<&ProjectingSensor> {
        self.sensor.as_ref()
    }

    /// The summation mode.
    #[must_use]
    pub fn mode(&self) -> CoherenceMode {
        self.mode
    }

    /// Surface id of the detector in the scene.
    #[must_use]
    pub fn detector(&self) -> usize {
        self.detector
    }

    /// Number of cells along detector local `x`.
    #[must_use]
    pub fn bins_x(&self) -> usize {
        self.bins_x
    }

    /// Number of cells along detector local `y`.
    #[must_use]
    pub fn bins_y(&self) -> usize {
        self.bins_y
    }

    /// Detector-local `x` extent `[min, max]` in mm.
    #[must_use]
    pub fn extent_x_mm(&self) -> (f64, f64) {
        self.extent_x_mm
    }

    /// Detector-local `y` extent `[min, max]` in mm.
    #[must_use]
    pub fn extent_y_mm(&self) -> (f64, f64) {
        self.extent_y_mm
    }

    /// Deposits one phase-resolved trace.
    ///
    /// `source_point` and `polarization_state` are the caller's isolation tags.
    /// Traces with different tags, or different wavelengths, add their powers
    /// but never their fields. The wavelength tag is `trace.wavelength_nm()`.
    /// When multiple launches share a key, supply their Jones fields with the
    /// relative phase at their launch reference vertices.
    ///
    /// Calls may use their keys in any order; every pair of beams with equal
    /// keys interferes. In the coherent modes the beams are kept for that. Use
    /// [`Self::accumulate_complete_group`] when no later call needs them.
    ///
    /// For [`CoherenceMode::Incoherent`] each energy cell is updated with the
    /// exact arithmetic of [`beam::eyebox::cell_map`](crate::beam::eyebox::cell_map).
    ///
    /// The detector is unchanged on an error.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the detector surface id is not in the
    /// scene or is curved, if a coherent/partially coherent deposit receives a beam
    /// without a complex field, or if the key belongs to a completed group.
    /// With a sensor, also if the surface is not a plain planar detector, a beam
    /// has no field, or [`ProjectingSensor::expose`] refuses it.
    pub fn accumulate(
        &mut self,
        scene: &Scene,
        trace: &PhasedBeamResult,
        source_point: usize,
        polarization_state: usize,
    ) -> Result<()> {
        let key = TraceKey {
            wavelength_bits: trace.wavelength_nm().to_bits(),
            source_point,
            polarization_state,
        };
        if matches!(self.groups.get(&key), Some(Group::Completed)) {
            return Err(completed_key_error(&key));
        }
        let mut prepared = self.nothing_prepared();
        self.prepare(scene, trace, &mut prepared)?;

        let mut kept = match self.groups.remove(&key) {
            Some(Group::Open(beams)) => beams,
            _ => Vec::new(),
        };
        self.deposit(&kept, &prepared, trace.wavelength_nm());
        if let PreparedBeams::Field(new) = prepared.beams {
            kept.extend(new);
        }
        self.groups.insert(key, Group::Open(kept));
        Ok(())
    }

    /// Deposits everything that belongs to one source point and one
    /// polarization state, and keeps none of its beams.
    ///
    /// The map gains exactly what one [`Self::accumulate`] call per trace would
    /// add. Traces of different wavelengths may be mixed; they do not interfere.
    /// `traces` may yield references, or owned results traced on the fly, which
    /// are then dropped one by one. An empty group does nothing.
    ///
    /// Each `(wavelength, source_point, polarization_state)` key in the group is
    /// closed by this call. A closed key cannot be used again, because the
    /// interference with its dropped beams would be missing.
    ///
    /// The detector is unchanged on an error.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if a key was already used, by either deposit
    /// method and in any mode, and for the reasons [`Self::accumulate`] gives.
    pub fn accumulate_complete_group<I>(
        &mut self,
        scene: &Scene,
        traces: I,
        source_point: usize,
        polarization_state: usize,
    ) -> Result<()>
    where
        I: IntoIterator,
        I::Item: Borrow<PhasedBeamResult>,
    {
        // Ordered, so the additions do not depend on a hash seed.
        let mut by_wavelength: BTreeMap<u64, Prepared> = BTreeMap::new();
        for trace in traces {
            let trace = trace.borrow();
            let key = TraceKey {
                wavelength_bits: trace.wavelength_nm().to_bits(),
                source_point,
                polarization_state,
            };
            match self.groups.get(&key) {
                Some(Group::Completed) => return Err(completed_key_error(&key)),
                Some(Group::Open(_)) => {
                    return Err(Error::InvalidParameter(format!(
                        "{key} was already deposited by accumulate, so it cannot be completed as a group"
                    )));
                }
                None => {}
            }
            let prepared = by_wavelength
                .entry(key.wavelength_bits)
                .or_insert_with(|| self.nothing_prepared());
            self.prepare(scene, trace, prepared)?;
        }
        for (wavelength_bits, prepared) in by_wavelength {
            self.deposit(&[], &prepared, f64::from_bits(wavelength_bits));
            self.groups.insert(
                TraceKey {
                    wavelength_bits,
                    source_point,
                    polarization_state,
                },
                Group::Completed,
            );
        }
        Ok(())
    }

    /// Number of beams kept for interference with later calls.
    #[must_use]
    pub fn kept_beams(&self) -> usize {
        self.open_groups().map(Vec::len).sum()
    }

    /// Bytes held by the kept beams, their polygons included.
    ///
    /// The cell maps and the remembered keys are not counted.
    #[must_use]
    pub fn kept_bytes(&self) -> usize {
        self.open_groups()
            .map(|beams| {
                beams.capacity() * size_of::<FieldBeam>() + beams.iter().map(|beam| beam.polygon_bytes()).sum::<usize>()
            })
            .sum()
    }

    fn open_groups(&self) -> impl Iterator<Item = &Vec<FieldBeam>> {
        self.groups.values().filter_map(|group| match group {
            Group::Open(beams) => Some(beams),
            Group::Completed => None,
        })
    }

    fn nothing_prepared(&self) -> Prepared {
        Prepared {
            beams: if self.mode == CoherenceMode::Incoherent {
                PreparedBeams::Power(Vec::new())
            } else {
                PreparedBeams::Field(Vec::new())
            },
            booked: SensorLedger::default(),
        }
    }

    /// Appends the trace's footprints on this detector to `out`. Everything
    /// that can fail happens here, before the maps are touched.
    fn prepare(&self, scene: &Scene, trace: &PhasedBeamResult, out: &mut Prepared) -> Result<()> {
        let Some(detector_surface) = scene.surface(self.detector) else {
            return Err(Error::InvalidParameter(format!("no surface with id {}", self.detector)));
        };
        if self.sensor.is_some() {
            plain_detector(scene, self.detector)?;
        } else if Rehit::of(&detector_surface.surface) != Rehit::Never {
            return Err(Error::InvalidParameter(format!(
                "detector {} is curved; polygon beams can only be summed on a flat one",
                self.detector
            )));
        }
        let frame = &detector_surface.surface.frame;
        for (beam, phase) in trace.detector_beams() {
            if beam.surface != self.detector || beam.power <= 0.0 {
                continue;
            }
            let Some(polygon) = Poly2::with_holes(beam.polygon.clone(), beam.holes.clone()) else {
                continue;
            };
            let area = polygon.area();
            if area <= MIN_AREA {
                continue;
            }
            let decay = Decay::on(&polygon, beam.slope);
            let measure = decay.measure(&polygon);
            if measure <= 0.0 {
                continue;
            }
            // The whole beam's field in the detector axes and its power: rotated
            // into the detector frame, or as the sensor is exposed to it.
            let (plane, power) = if let Some(sensor) = &self.sensor {
                let Some(field) = beam.field.as_ref() else {
                    return Err(Error::InvalidParameter(
                        "a projecting sensor needs polarized beams; use a polarized trace".into(),
                    ));
                };
                let direction = phase.incident_direction();
                let front = direction.dot(&frame.axis()) > 0.0;
                let (n1, _) = detector_surface.media(front, trace.wavelength_nm());
                let exposure = sensor.expose(frame, field, direction, n1, trace.wavelength_nm())?;
                if exposure.incident <= 0.0 {
                    continue;
                }
                let share = beam.power / exposure.incident;
                let scale = share.sqrt();
                let exposed = exposure.field.intensity() * share;
                let [x0, x1] = [self.extent_x_mm.0, self.extent_x_mm.1];
                let [y0, y1] = [self.extent_y_mm.0, self.extent_y_mm.1];
                let missed = (measure - decay.rect_measure(&polygon, x0, x1, y0, y1)).max(0.0) / measure;
                let booked = &mut out.booked;
                booked.incident += beam.power;
                booked.response_loss += exposure.response_loss * share;
                booked.projected_away += exposure.projected_away * share;
                booked.obliquity_loss += exposure.obliquity_loss * share;
                booked.outside += exposed * missed;
                (Some([exposure.field.ex * scale, exposure.field.ey * scale]), exposed)
            } else {
                let plane = beam.field.as_ref().and_then(|field| {
                    let field_power: f64 = field.iter().map(|z| z.norm_sqr()).sum();
                    (field_power > 0.0).then(|| {
                        let (x_hat, y_hat) = detector_axes(frame, phase.incident_direction());
                        let scale = (beam.power / field_power).sqrt();
                        [dot_real(field, &x_hat) * scale, dot_real(field, &y_hat) * scale]
                    })
                });
                (plane, beam.power)
            };
            match &mut out.beams {
                PreparedBeams::Power(beams) => beams.push(PowerBeam {
                    polygon,
                    decay,
                    measure,
                    density: power / measure,
                    stokes: plane.map(|[x, y]| Stokes::from_sp(x, y)),
                }),
                PreparedBeams::Field(beams) => {
                    if beam.field.is_none() {
                        return Err(Error::InvalidParameter(
                            "coherent summation requires a polarized trace with detector fields".into(),
                        ));
                    }
                    let Some([x, y]) = plane else {
                        continue;
                    };
                    let per_area = 1.0 / measure.sqrt();
                    beams.push(FieldBeam {
                        polygon,
                        density: [x * per_area, y * per_area],
                        decay,
                        phase: *phase,
                    });
                }
            }
        }
        Ok(())
    }

    fn deposit(&mut self, kept: &[FieldBeam], prepared: &Prepared, wavelength_nm: f64) {
        let (total, new) = (&mut self.booked, &prepared.booked);
        total.incident += new.incident;
        total.response_loss += new.response_loss;
        total.projected_away += new.projected_away;
        total.obliquity_loss += new.obliquity_loss;
        total.outside += new.outside;
        match &prepared.beams {
            PreparedBeams::Power(beams) => self.deposit_powers(beams),
            PreparedBeams::Field(beams) => self.deposit_fields(kept, beams, wavelength_nm),
        }
    }

    /// Cell pitch in mm.
    fn pitch(&self) -> (f64, f64) {
        #[allow(clippy::cast_precision_loss)]
        let dx = (self.extent_x_mm.1 - self.extent_x_mm.0) / self.bins_x as f64;
        #[allow(clippy::cast_precision_loss)]
        let dy = (self.extent_y_mm.1 - self.extent_y_mm.0) / self.bins_y as f64;
        (dx, dy)
    }

    /// Incoherent deposit: bit-identical energy arithmetic to `cell_map`, plus
    /// the diagonal common-frame Stokes map.
    fn deposit_powers(&mut self, beams: &[PowerBeam]) {
        let nx = self.bins_x;
        let ny = self.bins_y;
        let (dx, dy) = self.pitch();
        let inv_dx = 1.0 / dx;
        let inv_dy = 1.0 / dy;

        for beam in beams {
            let [bx0, bx1, by0, by1] = beam.polygon.bbox();
            if bx1 <= self.extent_x_mm.0
                || bx0 >= self.extent_x_mm.1
                || by1 <= self.extent_y_mm.0
                || by0 >= self.extent_y_mm.1
            {
                continue;
            }
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let ix_start = (((bx0 - self.extent_x_mm.0) * inv_dx).floor().max(0.0) as usize).min(nx);
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let ix_end = (((bx1 - self.extent_x_mm.0) * inv_dx).ceil().max(0.0) as usize).min(nx);
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let iy_start = (((by0 - self.extent_y_mm.0) * inv_dy).floor().max(0.0) as usize).min(ny);
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let iy_end = (((by1 - self.extent_y_mm.0) * inv_dy).ceil().max(0.0) as usize).min(ny);

            for iy in iy_start..iy_end {
                #[allow(clippy::cast_precision_loss)]
                let cy0 = self.extent_y_mm.0 + iy as f64 * dy;
                let cy1 = cy0 + dy;
                let row = iy * nx;
                for ix in ix_start..ix_end {
                    #[allow(clippy::cast_precision_loss)]
                    let cx0 = self.extent_x_mm.0 + ix as f64 * dx;
                    let cx1 = cx0 + dx;
                    let overlap = beam.decay.rect_measure(&beam.polygon, cx0, cx1, cy0, cy1);
                    if overlap > 0.0 {
                        let idx = row + ix;
                        self.energy[idx] += beam.density * overlap;
                        if let Some(stokes) = beam.stokes {
                            let weight = overlap / beam.measure;
                            self.stokes[idx].s0 += stokes.s0 * weight;
                            self.stokes[idx].s1 += stokes.s1 * weight;
                            self.stokes[idx].s2 += stokes.s2 * weight;
                            self.stokes[idx].s3 += stokes.s3 * weight;
                        }
                    }
                }
            }
        }
    }

    /// Adds the powers of the `new` beams and their interference with each
    /// other and with the `kept` beams of the same key.
    fn deposit_fields(&mut self, kept: &[FieldBeam], new: &[FieldBeam], wavelength_nm: f64) {
        let (dx, dy) = self.pitch();
        let placed = |beams: &[FieldBeam]| -> Vec<(usize, Range<usize>, Range<usize>)> {
            let ranges = beams.iter().enumerate().map(|(index, beam)| {
                let [x0, x1, y0, y1] = beam.polygon.bbox();
                (
                    index,
                    cell_range(x0, x1, self.extent_x_mm.0, dx, self.bins_x),
                    cell_range(y0, y1, self.extent_y_mm.0, dy, self.bins_y),
                )
            });
            ranges.filter(|(_, xs, ys)| !xs.is_empty() && !ys.is_empty()).collect()
        };
        let new_ranges = placed(new);
        let kept_ranges = placed(kept);
        let (Some(first_row), Some(last_row)) = (
            new_ranges.iter().map(|(_, _, ys)| ys.start).min(),
            new_ranges.iter().map(|(_, _, ys)| ys.end).max(),
        ) else {
            return;
        };

        let mut new_in_row: Vec<(usize, &Range<usize>)> = Vec::new();
        let mut kept_in_row: Vec<(usize, &Range<usize>)> = Vec::new();
        for iy in first_row..last_row {
            new_in_row.clear();
            new_in_row.extend(in_row(&new_ranges, iy));
            let (Some(first), Some(last)) = (
                new_in_row.iter().map(|(_, xs)| xs.start).min(),
                new_in_row.iter().map(|(_, xs)| xs.end).max(),
            ) else {
                continue;
            };
            kept_in_row.clear();
            kept_in_row.extend(in_row(&kept_ranges, iy));
            #[allow(clippy::cast_precision_loss)]
            let y0 = self.extent_y_mm.0 + iy as f64 * dy;
            let y1 = y0 + dy;

            for ix in first..last {
                #[allow(clippy::cast_precision_loss)]
                let x0 = self.extent_x_mm.0 + ix as f64 * dx;
                let x1 = x0 + dx;
                let Some(cell) = Poly2::rect(x0, x1, y0, y1) else {
                    continue;
                };
                let mut added = Coherency::default();
                let mut touched = false;
                let mut new_clips: Vec<(&FieldBeam, Vec<Poly2>)> = Vec::new();
                for (index, _) in new_in_row.iter().filter(|(_, xs)| xs.contains(&ix)) {
                    let beam = &new[*index];
                    let overlap = beam.decay.rect_measure(&beam.polygon, x0, x1, y0, y1);
                    if overlap <= 0.0 {
                        continue;
                    }
                    touched = true;
                    added.add_power(&beam.density, overlap);
                    push_clips(&mut new_clips, beam, &cell);
                }
                if !touched {
                    continue;
                }
                let mut kept_clips: Vec<(&FieldBeam, Vec<Poly2>)> = Vec::new();
                if !new_clips.is_empty() {
                    for (index, _) in kept_in_row.iter().filter(|(_, xs)| xs.contains(&ix)) {
                        let beam = &kept[*index];
                        if beam.polygon.rect_overlap_area(x0, x1, y0, y1) > 0.0 {
                            push_clips(&mut kept_clips, beam, &cell);
                        }
                    }
                }
                for (position, (later, later_clips)) in new_clips.iter().enumerate() {
                    for (earlier, earlier_clips) in kept_clips.iter().chain(&new_clips[..position]) {
                        let mut factor = Index::new(0.0, 0.0);
                        for polygon in intersect_shapes(earlier_clips, later_clips) {
                            factor += self.mutual_coherence(earlier, later, &polygon, wavelength_nm);
                        }
                        self.interference += added.add_cross(&earlier.density, &later.density, factor);
                    }
                }

                let idx = iy * self.bins_x + ix;
                self.coherency[idx].add(&added);
                let stokes = self.coherency[idx].stokes();
                self.energy[idx] = stokes.s0;
                self.stokes[idx] = stokes;
            }
        }
    }

    /// Integral over `polygon` of the degree of coherence between two beams,
    /// carrier phase included.
    fn mutual_coherence(&self, a: &FieldBeam, b: &FieldBeam, polygon: &Poly2, wavelength_nm: f64) -> Index {
        let Some(centroid) = polygon_centroid(polygon) else {
            return Index::new(0.0, 0.0);
        };
        let spectral_width_nm = match self.mode {
            CoherenceMode::PartiallyCoherent { spectral_width_nm } => Some(spectral_width_nm),
            CoherenceMode::Coherent | CoherenceMode::Incoherent => None,
        };
        let path = a.phase.path_difference(&b.phase);
        // Fields fall off half as fast as powers.
        let (fall_a, fall_b) = (a.decay.slope(), b.decay.slope());
        let damping = [0.5 * (fall_a[0] + fall_b[0]), 0.5 * (fall_a[1] + fall_b[1])];
        let coherence = path.mutual_coherence(polygon, centroid, wavelength_nm, spectral_width_nm, damping);
        if damping == [0.0; 2] && a.decay.is_uniform() {
            coherence
        } else {
            coherence * (-0.5 * (a.decay.exponent(centroid) + b.decay.exponent(centroid))).exp()
        }
    }

    /// Delivered energy per detector cell, row-major `[iy * bins_x + ix]`.
    ///
    /// In [`CoherenceMode::Incoherent`] this is bit-identical to
    /// [`beam::eyebox::cell_map`](crate::beam::eyebox::cell_map) on the same
    /// detector beams and grid.
    ///
    /// With a sensor this is the exposure *in front of* the analyzers;
    /// [`Self::signal_map`] is what the cells read.
    #[must_use]
    pub fn energy_map(&self) -> &[f64] {
        &self.energy
    }

    /// Delivered Stokes parameters per detector cell in the common detector
    /// frame, row-major `[iy * bins_x + ix]`.
    ///
    /// For coherent and partially coherent modes the Stokes vector is read from
    /// the cell's summed 2×2 coherency matrix, so `S₀` equals
    /// [`Self::energy_map`]. Incoherent mode sums the per-beam Stokes vectors
    /// with the same overlap weights as the energy.
    ///
    /// With a sensor they are in the detector's own `(x, y)`, in front of the
    /// analyzers, and describe the in-plane field only.
    #[must_use]
    pub fn stokes_map(&self) -> &[Stokes] {
        &self.stokes
    }

    /// Total delivered energy over all cells: the sum of [`Self::energy_map`].
    #[must_use]
    pub fn total_energy(&self) -> f64 {
        self.energy.iter().sum()
    }

    /// What each cell reads behind the sensor's analyzer, row-major
    /// `[iy * bins_x + ix]`: `Tr(J C J†)` for the cell's coherency matrix `C` and
    /// its analyzer `J`.
    ///
    /// Without a sensor, or without an analyzer, this is [`Self::energy_map`].
    #[must_use]
    pub fn signal_map(&self) -> Vec<f64> {
        (0..self.energy.len()).map(|cell| self.signal(cell)).collect()
    }

    fn signal(&self, cell: usize) -> f64 {
        self.sensor
            .as_ref()
            .and_then(|sensor| sensor.analyzer_at(cell % self.bins_x, cell / self.bins_x))
            .map_or(self.energy[cell], |analyzer| analyzer.power(&self.stokes[cell]))
    }

    /// What every cell would read behind `analyzer` instead of its own, as
    /// [`SensorMap::channel`](crate::SensorMap::channel).
    ///
    /// The analyzer is fixed in the axes of [`Self::stokes_map`]. Those are the
    /// detector's own only with a sensor.
    #[must_use]
    pub fn channel(&self, analyzer: &Analyzer) -> Vec<f64> {
        self.stokes.iter().map(|stokes| analyzer.power(stokes)).collect()
    }

    /// Where the power went, or `None` without a sensor.
    #[must_use]
    pub fn ledger(&self) -> Option<CoherenceLedger> {
        self.sensor.as_ref()?;
        let mut power = self.booked;
        for (cell, &exposed) in self.energy.iter().enumerate() {
            let read = self.signal(cell);
            power.recorded += read;
            power.analyzer_loss += exposed - read;
        }
        Some(CoherenceLedger {
            power,
            interference: self.interference,
        })
    }
}

impl core::fmt::Display for TraceKey {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(
            f,
            "wavelength {} nm, source point {}, polarization state {}",
            f64::from_bits(self.wavelength_bits),
            self.source_point,
            self.polarization_state
        )
    }
}

impl FieldBeam {
    /// Heap bytes of the footprint polygon.
    fn polygon_bytes(&self) -> usize {
        let holes = &self.polygon.holes;
        let vertices = self.polygon.outer.capacity() + holes.iter().map(Vec::capacity).sum::<usize>();
        vertices * size_of::<[f64; 2]>() + holes.capacity() * size_of::<Vec<[f64; 2]>>()
    }
}

fn completed_key_error(key: &TraceKey) -> Error {
    Error::InvalidParameter(format!(
        "{key} belongs to a completed group, so nothing can be added to it"
    ))
}

/// The cells `[from, to]` may reach along one axis. One cell is added on both
/// sides against round-off; the caller tests the exact overlap.
fn cell_range(from: f64, to: f64, origin: f64, pitch: f64, bins: usize) -> Range<usize> {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let start = (((from - origin) / pitch).floor() - 1.0).max(0.0) as usize;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let end = (((to - origin) / pitch).ceil() + 1.0).max(0.0) as usize;
    start.min(bins)..end.min(bins)
}

/// The placed beams that reach row `iy`, with their columns.
fn in_row(placed: &[(usize, Range<usize>, Range<usize>)], iy: usize) -> impl Iterator<Item = (usize, &Range<usize>)> {
    placed
        .iter()
        .filter(move |(_, _, ys)| ys.contains(&iy))
        .map(|(index, xs, _)| (*index, xs))
}

/// Clips `beam` to `cell` and remembers the pieces, if there are any.
fn push_clips<'a>(out: &mut Vec<(&'a FieldBeam, Vec<Poly2>)>, beam: &'a FieldBeam, cell: &Poly2) {
    let clips = intersect_shapes(core::slice::from_ref(&beam.polygon), core::slice::from_ref(cell));
    if !clips.is_empty() {
        out.push((beam, clips));
    }
}

/// Area centroid of one polygon, or `None` for a sliver without area (outer
/// rings CCW, holes CW, as [`Poly2`] stores them).
fn polygon_centroid(poly: &Poly2) -> Option<[f64; 2]> {
    let [x, y] = poly.outer[0];
    let mut area = 0.0_f64;
    let mut mx = 0.0_f64;
    let mut my = 0.0_f64;
    for contour in core::iter::once(&poly.outer).chain(poly.holes.iter()) {
        let n = contour.len();
        if n < 3 {
            continue;
        }
        let mut prev = [contour[n - 1][0] - x, contour[n - 1][1] - y];
        for &[cx, cy] in contour {
            let curr = [cx - x, cy - y];
            let cross = prev[0] * curr[1] - curr[0] * prev[1];
            area += 0.5 * cross;
            mx += (prev[0] + curr[0]) * cross / 6.0;
            my += (prev[1] + curr[1]) * cross / 6.0;
            prev = curr;
        }
    }
    if area <= MIN_AREA {
        return None;
    }
    Some([x + mx / area, y + my / area])
}
