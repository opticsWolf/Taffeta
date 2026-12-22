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
//! # Cell integration approximation
//!
//! Diagonal (power) terms use the exact polygon-rectangle overlap area, as
//! `cell_map` does. A pair's cross term is integrated over the exact polygon
//! intersection of the two footprints with the cell; its optical-path
//! difference is evaluated at the centroid of each connected overlap polygon. When the two
//! beams have the same phase gradient on the detector (parallel wavevectors,
//! including every pair of replicated beams from one grating) the optical-path
//! difference is constant across the overlap, so the phase, the partial
//! coherence weight and the cross energy are exact. For beams arriving along
//! different directions the centroid rule is a midpoint quadrature whose error
//! is second order in the optical-path variation across the cell.

use taffeta_core::fresnel::Index;
use taffeta_core::polarization::{Stokes, dot_real};

use crate::beam::DetectorBeamPhase;
use crate::beam::PhasedBeamResult;
use crate::beam::poly::{MIN_AREA, Poly2, intersect_shapes};
use crate::error::{Error, Result, positive};
use crate::eyebox::detector_axes;
use crate::scene::Scene;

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
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct TraceKey {
    wavelength_bits: u64,
    source_point: usize,
    polarization_state: usize,
}

/// One detector footprint retained for coherent summation.
#[derive(Debug, Clone)]
struct LabeledBeam {
    key: TraceKey,
    wavelength_nm: f64,
    polygon: Poly2,
    /// Complex field density in the detector frame, `E / sqrt(A)`.
    density: [Index; 2],
    phase: DetectorBeamPhase,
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
    beams: Vec<LabeledBeam>,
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
            beams: Vec::new(),
        })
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
    /// For [`CoherenceMode::Incoherent`] each energy cell is updated with the
    /// exact arithmetic of [`beam::eyebox::cell_map`](crate::beam::eyebox::cell_map).
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the detector surface id is not in the
    /// scene, or if a coherent/partially coherent deposit receives a beam
    /// without a complex field.
    pub fn accumulate(
        &mut self,
        scene: &Scene,
        trace: &PhasedBeamResult,
        source_point: usize,
        polarization_state: usize,
    ) -> Result<()> {
        let Some(detector_surface) = scene.surface(self.detector) else {
            return Err(Error::InvalidParameter(format!("no surface with id {}", self.detector)));
        };
        let frame = &detector_surface.surface.frame;
        let wavelength_nm = trace.wavelength_nm();
        let key = TraceKey {
            wavelength_bits: wavelength_nm.to_bits(),
            source_point,
            polarization_state,
        };

        if self.mode == CoherenceMode::Incoherent {
            self.deposit_incoherent(trace, frame);
            return Ok(());
        }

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
            let Some(field) = beam.field.as_ref() else {
                return Err(Error::InvalidParameter(
                    "coherent summation requires a polarized trace with detector fields".into(),
                ));
            };
            let field_power: f64 = field.iter().map(|z| z.norm_sqr()).sum();
            if field_power <= 0.0 {
                continue;
            }
            let (x_hat, y_hat) = detector_axes(frame, phase.incident_direction());
            let scale = (beam.power / field_power).sqrt() / area.sqrt();
            let density = [dot_real(field, &x_hat) * scale, dot_real(field, &y_hat) * scale];
            self.beams.push(LabeledBeam {
                key,
                wavelength_nm,
                polygon,
                density,
                phase: *phase,
            });
        }
        self.recompute_coherent();
        Ok(())
    }

    /// Incoherent deposit: bit-identical energy arithmetic to `cell_map`, plus
    /// the diagonal common-frame Stokes map.
    fn deposit_incoherent(&mut self, trace: &PhasedBeamResult, frame: &taffeta_core::Frame) {
        let nx = self.bins_x;
        let ny = self.bins_y;
        #[allow(clippy::cast_precision_loss)]
        let dx = (self.extent_x_mm.1 - self.extent_x_mm.0) / nx as f64;
        #[allow(clippy::cast_precision_loss)]
        let dy = (self.extent_y_mm.1 - self.extent_y_mm.0) / ny as f64;
        let inv_dx = 1.0 / dx;
        let inv_dy = 1.0 / dy;

        for (beam, phase) in trace.detector_beams() {
            if beam.surface != self.detector || beam.power <= 0.0 {
                continue;
            }
            let Some(poly) = Poly2::with_holes(beam.polygon.clone(), beam.holes.clone()) else {
                continue;
            };
            let area = poly.area();
            if area <= MIN_AREA {
                continue;
            }
            let [bx0, bx1, by0, by1] = poly.bbox();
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

            let density = beam.power / area;
            let be_stokes = if let Some(field) = beam.field.as_ref() {
                let field_power: f64 = field.iter().map(|z| z.norm_sqr()).sum();
                if field_power > 0.0 {
                    let (x_hat, y_hat) = detector_axes(frame, phase.incident_direction());
                    let scale = (beam.power / field_power).sqrt();
                    Some(Stokes::from_sp(
                        dot_real(field, &x_hat) * scale,
                        dot_real(field, &y_hat) * scale,
                    ))
                } else {
                    None
                }
            } else {
                None
            };
            for iy in iy_start..iy_end {
                #[allow(clippy::cast_precision_loss)]
                let cy0 = self.extent_y_mm.0 + iy as f64 * dy;
                let cy1 = cy0 + dy;
                let row = iy * nx;
                for ix in ix_start..ix_end {
                    #[allow(clippy::cast_precision_loss)]
                    let cx0 = self.extent_x_mm.0 + ix as f64 * dx;
                    let cx1 = cx0 + dx;
                    let overlap = poly.rect_overlap_area(cx0, cx1, cy0, cy1);
                    if overlap > 0.0 {
                        let idx = row + ix;
                        self.energy[idx] += density * overlap;
                        if let Some(stokes) = be_stokes {
                            let weight = overlap / area;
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

    /// Recomputes the cell coherency maps from all retained coherent beams.
    fn recompute_coherent(&mut self) {
        self.energy.fill(0.0);
        self.stokes.fill(Stokes::default());
        let nx = self.bins_x;
        let ny = self.bins_y;
        #[allow(clippy::cast_precision_loss)]
        let dx = (self.extent_x_mm.1 - self.extent_x_mm.0) / nx as f64;
        #[allow(clippy::cast_precision_loss)]
        let dy = (self.extent_y_mm.1 - self.extent_y_mm.0) / ny as f64;

        for iy in 0..ny {
            #[allow(clippy::cast_precision_loss)]
            let y0 = self.extent_y_mm.0 + iy as f64 * dy;
            let y1 = y0 + dy;
            for ix in 0..nx {
                #[allow(clippy::cast_precision_loss)]
                let x0 = self.extent_x_mm.0 + ix as f64 * dx;
                let x1 = x0 + dx;
                let Some(cell_poly) = Poly2::rect(x0, x1, y0, y1) else {
                    continue;
                };
                let mut coherency = [[Index::new(0.0, 0.0); 2]; 2];
                let mut active: Vec<(usize, Vec<Poly2>)> = Vec::new();

                for (idx, beam) in self.beams.iter().enumerate() {
                    let [bx0, bx1, by0, by1] = beam.polygon.bbox();
                    if bx1 <= x0 || bx0 >= x1 || by1 <= y0 || by0 >= y1 {
                        continue;
                    }
                    let overlap = beam.polygon.rect_overlap_area(x0, x1, y0, y1);
                    if overlap <= 0.0 {
                        continue;
                    }
                    add_outer_scaled(&mut coherency, &beam.density, &beam.density, Index::new(overlap, 0.0));
                    let clips = intersect_shapes(std::slice::from_ref(&beam.polygon), std::slice::from_ref(&cell_poly));
                    if !clips.is_empty() {
                        active.push((idx, clips));
                    }
                }

                for a in 0..active.len() {
                    for c in (a + 1)..active.len() {
                        let (ai, a_clips) = &active[a];
                        let (ci, c_clips) = &active[c];
                        let beam_a = &self.beams[*ai];
                        let beam_c = &self.beams[*ci];
                        if beam_a.key != beam_c.key {
                            continue;
                        }
                        let lambda_mm = beam_a.wavelength_nm * 1e-6;
                        let mut factor = Index::new(0.0, 0.0);
                        for polygon in intersect_shapes(a_clips, c_clips) {
                            let Some((area, centroid)) = polygon_area_centroid(&polygon) else {
                                continue;
                            };
                            let delta_opl = beam_a.phase.difference_mm(&beam_c.phase, centroid);
                            let weight = match self.mode {
                                CoherenceMode::Incoherent => unreachable!("coherent mode handled above"),
                                CoherenceMode::Coherent => 1.0,
                                CoherenceMode::PartiallyCoherent { spectral_width_nm } => {
                                    gaussian_coherence_weight(delta_opl, beam_a.wavelength_nm, spectral_width_nm)
                                }
                            };
                            let phase = core::f64::consts::TAU * (delta_opl % lambda_mm) / lambda_mm;
                            factor += Index::from_polar(weight * area, phase);
                        }
                        add_outer_scaled(&mut coherency, &beam_a.density, &beam_c.density, factor);
                        add_outer_scaled(&mut coherency, &beam_c.density, &beam_a.density, factor.conj());
                    }
                }

                let s0 = coherency[0][0].re + coherency[1][1].re;
                let s1 = coherency[0][0].re - coherency[1][1].re;
                let s2 = 2.0 * coherency[0][1].re;
                let s3 = -2.0 * coherency[0][1].im;
                let idx = iy * nx + ix;
                self.energy[idx] = s0;
                self.stokes[idx] = Stokes { s0, s1, s2, s3 };
            }
        }
    }

    /// Delivered energy per detector cell, row-major `[iy * bins_x + ix]`.
    ///
    /// In [`CoherenceMode::Incoherent`] this is bit-identical to
    /// [`beam::eyebox::cell_map`](crate::beam::eyebox::cell_map) on the same
    /// detector beams and grid.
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
    #[must_use]
    pub fn stokes_map(&self) -> &[Stokes] {
        &self.stokes
    }

    /// Total delivered energy over all cells.
    #[must_use]
    pub fn total_energy(&self) -> f64 {
        self.energy.iter().sum()
    }
}

/// Adds `a ⊗ b† * factor` to a 2×2 coherency matrix.
fn add_outer_scaled(matrix: &mut [[Index; 2]; 2], a: &[Index; 2], b: &[Index; 2], factor: Index) {
    for i in 0..2 {
        for j in 0..2 {
            matrix[i][j] += a[i] * b[j].conj() * factor;
        }
    }
}

/// Signed area and area centroid of one polygon (outer
/// rings CCW, holes CW, as [`Poly2`] stores them).
fn polygon_area_centroid(poly: &Poly2) -> Option<(f64, [f64; 2])> {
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
    Some((area, [x + mx / area, y + my / area]))
}
