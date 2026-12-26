//! Detector irradiance (light-level) maps at the image or any surface of a
//! sequential system.
//!
//! Each ray starts on the entrance pupil (scaled by
//! [`Launcher::pupil_radius`]) with uniform source irradiance `1 / (π R²)`, so
//! the launched power over the pupil disc totals `1`. For patterns with 2-D
//! source topology ([`PupilPattern::Hexapolar`], [`PupilPattern::Rectangular`],
//! and [`PupilPattern::Sobol`]), each ray's energy is
//! `(1 / A_pupil) · A_src · throughput`, where `A_src` is its source cell from
//! [`TubeMesh::source_areas`] and `throughput` is the sequential trace's
//! [`TraceResult::throughput`](crate::trace::TraceResult::throughput). Sobol
//! pupil points are triangulated once at the source with
//! [`TubeMesh::delaunay_in_disc`], dropping triangles whose circumcentre lies
//! outside the pupil disc so the rim is not bridged. The same [`RaySample`]
//! slice is passed to whichever [`Estimator`] the caller chooses
//! ([`RayTubes`](taffeta_core::irradiance::RayTubes),
//! [`Binning`](taffeta_core::irradiance::Binning), etc.), so estimators compare
//! on equal terms.
//!
//! Map coordinates are the surface's local `(x, y)`. On a **curved surface** a map is
//! thus projected on the plane of the vertex, and its values are per mm² of that
//! plane. [`IrradianceAnalysis::per_true_area`] divides by the area of the surface
//! itself, which [`surface_cell_areas_mm2`] gives for any grid.
//!
//! [`PupilPattern::Cross`] has no 2-D topology; it works with
//! [`Binning`](taffeta_core::irradiance::Binning) (equal share `1 / N` per
//! ray) and returns a clear [`SeqError::Analysis`] error when given to
//! [`RayTubes`](taffeta_core::irradiance::RayTubes).

use std::f64::consts::PI;

use rayon::prelude::*;
use taffeta_core::differential::RayDifferential;
use taffeta_core::irradiance::{
    DifferentialEstimator, DifferentialHit, Estimator, IrradianceMap, MapGrid, RaySample, TubeMesh,
};
use taffeta_core::surface_map::{SensorCoordinates, cell_areas_mm2};
use taffeta_core::types::{Vec2, Vec3};

use crate::aiming::{AimingMode, Launcher};
use crate::error::{Result, SeqError};
use crate::field::Field;
use crate::system::ResolvedSystem;
use crate::trace::{self, Indices};

use super::sampling::PupilPattern;

/// Default fractional padding added around the hit bounding box by
/// [`IrradianceAnalysis::compute_auto_with`] (5 % per side, i.e. 10 % wider
/// than the hit span), so beam edges and half-tube margins sit inside the map.
pub const DEFAULT_AUTO_GRID_PADDING: f64 = 0.05;

/// Minimum fallback side length (mm) for an auto-sized grid when every ray
/// hits the exact same point (an ideal paraxial focus).
const MIN_AUTO_GRID_SPAN_MM: f64 = 1e-3;

/// Ray-count threshold above which [`IrradianceSamples::trace`] traces rays in
/// parallel with rayon.
const PARALLEL_TRACE_THRESHOLD: usize = 256;

/// Which surface of a sequential system an irradiance map is evaluated on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum IrradianceSurface {
    /// The system's image surface (`ResolvedSystem::image_index`).
    #[default]
    Image,
    /// A specific surface index in the resolved system.
    Index(usize),
}

impl IrradianceSurface {
    /// Resolves this selector to a concrete surface index in `system`.
    ///
    /// # Errors
    /// [`SeqError::NoSurfaces`] if the system has no image surface, or
    /// [`SeqError::IndexOutOfRange`] if an explicit index is out of bounds.
    pub fn resolve(self, system: &ResolvedSystem) -> Result<usize> {
        let count = system.surfaces().len();
        match self {
            Self::Image => system.image_index().ok_or(SeqError::NoSurfaces),
            Self::Index(index) => {
                if index < count {
                    Ok(index)
                } else {
                    Err(SeqError::IndexOutOfRange { index, count })
                }
            }
        }
    }
}

/// Traced pupil samples and optional source-plane [`TubeMesh`] ready to be
/// passed to one or more [`Estimator`]s.
///
/// Building this once lets callers evaluate several estimators (for example
/// [`RayTubes`](taffeta_core::irradiance::RayTubes) and
/// [`Binning`](taffeta_core::irradiance::Binning)) on the exact same traced
/// rays without re-tracing.
#[derive(Debug, Clone)]
pub struct IrradianceSamples {
    /// Field that was traced.
    pub field: Field,
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// Resolved surface index where detector hits were recorded.
    pub surface: usize,
    /// Entrance-pupil radius used to scale normalized pupil coordinates, in mm.
    pub pupil_radius_mm: f64,
    /// Pattern that generated these samples.
    pub pattern: PupilPattern,
    /// Traced ray samples in pattern order.
    pub samples: Vec<RaySample>,
    /// Source-plane tube mesh (`Some` for `Hexapolar`, `Rectangular`, and
    /// `Sobol`; `None` for `Cross`).
    pub mesh: Option<TubeMesh>,
}

impl IrradianceSamples {
    /// Launches and traces `pattern` for `field` using `launcher`, collecting
    /// detector hits at `surface`.
    ///
    /// Rays that are blocked or vignetted at any surface up to and including
    /// `surface` receive `hit: None`. For [`PupilPattern::Rectangular`], grid
    /// corners outside the unit pupil disc are excluded from the mesh via
    /// [`TubeMesh::retain`] and are not traced.
    ///
    /// # Errors
    /// [`SeqError::NoSurfaces`], [`SeqError::IndexOutOfRange`],
    /// [`SeqError::NoStop`], or any launch/trace error.
    pub fn trace(
        launcher: &Launcher<'_>,
        field: Field,
        pattern: PupilPattern,
        surface: IrradianceSurface,
    ) -> Result<Self> {
        let system = launcher.system();
        let target_index = surface.resolve(system)?;
        let pupil_radius_mm = launcher.pupil_radius()?;
        let pupil_area = PI * pupil_radius_mm * pupil_radius_mm;

        let pupils = pattern.points();
        let n_points = pupils.len();
        let source_points: Vec<Vec2> = pupils
            .iter()
            .map(|p| Vec2::new(p.px * pupil_radius_mm, p.py * pupil_radius_mm))
            .collect();

        // Build source topology and active-ray mask.
        let (mesh, active_mask): (Option<TubeMesh>, Vec<bool>) = match pattern {
            PupilPattern::Hexapolar { rings } => (Some(TubeMesh::hexapolar(rings)), vec![true; n_points]),
            PupilPattern::Rectangular { x, y } => {
                let nx = x.max(1);
                let ny = y.max(1);
                let mask: Vec<bool> = pupils.iter().map(crate::field::Pupil::is_inside).collect();
                let mut m = TubeMesh::rectangular(nx, ny);
                m.retain(&mask);
                (Some(m), mask)
            }
            PupilPattern::Sobol { .. } => {
                let m = TubeMesh::delaunay_in_disc(&source_points, Vec2::zeros(), pupil_radius_mm)?;
                (Some(m), vec![true; n_points])
            }
            PupilPattern::Cross { .. } => (None, vec![true; n_points]),
        };

        // Per-ray source cell area A_src.
        let source_areas: Vec<f64> = match &mesh {
            Some(m) => m.source_areas(&source_points),
            None => {
                let active_count = active_mask.iter().filter(|&&a| a).count();
                #[allow(clippy::cast_precision_loss)]
                let each = if active_count > 0 {
                    pupil_area / active_count as f64
                } else {
                    0.0
                };
                active_mask
                    .iter()
                    .map(|&active| if active { each } else { 0.0 })
                    .collect()
            }
        };

        // Launch active rays.
        let launches = launcher.for_field(field)?;
        let mut active_indices = Vec::with_capacity(n_points);
        let mut active_rays = Vec::with_capacity(n_points);
        for (idx, (&pupil, &active)) in pupils.iter().zip(&active_mask).enumerate() {
            if !active {
                continue;
            }
            let aim = launches.aim(pupil)?;
            if launcher.unreachable_reason(&aim).is_some() {
                continue;
            }
            active_indices.push(idx);
            active_rays.push(aim.ray);
        }

        // Trace active rays consuming TraceResult directly (no hot-path changes).
        let indices = Indices::new(system, launcher.wavelength_nm());
        let trace_results = if active_rays.len() >= PARALLEL_TRACE_THRESHOLD {
            active_rays
                .par_iter()
                .map(|ray| trace::trace_with(system, ray, &indices))
                .collect::<Result<Vec<_>>>()?
        } else {
            active_rays
                .iter()
                .map(|ray| trace::trace_with(system, ray, &indices))
                .collect::<Result<Vec<_>>>()?
        };

        let mut samples: Vec<RaySample> = source_points
            .iter()
            .map(|&source| RaySample {
                source,
                hit: None,
                energy: 0.0,
                sheet: 0,
            })
            .collect();

        let inv_pupil_area = 1.0 / pupil_area;
        for (orig_idx, result) in active_indices.into_iter().zip(trace_results) {
            let blocked_at_or_before = result.blocked.is_some_and(|b| b.surface() <= target_index);
            let hit = if blocked_at_or_before {
                None
            } else {
                result
                    .record(target_index)
                    .filter(|r| !r.vignetted)
                    .map(|r| Vec2::new(r.local.x, r.local.y))
            };
            let energy = inv_pupil_area * source_areas[orig_idx] * result.throughput;
            samples[orig_idx].hit = hit;
            samples[orig_idx].energy = energy;
        }

        Ok(Self {
            field,
            wavelength_nm: launcher.wavelength_nm(),
            surface: target_index,
            pupil_radius_mm,
            pattern,
            samples,
            mesh,
        })
    }

    /// Builds a square [`MapGrid`] centred on the traced hits, expanded by
    /// `padding_fraction` of the hit span on each side.
    ///
    /// # Errors
    /// [`SeqError::Analysis`] if no rays hit the target surface, or
    /// [`SeqError::Core`] if the grid parameters are invalid.
    pub fn auto_grid(&self, nx: usize, ny: usize, padding_fraction: f64) -> Result<MapGrid> {
        let hits: Vec<Vec2> = self.samples.iter().filter_map(|s| s.hit).collect();
        if hits.is_empty() {
            return Err(SeqError::Analysis(format!(
                "no rays reached surface {} to size an irradiance grid",
                self.surface
            )));
        }
        Ok(MapGrid::around_points(
            &hits,
            nx,
            ny,
            padding_fraction,
            MIN_AUTO_GRID_SPAN_MM,
        )?)
    }

    /// Runs `estimator` on these traced samples over `grid`.
    ///
    /// # Errors
    /// [`SeqError::Analysis`] if `estimator` requires a [`TubeMesh`] and this
    /// pattern has none (`Cross`), or [`SeqError::Core`] for invalid grid
    /// inputs.
    pub fn estimate(&self, grid: &MapGrid, estimator: &dyn Estimator) -> Result<IrradianceMap> {
        estimator.estimate(grid, &self.samples, self.mesh.as_ref()).map_err(|err| {
            if self.mesh.is_none() {
                let kind = match self.pattern {
                    PupilPattern::Cross { .. } => "Cross",
                    _ => "this",
                };
                SeqError::Analysis(format!(
                    "{kind} pupil pattern has no ray-tube mesh ({err}); use Binning or a Hexapolar/Rectangular/Sobol pattern"
                ))
            } else {
                SeqError::Core(err)
            }
        })
    }
}

/// Traced pupil samples carrying ray-differential footprints, ready for
/// [`DifferentialEstimator`].
#[derive(Debug, Clone)]
pub struct DifferentialSamples {
    /// Field that was traced.
    pub field: Field,
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// Resolved surface index where detector hits were recorded.
    pub surface: usize,
    /// Entrance-pupil radius used to scale normalized pupil coordinates, in mm.
    pub pupil_radius_mm: f64,
    /// Pattern that generated these samples.
    pub pattern: PupilPattern,
    /// Traced differential hits on `surface`.
    pub hits: Vec<DifferentialHit>,
}

impl DifferentialSamples {
    /// Launches and traces `pattern` for `field` with ray differentials,
    /// collecting detector footprints at `surface`.
    ///
    /// # Errors
    /// [`SeqError::NoSurfaces`], [`SeqError::IndexOutOfRange`],
    /// [`SeqError::NoStop`], or any launch/trace error.
    pub fn trace(
        launcher: &Launcher<'_>,
        field: Field,
        pattern: PupilPattern,
        surface: IrradianceSurface,
    ) -> Result<Self> {
        let system = launcher.system();
        let target_index = surface.resolve(system)?;
        let pupil_radius_mm = launcher.pupil_radius()?;
        let pupil_area = PI * pupil_radius_mm * pupil_radius_mm;

        let pupils = pattern.points();
        let n_points = pupils.len();
        let source_points: Vec<Vec2> = pupils
            .iter()
            .map(|p| Vec2::new(p.px * pupil_radius_mm, p.py * pupil_radius_mm))
            .collect();

        let (mesh, active_mask): (Option<TubeMesh>, Vec<bool>) = match pattern {
            PupilPattern::Hexapolar { rings } => (Some(TubeMesh::hexapolar(rings)), vec![true; n_points]),
            PupilPattern::Rectangular { x, y } => {
                let nx = x.max(1);
                let ny = y.max(1);
                let mask: Vec<bool> = pupils.iter().map(crate::field::Pupil::is_inside).collect();
                let mut m = TubeMesh::rectangular(nx, ny);
                m.retain(&mask);
                (Some(m), mask)
            }
            PupilPattern::Sobol { .. } => {
                let m = TubeMesh::delaunay_in_disc(&source_points, Vec2::zeros(), pupil_radius_mm)?;
                (Some(m), vec![true; n_points])
            }
            PupilPattern::Cross { .. } => (None, vec![true; n_points]),
        };

        let source_areas: Vec<f64> = match &mesh {
            Some(m) => m.source_areas(&source_points),
            None => {
                let active_count = active_mask.iter().filter(|&&a| a).count();
                #[allow(clippy::cast_precision_loss)]
                let each = if active_count > 0 {
                    pupil_area / active_count as f64
                } else {
                    0.0
                };
                active_mask
                    .iter()
                    .map(|&active| if active { each } else { 0.0 })
                    .collect()
            }
        };

        let launches = launcher.for_field(field)?;
        let mut active_indices = Vec::with_capacity(n_points);
        let mut active_rays = Vec::with_capacity(n_points);
        let mut active_diffs = Vec::with_capacity(n_points);
        for (idx, (&pupil, &active)) in pupils.iter().zip(&active_mask).enumerate() {
            if !active {
                continue;
            }
            let aim = launches.aim(pupil)?;
            if launcher.unreachable_reason(&aim).is_some() {
                continue;
            }
            let ray = aim.ray;
            let h = source_areas[idx].max(0.0).sqrt();
            // Collimated launch: pupil-plane cell vectors (h, 0, 0) and (0, h, 0)
            // project onto any entrance surface with area h² = source_areas[idx].
            let diff = RayDifferential::collimated(Vec3::new(h, 0.0, 0.0), Vec3::new(0.0, h, 0.0), &ray.direction);
            active_indices.push(idx);
            active_rays.push(ray);
            active_diffs.push(diff);
        }

        let indices = Indices::new(system, launcher.wavelength_nm());
        let trace_results = if active_rays.len() >= PARALLEL_TRACE_THRESHOLD {
            active_rays
                .par_iter()
                .zip(active_diffs.par_iter())
                .map(|(ray, &diff)| trace::trace_with_differential(system, ray, diff, &indices))
                .collect::<Result<Vec<_>>>()?
        } else {
            active_rays
                .iter()
                .zip(active_diffs.iter())
                .map(|(ray, &diff)| trace::trace_with_differential(system, ray, diff, &indices))
                .collect::<Result<Vec<_>>>()?
        };

        let inv_pupil_area = 1.0 / pupil_area;
        let mut hits = Vec::with_capacity(active_indices.len());
        for (orig_idx, res) in active_indices.into_iter().zip(trace_results) {
            let blocked_at_or_before = res.trace.blocked.is_some_and(|b| b.surface() <= target_index);
            if blocked_at_or_before {
                continue;
            }
            let Some(rec) = res.trace.record(target_index).filter(|r| !r.vignetted) else {
                continue;
            };
            let Some(footprint) = res.footprint_at(target_index) else {
                continue;
            };
            let energy = inv_pupil_area * source_areas[orig_idx] * res.trace.throughput;
            hits.push(DifferentialHit {
                hit: Vec2::new(rec.local.x, rec.local.y),
                energy,
                footprint,
            });
        }

        Ok(Self {
            field,
            wavelength_nm: launcher.wavelength_nm(),
            surface: target_index,
            pupil_radius_mm,
            pattern,
            hits,
        })
    }

    /// Runs `estimator` on these traced differential hits over `grid`.
    ///
    /// # Errors
    /// [`SeqError::Core`] if `grid` or `estimator` parameters are invalid.
    pub fn estimate(&self, grid: &MapGrid, estimator: &DifferentialEstimator) -> Result<IrradianceMap> {
        Ok(estimator.estimate_hits(grid, &self.hits)?)
    }
}

/// The true area in mm² of a surface inside every cell of `grid`, row-major
/// `[iy·nx + ix]`; see [`cell_areas_mm2`].
///
/// # Errors
/// [`SeqError::NoSurfaces`] or [`SeqError::IndexOutOfRange`] for the surface, and
/// [`SeqError::Core`] for a grid or a shape [`cell_areas_mm2`] refuses.
pub fn surface_cell_areas_mm2(system: &ResolvedSystem, surface: IrradianceSurface, grid: &MapGrid) -> Result<Vec<f64>> {
    let geometry = &system.surfaces()[surface.resolve(system)?].surface.geometry;
    Ok(cell_areas_mm2(geometry, grid, SensorCoordinates::Projected)?)
}

/// Irradiance map analysis on a surface of a sequential system.
#[derive(Debug, Clone, PartialEq)]
pub struct IrradianceAnalysis {
    /// Field that was traced.
    pub field: Field,
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// Resolved surface index where the map was evaluated.
    pub surface: usize,
    /// Entrance-pupil radius in mm.
    pub pupil_radius_mm: f64,
    /// Reconstructed irradiance map; on a curved surface, per projected area.
    pub map: IrradianceMap,
}

impl IrradianceAnalysis {
    /// The irradiance of the surface itself, per mm² of its true area: row-major
    /// as [`IrradianceMap::values`], and equal to them on a flat surface.
    ///
    /// Each cell keeps its power, its value times [`MapGrid::cell_area`]. A cell
    /// that holds none of the surface reads zero.
    ///
    /// `system` must be the one the map was computed for.
    ///
    /// # Errors
    /// As [`surface_cell_areas_mm2`].
    pub fn per_true_area(&self, system: &ResolvedSystem) -> Result<Vec<f64>> {
        let grid = &self.map.grid;
        let areas = surface_cell_areas_mm2(system, IrradianceSurface::Index(self.surface), grid)?;
        let cell = grid.cell_area();
        let share = |area: f64| if area > 0.0 { cell / area } else { 0.0 };
        Ok(self
            .map
            .values
            .iter()
            .zip(areas)
            .map(|(value, area)| value * share(area))
            .collect())
    }

    /// Traces `pattern` through `system` and estimates irradiance on `grid` at
    /// `surface`.
    ///
    /// # Errors
    /// See [`Self::compute_with`].
    #[allow(clippy::too_many_arguments)]
    pub fn compute(
        system: &ResolvedSystem,
        field: Field,
        wavelength_nm: f64,
        pattern: PupilPattern,
        mode: AimingMode,
        surface: IrradianceSurface,
        grid: &MapGrid,
        estimator: &dyn Estimator,
    ) -> Result<Self> {
        let launcher = Launcher::new(system, wavelength_nm)?.with_mode(mode);
        Self::compute_with(&launcher, field, pattern, surface, grid, estimator)
    }

    /// Traces `pattern` with a prepared `launcher` and estimates irradiance on
    /// `grid` at `surface`.
    ///
    /// # Errors
    /// Launch, trace, surface-resolution, or estimator errors.
    pub fn compute_with(
        launcher: &Launcher<'_>,
        field: Field,
        pattern: PupilPattern,
        surface: IrradianceSurface,
        grid: &MapGrid,
        estimator: &dyn Estimator,
    ) -> Result<Self> {
        let traced = IrradianceSamples::trace(launcher, field, pattern, surface)?;
        let map = traced.estimate(grid, estimator)?;
        Ok(Self {
            field: traced.field,
            wavelength_nm: traced.wavelength_nm,
            surface: traced.surface,
            pupil_radius_mm: traced.pupil_radius_mm,
            map,
        })
    }

    /// Convenience wrapper that traces `pattern` with `launcher`, auto-sizes a
    /// square `nx × ny` grid around the detector hits (with `padding_fraction`
    /// on each side; see [`DEFAULT_AUTO_GRID_PADDING`]), and estimates the
    /// irradiance map.
    ///
    /// # Errors
    /// Launch, trace, surface-resolution, empty-hit, or estimator errors.
    #[allow(clippy::too_many_arguments)]
    pub fn compute_auto_with(
        launcher: &Launcher<'_>,
        field: Field,
        pattern: PupilPattern,
        surface: IrradianceSurface,
        nx: usize,
        ny: usize,
        padding_fraction: f64,
        estimator: &dyn Estimator,
    ) -> Result<Self> {
        let traced = IrradianceSamples::trace(launcher, field, pattern, surface)?;
        let grid = traced.auto_grid(nx, ny, padding_fraction)?;
        let map = traced.estimate(&grid, estimator)?;
        Ok(Self {
            field: traced.field,
            wavelength_nm: traced.wavelength_nm,
            surface: traced.surface,
            pupil_radius_mm: traced.pupil_radius_mm,
            map,
        })
    }
}
