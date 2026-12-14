//! Histogram / cloud-in-cell binning irradiance estimator and shared deposition
//! kernel.
//!
//! This module holds the particle-mesh deposition kernel shared by
//! [`Binning`] and the waveguide eyebox accumulator (`taffeta-waveguide`).
//!
//! Cloud-in-cell deposition is the standard linear particle-mesh assignment
//! (Birdsall & Fuss, *Plasma Physics via Computer Simulation*, §8-3): each hit
//! inside the grid is split linearly between the two nearest cell centres along
//! each axis. Neighbours that fall off the grid edge are folded back onto the
//! edge cell so that every hit inside the extent conserves its energy exactly.
//! Hits outside the extent are counted in [`EnergyReport::outside_energy`].

use crate::error::Result;
use crate::types::Vec2;

use super::{EnergyReport, Estimator, FoldReport, IrradianceMap, MapGrid, RaySample, SheetHit, SheetReport, TubeMesh};

/// How a detector hit is deposited into grid cells.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SubBin {
    /// The hit lands in the one cell that contains it. Exact for a dense map,
    /// and the default so existing eyebox maps do not move.
    #[default]
    Nearest,
    /// The hit is spread over the cells whose corners surround it, with
    /// bilinear weights by its position within its cell (cloud-in-cell). A hit
    /// at a cell centre lands in one cell; a hit on a cell corner splits four
    /// ways. Edge neighbours are folded back onto the edge cell so total weight
    /// is conserved.
    CloudInCell,
}

/// Irradiance estimator that bins ray hits onto the detector grid and divides
/// each cell's energy by the cell area.
///
/// Ignores any [`TubeMesh`]. Serves as the reference and fallback estimator
/// when rays have no coherent 2-D source topology (e.g. `Cross` or `Sobol`
/// patterns).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Binning {
    /// Sub-bin deposition rule ([`SubBin::Nearest`] or [`SubBin::CloudInCell`]).
    pub mode: SubBin,
}

impl Binning {
    /// Creates a binning estimator with the given deposition mode.
    #[must_use]
    pub const fn new(mode: SubBin) -> Self {
        Self { mode }
    }

    /// Nearest-cell binning estimator.
    #[must_use]
    pub const fn nearest() -> Self {
        Self { mode: SubBin::Nearest }
    }

    /// Cloud-in-cell (bilinear) binning estimator.
    #[must_use]
    pub const fn cloud_in_cell() -> Self {
        Self {
            mode: SubBin::CloudInCell,
        }
    }
}

/// Where a coordinate sits across its extent, `0.0` at the low edge and `1.0`
/// at the high one, or `None` outside `[low, high]`.
#[must_use]
#[inline]
pub fn fraction_along(value: f64, (low, high): (f64, f64)) -> Option<f64> {
    if value < low || value > high {
        return None;
    }
    Some((value - low) / (high - low))
}

/// The two cells one axis coordinate touches under [`SubBin::CloudInCell`],
/// and their linear weights.
///
/// `u` is the position across the extent on `[0, 1]` and the bins are
/// cell-centred, so `u = 0.5 / bins` is the centre of cell `0` and `u = 0` is
/// its low corner. The pair sums to `1.0`; a cell index that falls off the
/// grid (in the half-cell border outside the first or last cell centre) is
/// folded back onto the edge cell so the hit's weight is never lost.
#[must_use]
#[inline]
pub fn axis_weights(u: f64, bins: usize) -> [(usize, f64); 2] {
    let last = bins.saturating_sub(1);
    #[allow(clippy::cast_precision_loss)]
    let continuous = u * bins as f64 - 0.5;
    let base = continuous.floor();
    let fraction = continuous - base;
    #[allow(clippy::cast_possible_truncation)]
    let low = base as i64;
    // The indices are only ever `-1 ..= bins`, so clamping is the whole fold.
    #[allow(clippy::cast_sign_loss)]
    let fold = |index: i64| -> usize { index.clamp(0, last as i64) as usize };
    [(fold(low), 1.0 - fraction), (fold(low + 1), fraction)]
}

/// The `(ix, iy)` cell containing `point` under [`SubBin::Nearest`], or `None`
/// if `point` lies outside the grid extent.
#[must_use]
#[inline]
pub fn cell_of(grid: &MapGrid, point: Vec2) -> Option<(usize, usize)> {
    if !grid.contains(point) {
        return None;
    }
    let (x0, x1) = grid.x_mm;
    let (y0, y1) = grid.y_mm;
    #[allow(
        clippy::cast_precision_loss,
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss
    )]
    let ix = (((point.x - x0) / (x1 - x0) * grid.nx as f64) as usize).min(grid.nx - 1);
    #[allow(
        clippy::cast_precision_loss,
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss
    )]
    let iy = (((point.y - y0) / (y1 - y0) * grid.ny as f64) as usize).min(grid.ny - 1);
    Some((ix, iy))
}

/// Visits each `(flat_index, weight)` touched by a hit at `point` under `mode`.
///
/// Returns `true` if `point` is inside the grid extent (in which case the
/// visited weights sum to `1.0`), or `false` if `point` lies outside.
#[inline]
pub fn deposit_with(grid: &MapGrid, mode: SubBin, point: Vec2, mut visit: impl FnMut(usize, f64)) -> bool {
    match mode {
        SubBin::Nearest => match cell_of(grid, point) {
            Some((ix, iy)) => {
                visit(iy * grid.nx + ix, 1.0);
                true
            }
            None => false,
        },
        SubBin::CloudInCell => {
            let (Some(ux), Some(uy)) = (fraction_along(point.x, grid.x_mm), fraction_along(point.y, grid.y_mm)) else {
                return false;
            };
            let x = axis_weights(ux, grid.nx);
            let y = axis_weights(uy, grid.ny);
            for (ix, wx) in x {
                for (iy, wy) in y {
                    visit(iy * grid.nx + ix, wx * wy);
                }
            }
            true
        }
    }
}

/// Deposits `energy` at `point` into row-major cell-energy slice `bins`.
///
/// Returns `true` if `point` landed inside the grid, or `false` if it fell
/// outside (leaving `bins` untouched).
#[inline]
pub fn deposit_energy(grid: &MapGrid, mode: SubBin, point: Vec2, energy: f64, bins: &mut [f64]) -> bool {
    match mode {
        SubBin::Nearest => match cell_of(grid, point) {
            Some((ix, iy)) => {
                bins[iy * grid.nx + ix] += energy;
                true
            }
            None => false,
        },
        SubBin::CloudInCell => deposit_with(grid, mode, point, |index, weight| {
            bins[index] += energy * weight;
        }),
    }
}

impl Estimator for Binning {
    fn estimate(&self, grid: &MapGrid, samples: &[RaySample], _mesh: Option<&TubeMesh>) -> Result<IrradianceMap> {
        grid.validate()?;
        let mut bins = vec![0.0_f64; grid.len()];
        let mut hit_energy = 0.0_f64;
        let mut in_grid_energy = 0.0_f64;
        let mut outside_energy = 0.0_f64;

        for sample in samples {
            let Some(hit) = sample.hit else {
                continue;
            };
            hit_energy += sample.energy;
            if deposit_energy(grid, self.mode, hit, sample.energy, &mut bins) {
                in_grid_energy += sample.energy;
            } else {
                outside_energy += sample.energy;
            }
        }

        let inv_area = 1.0 / grid.cell_area();
        for cell in &mut bins {
            *cell *= inv_area;
        }

        Ok(IrradianceMap {
            grid: *grid,
            values: bins,
            uncertainty: None,
            peak_uncertainty: None,
            energy_report: EnergyReport {
                hit_energy,
                tube_energy: 0.0,
                margin_energy: 0.0,
                unmeshed_energy: 0.0,
                unmeshed_rays: 0,
                outside_energy,
                invalid_rays: 0,
                invalid_energy: 0.0,
            },
            folds: FoldReport::default(),
            sheets: SheetReport::default(),
            warnings: Vec::new(),
            peak_is_lower_bound: false,
            integrated_energy: in_grid_energy,
        })
    }

    fn estimate_sheets(
        &self,
        grid: &MapGrid,
        _source_points: &[Vec2],
        sheets: &[(u64, &[SheetHit])],
        _mesh: Option<&TubeMesh>,
    ) -> Result<IrradianceMap> {
        grid.validate()?;
        let mut bins = vec![0.0_f64; grid.len()];
        let mut hit_energy = 0.0_f64;
        let mut in_grid_energy = 0.0_f64;
        let mut outside_energy = 0.0_f64;

        for &(_, hits) in sheets {
            for h in hits {
                hit_energy += h.energy;
                if deposit_energy(grid, self.mode, h.hit, h.energy, &mut bins) {
                    in_grid_energy += h.energy;
                } else {
                    outside_energy += h.energy;
                }
            }
        }

        let inv_area = 1.0 / grid.cell_area();
        for cell in &mut bins {
            *cell *= inv_area;
        }

        Ok(IrradianceMap {
            grid: *grid,
            values: bins,
            uncertainty: None,
            peak_uncertainty: None,
            energy_report: EnergyReport {
                hit_energy,
                tube_energy: 0.0,
                margin_energy: 0.0,
                unmeshed_energy: 0.0,
                unmeshed_rays: 0,
                outside_energy,
                invalid_rays: 0,
                invalid_energy: 0.0,
            },
            folds: FoldReport::default(),
            sheets: SheetReport::default(),
            warnings: Vec::new(),
            peak_is_lower_bound: false,
            integrated_energy: in_grid_energy,
        })
    }
}
