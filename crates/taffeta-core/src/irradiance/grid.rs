//! Detector grid geometry for irradiance maps.

use crate::error::{Error, Result};
use crate::types::Vec2;

/// A regular 2-D detector grid in detector-local millimetres.
///
/// Cells are indexed row-major (`iy * nx + ix`), with cell `(ix, iy)` centred
/// at `(x_mm.0 + (ix + 0.5) * dx, y_mm.0 + (iy + 0.5) * dy)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MapGrid {
    /// Extent along detector-local `x`, in mm (`x_mm.1 > x_mm.0`).
    pub x_mm: (f64, f64),
    /// Extent along detector-local `y`, in mm (`y_mm.1 > y_mm.0`).
    pub y_mm: (f64, f64),
    /// Number of cells along `x` (`nx >= 1`).
    pub nx: usize,
    /// Number of cells along `y` (`ny >= 1`).
    pub ny: usize,
}

impl MapGrid {
    /// Creates and validates a detector grid.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `nx == 0`, `ny == 0`, any bound is
    /// non-finite, or either extent is non-positive.
    pub fn new(x_mm: (f64, f64), y_mm: (f64, f64), nx: usize, ny: usize) -> Result<Self> {
        let grid = Self { x_mm, y_mm, nx, ny };
        grid.validate()?;
        Ok(grid)
    }

    /// Validates that the grid has positive finite extents and at least one
    /// cell per axis.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if any invariant is violated.
    pub fn validate(&self) -> Result<()> {
        if self.nx == 0 || self.ny == 0 {
            return Err(Error::InvalidParameter(
                "map grid needs at least one cell per axis".into(),
            ));
        }
        if !(self.x_mm.0.is_finite() && self.x_mm.1.is_finite() && self.y_mm.0.is_finite() && self.y_mm.1.is_finite()) {
            return Err(Error::InvalidParameter("map grid bounds must be finite".into()));
        }
        if self.x_mm.1 <= self.x_mm.0 {
            return Err(Error::InvalidParameter(format!(
                "map grid x extent must be positive, got ({}, {})",
                self.x_mm.0, self.x_mm.1
            )));
        }
        if self.y_mm.1 <= self.y_mm.0 {
            return Err(Error::InvalidParameter(format!(
                "map grid y extent must be positive, got ({}, {})",
                self.y_mm.0, self.y_mm.1
            )));
        }
        Ok(())
    }

    /// Builds a square grid centred on the bounding box of `points`, expanded
    /// by `padding_fraction` of its longer side on each side.
    ///
    /// For example, `padding_fraction = 0.05` makes the grid 10 % wider than
    /// the point cloud (5 % margin on each side), so beam edges and half-tube
    /// margins sit inside the map. If all points coincide, `min_span_mm` sets
    /// the fallback side length before padding.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `points` is empty, `nx == 0`, `ny == 0`,
    /// `padding_fraction` is negative or non-finite, or `min_span_mm` is not
    /// positive when all points coincide.
    pub fn around_points(
        points: &[Vec2],
        nx: usize,
        ny: usize,
        padding_fraction: f64,
        min_span_mm: f64,
    ) -> Result<Self> {
        if points.is_empty() {
            return Err(Error::InvalidParameter(
                "cannot size a map grid around zero points".into(),
            ));
        }
        if !(padding_fraction.is_finite() && padding_fraction >= 0.0) {
            return Err(Error::InvalidParameter(format!(
                "padding fraction must be finite and non-negative, got {padding_fraction}"
            )));
        }
        let mut min_x = f64::INFINITY;
        let mut max_x = f64::NEG_INFINITY;
        let mut min_y = f64::INFINITY;
        let mut max_y = f64::NEG_INFINITY;
        for p in points {
            if !(p.x.is_finite() && p.y.is_finite()) {
                return Err(Error::InvalidParameter("point coordinates must be finite".into()));
            }
            min_x = min_x.min(p.x);
            max_x = max_x.max(p.x);
            min_y = min_y.min(p.y);
            max_y = max_y.max(p.y);
        }
        let cx = 0.5 * (min_x + max_x);
        let cy = 0.5 * (min_y + max_y);
        let raw_span = (max_x - min_x).max(max_y - min_y);
        let span = if raw_span > 0.0 {
            raw_span
        } else {
            if !(min_span_mm.is_finite() && min_span_mm > 0.0) {
                return Err(Error::InvalidParameter(
                    "coincident points require a positive fallback span".into(),
                ));
            }
            min_span_mm
        };
        let half = 0.5 * span * (1.0 + 2.0 * padding_fraction);
        Self::new((cx - half, cx + half), (cy - half, cy + half), nx, ny)
    }

    /// Cell width along `x`, in mm.
    #[must_use]
    #[inline]
    pub fn dx(&self) -> f64 {
        #[allow(clippy::cast_precision_loss)]
        {
            (self.x_mm.1 - self.x_mm.0) / self.nx as f64
        }
    }

    /// Cell height along `y`, in mm.
    #[must_use]
    #[inline]
    pub fn dy(&self) -> f64 {
        #[allow(clippy::cast_precision_loss)]
        {
            (self.y_mm.1 - self.y_mm.0) / self.ny as f64
        }
    }

    /// Area of one grid cell (`dx * dy`), in mm².
    #[must_use]
    #[inline]
    pub fn cell_area(&self) -> f64 {
        self.dx() * self.dy()
    }

    /// Total number of cells (`nx * ny`).
    #[must_use]
    #[inline]
    pub fn len(&self) -> usize {
        self.nx * self.ny
    }

    /// Whether the grid has zero cells.
    #[must_use]
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.nx == 0 || self.ny == 0
    }

    /// Detector-local `x` coordinate of the centre of column `ix`, in mm.
    #[must_use]
    #[inline]
    pub fn center_x(&self, ix: usize) -> f64 {
        #[allow(clippy::cast_precision_loss)]
        {
            self.x_mm.0 + (ix as f64 + 0.5) * self.dx()
        }
    }

    /// Detector-local `y` coordinate of the centre of row `iy`, in mm.
    #[must_use]
    #[inline]
    pub fn center_y(&self, iy: usize) -> f64 {
        #[allow(clippy::cast_precision_loss)]
        {
            self.y_mm.0 + (iy as f64 + 0.5) * self.dy()
        }
    }

    /// Detector-local `(x, y)` coordinate of the centre of cell `(ix, iy)`, in mm.
    #[must_use]
    #[inline]
    pub fn cell_center(&self, ix: usize, iy: usize) -> Vec2 {
        Vec2::new(self.center_x(ix), self.center_y(iy))
    }

    /// Row-major flat index `iy * nx + ix`, or `None` if out of bounds.
    #[must_use]
    #[inline]
    pub fn index(&self, ix: usize, iy: usize) -> Option<usize> {
        if ix < self.nx && iy < self.ny {
            Some(iy * self.nx + ix)
        } else {
            None
        }
    }

    /// Whether `point` lies inside (or on the boundary of) the grid extent.
    #[must_use]
    #[inline]
    pub fn contains(&self, point: Vec2) -> bool {
        (self.x_mm.0..=self.x_mm.1).contains(&point.x) && (self.y_mm.0..=self.y_mm.1).contains(&point.y)
    }
}
