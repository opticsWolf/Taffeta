//! The geometry of a curved detector of a scene.
//!
//! The local axes, the map coordinates and the area of a map cell are those of
//! [`taffeta_core::surface_map`], which also says what shapes are supported.
//! [`SensorMap`](crate::SensorMap) uses all three. The areas also serve any other
//! cell map over the detector's `(x, y)`, for example an
//! [`Eyebox`](crate::Eyebox): see [`sensor_cell_areas_mm2`].

use taffeta_core::irradiance::MapGrid;
use taffeta_core::surface_map::cell_areas_mm2;

use crate::error::{Error, Result};
use crate::scene::Scene;

pub use taffeta_core::surface_map::SensorCoordinates;

/// The true area in mm² of the detector surface inside every cell of `grid`,
/// row-major `[iy·nx + ix]`: [`cell_areas_mm2`] for a surface of a scene.
///
/// # Errors
/// [`Error::InvalidParameter`] if the surface is not in the scene, and for
/// everything [`cell_areas_mm2`] refuses. A grid that is not valid is an
/// [`Error::Core`].
pub fn sensor_cell_areas_mm2(
    scene: &Scene,
    detector: usize,
    grid: &MapGrid,
    coordinates: SensorCoordinates,
) -> Result<Vec<f64>> {
    let surface = scene
        .surface(detector)
        .ok_or_else(|| Error::InvalidParameter(format!("no surface with id {detector}")))?;
    grid.validate()?;
    cell_areas_mm2(&surface.surface.geometry, grid, coordinates).map_err(lift)
}

/// A refused parameter keeps its kind on the way up from the core.
pub(crate) fn lift(error: taffeta_core::Error) -> Error {
    match error {
        taffeta_core::Error::InvalidParameter(message) => Error::InvalidParameter(message),
        other => Error::Core(other),
    }
}
