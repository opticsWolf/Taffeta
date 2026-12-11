// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-geometric/src/builder.rs
// (`SystemBuilder`, `BuildError`, the row model) (MIT OR Apache-2.0).
//!
//! A row builder for prescriptions.
//!
//! One [`Row`] describes one surface the way a lens table does: radius, the
//! thickness after it, the medium after it, its clear semi-diameter, its conic
//! constant, whether it is a mirror, and how it is tilted or decentered. Glass
//! names are resolved against a [`MaterialLibrary`] at build time, so a typo is
//! an error with a suggestion instead of silently becoming air.
//!
//! Changes from tpt: millimetres instead of metres, a mirror flag, a conic
//! constant, and a tilt/decenter column that becomes a
//! [`CoordinateBreak`](taffeta_core::CoordinateBreak) at the vertex; the
//! catalogue parameter is `taffeta-core`'s registry, so any materials crate can
//! fill it.

use std::sync::Arc;

use taffeta_core::material::{Material, MaterialLibrary, Vacuum};
use taffeta_core::types::Vec3;
use taffeta_core::{Aperture, Conic, CoordinateBreak, interaction, Surface};

use crate::error::{Result, SeqError};
use crate::system::{Conjugate, SeqSurface, SequentialSystem, SurfaceRole};

/// The medium after a row.
#[derive(Debug, Clone, PartialEq, Default)]
pub enum MediumSpec {
    /// Air, i.e. vacuum: the builder puts no material in the gap.
    #[default]
    Air,
    /// A name looked up in the catalogue.
    Glass(String),
    /// A constant real index, independent of wavelength.
    Index(f64),
}

impl MediumSpec {
    /// A glass by catalogue name.
    #[must_use]
    pub fn glass(name: impl Into<String>) -> Self {
        Self::Glass(name.into())
    }

    /// A constant index.
    #[must_use]
    pub fn index(index: f64) -> Self {
        Self::Index(index)
    }

    /// Whether the row declares air.
    #[must_use]
    pub fn is_air(&self) -> bool {
        matches!(self, Self::Air)
    }
}

/// One surface of a prescription table.
#[derive(Debug, Clone, PartialEq)]
pub struct Row {
    /// Radius of curvature in mm; `0.0` or infinite is a plane.
    pub radius_mm: f64,
    /// Distance along the axis to the next surface in mm.
    pub thickness_mm: f64,
    /// The medium after the surface.
    pub medium: MediumSpec,
    /// Clear semi-diameter in mm; `None` leaves the surface unbounded.
    pub semi_diameter_mm: Option<f64>,
    /// Conic constant of the base surface.
    pub conic_constant: f64,
    /// Whether the surface is a mirror (the axis folds after it).
    pub mirror: bool,
    /// Tilt about x, y and z in degrees, applied as a coordinate break at the
    /// vertex.
    pub tilt_deg: Vec3,
    /// Decenter along x, y and z in mm, applied as a coordinate break at the
    /// vertex.
    pub decenter_mm: Vec3,
}

impl Row {
    /// A plane, air, unbounded row with the given radius and thickness.
    #[must_use]
    pub fn new(radius_mm: f64, thickness_mm: f64) -> Self {
        Self {
            radius_mm,
            thickness_mm,
            medium: MediumSpec::Air,
            semi_diameter_mm: None,
            conic_constant: 0.0,
            mirror: false,
            tilt_deg: Vec3::zeros(),
            decenter_mm: Vec3::zeros(),
        }
    }

    /// Sets the medium after the surface to a catalogue glass.
    #[must_use]
    pub fn glass(mut self, name: impl Into<String>) -> Self {
        self.medium = MediumSpec::Glass(name.into());
        self
    }

    /// Sets the medium after the surface to a constant index.
    #[must_use]
    pub fn index(mut self, index: f64) -> Self {
        self.medium = MediumSpec::Index(index);
        self
    }

    /// Sets the clear semi-diameter in mm.
    #[must_use]
    pub fn semi_diameter(mut self, semi_diameter_mm: f64) -> Self {
        self.semi_diameter_mm = Some(semi_diameter_mm);
        self
    }

    /// Sets the conic constant.
    #[must_use]
    pub fn conic(mut self, conic_constant: f64) -> Self {
        self.conic_constant = conic_constant;
        self
    }

    /// Makes the row a mirror.
    #[must_use]
    pub fn mirror(mut self) -> Self {
        self.mirror = true;
        self
    }

    /// Tilts the row by `(x, y, z)` degrees at its vertex.
    #[must_use]
    pub fn tilt_deg(mut self, tilt_deg: Vec3) -> Self {
        self.tilt_deg = tilt_deg;
        self
    }

    /// Decenters the row by `(x, y, z)` mm.
    #[must_use]
    pub fn decenter_mm(mut self, decenter_mm: Vec3) -> Self {
        self.decenter_mm = decenter_mm;
        self
    }

    /// Whether the row carries a coordinate break.
    #[must_use]
    pub fn has_break(&self) -> bool {
        self.tilt_deg != Vec3::zeros() || self.decenter_mm != Vec3::zeros()
    }
}

/// Builds a [`SequentialSystem`] row by row.
#[derive(Debug, Clone, Default)]
pub struct SystemBuilder {
    object: Option<Arc<dyn Material>>,
    conjugate: Conjugate,
    stop_index: Option<usize>,
    rows: Vec<Row>,
}

impl SystemBuilder {
    /// An empty builder: vacuum object space, object at infinity.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the object-space medium.
    #[must_use]
    pub fn with_object(mut self, object: Arc<dyn Material>) -> Self {
        self.object = Some(object);
        self
    }

    /// Sets the object-space medium to a constant index.
    #[must_use]
    pub fn with_object_index(self, index: f64) -> Self {
        self.with_object(Arc::new(taffeta_core::material::Constant::real("object", index)))
    }

    /// Sets the conjugate.
    #[must_use]
    pub fn with_conjugate(mut self, conjugate: Conjugate) -> Self {
        self.conjugate = conjugate;
        self
    }

    /// Appends a row.
    #[must_use]
    pub fn row(mut self, row: Row) -> Self {
        self.rows.push(row);
        self
    }

    /// Appends a row with the given radius and thickness, in air.
    #[must_use]
    pub fn surface(self, radius_mm: f64, thickness_mm: f64) -> Self {
        self.row(Row::new(radius_mm, thickness_mm))
    }

    /// Declares row `index` the aperture stop; the built row's
    /// [`SurfaceRole`] becomes [`SurfaceRole::Stop`].
    #[must_use]
    pub fn with_stop(mut self, index: usize) -> Self {
        self.stop_index = Some(index);
        self
    }

    /// The rows so far.
    #[must_use]
    pub fn rows(&self) -> &[Row] {
        &self.rows
    }

    /// Builds the system, resolving every glass name.
    ///
    /// # Errors
    /// [`SeqError::NoSurfaces`] for an empty table, [`SeqError::InvalidSurface`]
    /// for a non-finite radius or thickness or a non-positive semi-diameter,
    /// [`SeqError::UnknownGlass`] for a name the catalogue does not hold,
    /// [`SeqError::IndexOutOfRange`] when [`SystemBuilder::with_stop`] names a
    /// row that is not there, and [`SeqError::Core`] when a conic, frame or
    /// break cannot be built.
    pub fn build(&self, catalogue: &MaterialLibrary) -> Result<SequentialSystem> {
        if self.rows.is_empty() {
            return Err(SeqError::NoSurfaces);
        }
        let object = self.object.clone().unwrap_or_else(|| Arc::new(Vacuum));
        let mut system = SequentialSystem::new(object.clone(), self.conjugate);
        let mut current: Arc<dyn Material> = object;
        for (index, row) in self.rows.iter().enumerate() {
            if !row.radius_mm.is_finite() && !row.radius_mm.is_infinite() {
                return Err(SeqError::surface(index, "radius must be finite"));
            }
            if !row.thickness_mm.is_finite() {
                return Err(SeqError::surface(index, "thickness must be finite"));
            }
            if let Some(sd) = row.semi_diameter_mm
                && !(sd.is_finite() && sd > 0.0)
            {
                return Err(SeqError::surface(index, "semi-diameter must be positive and finite"));
            }
            let geometry: Arc<dyn taffeta_core::Geometry> = if row.radius_mm == 0.0
                || row.radius_mm.is_infinite()
            {
                Arc::new(Conic::plane())
            } else {
                Arc::new(Conic::from_radius(row.radius_mm, row.conic_constant)?)
            };
            let interaction: Arc<dyn taffeta_core::Interaction> = if row.mirror {
                Arc::new(interaction::Reflective::default())
            } else {
                Arc::new(interaction::Refractive::default())
            };
            let mut surface = Surface::new(geometry, interaction);
            if let Some(sd) = row.semi_diameter_mm {
                surface = surface.with_aperture(Aperture::circular(sd));
            }
            let mut entry = if row.mirror {
                // A mirror returns the ray into the medium it came from.
                SeqSurface::new(surface, Arc::clone(&current), row.thickness_mm)
            } else {
                let medium = resolve_medium(&row.medium, catalogue)?;
                let entry = SeqSurface::new(surface, Arc::clone(&medium), row.thickness_mm);
                current = medium;
                entry
            };
            if row.has_break() {
                entry = entry.with_break(CoordinateBreak::new(row.decenter_mm, row.tilt_deg));
            }
            system.push(entry);
        }
        if let Some(index) = self.stop_index {
            let count = system.len();
            let stop = system
                .surfaces
                .get_mut(index)
                .ok_or(crate::SeqError::IndexOutOfRange { index, count })?;
            stop.role = SurfaceRole::Stop;
        }
        system.validate()?;
        Ok(system)
    }
}

/// Resolves a medium specification against the catalogue.
fn resolve_medium(spec: &MediumSpec, catalogue: &MaterialLibrary) -> Result<Arc<dyn Material>> {
    match spec {
        MediumSpec::Air => Ok(Arc::new(Vacuum)),
        MediumSpec::Index(index) => {
            if !index.is_finite() {
                return Err(SeqError::Analysis("a constant index must be finite".into()));
            }
            if (*index - 1.0).abs() < f64::EPSILON {
                return Ok(Arc::new(Vacuum));
            }
            Ok(Arc::new(taffeta_core::material::Constant::real(
                format!("n={index}"),
                *index,
            )))
        }
        MediumSpec::Glass(name) => catalogue.get(name).ok_or_else(|| SeqError::UnknownGlass {
            name: name.clone(),
            suggestion: catalogue.closest_name(name).map(str::to_string),
        }),
    }
}
