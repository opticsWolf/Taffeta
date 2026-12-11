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
    /// Whether the clear semi-diameter is solved from the ray footprint
    /// ([`Row::solve_semi_diameter`]) instead of being pinned here.
    pub semi_diameter_solved: bool,
    /// Conic constant of the base surface.
    pub conic_constant: f64,
    /// Even polynomial terms added to the base conic, in `1/mm^(2i−1)`.
    ///
    /// The first entry is the coefficient of r², the second of r⁴, and so on —
    /// the ordering of [`taffeta_core::geometry::Asphere::even_coefficients`].
    /// Empty is a plain [`Conic`].
    pub even_asphere: Vec<f64>,
    /// Whether the surface is a mirror (the axis folds after it).
    pub mirror: bool,
    /// Whether the row is a reference plane: a `PassThrough` face that does
    /// nothing to the ray and leaves the medium as it found it.
    ///
    /// [`Row::dummy`] sets it. The built row's [`SurfaceRole`] is
    /// [`SurfaceRole::Dummy`], so it is not an optical surface for the focal
    /// distances, and a ray that runs past it is not blocked by it.
    pub pass_through: bool,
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
            semi_diameter_solved: false,
            conic_constant: 0.0,
            even_asphere: Vec::new(),
            mirror: false,
            pass_through: false,
            tilt_deg: Vec3::zeros(),
            decenter_mm: Vec3::zeros(),
        }
    }

    /// Sets the distance along the axis to the next surface, in mm.
    ///
    /// The builder's row order carries the gap, so a row a caller creates in
    /// advance — a fold mirror, say — needs this to say how far the folded leg
    /// runs before the next surface.
    #[must_use]
    pub fn thickness(mut self, thickness_mm: f64) -> Self {
        self.thickness_mm = thickness_mm;
        self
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

    /// Leaves the clear semi-diameter to
    /// [`SequentialSystem::solve_semi_diameters`](crate::SequentialSystem::solve_semi_diameters).
    ///
    /// Any semi-diameter [`Row::semi_diameter`] also sets is built into the row
    /// but marked solved, so the solve replaces it; without one the surface
    /// starts unbounded.
    #[must_use]
    pub fn solve_semi_diameter(mut self) -> Self {
        self.semi_diameter_solved = true;
        self
    }

    /// Sets the conic constant.
    #[must_use]
    pub fn conic(mut self, conic_constant: f64) -> Self {
        self.conic_constant = conic_constant;
        self
    }

    /// Adds even polynomial terms to the base conic, making the row an even
    /// asphere.
    ///
    /// The coefficients are those of r², r⁴, r⁶, … in `1/mm^(2i−1)`, the
    /// ordering of [`taffeta_core::geometry::Asphere::even_coefficients`]: a
    /// surface whose lowest term is r⁴ starts with a zero. Without a call, or
    /// with an empty list, the row is the plain [`Conic`] of its radius and
    /// [`Row::conic`] constant.
    #[must_use]
    pub fn even_asphere(mut self, coefficients: impl Into<Vec<f64>>) -> Self {
        self.even_asphere = coefficients.into();
        self
    }

    /// Whether the row carries even asphere terms.
    #[must_use]
    pub fn is_asphere(&self) -> bool {
        !self.even_asphere.is_empty()
    }

    /// Makes the row a mirror.
    #[must_use]
    pub fn mirror(mut self) -> Self {
        self.mirror = true;
        self
    }

    /// Makes the row a reference plane: a `PassThrough` surface that does
    /// nothing to the ray and keeps the medium it found.
    ///
    /// This is a row for a position and an orientation, not for a face — the
    /// vertex a coordinate break pivots on, and the gap that a break with a
    /// thickness of its own runs along. It is built with
    /// [`SurfaceRole::Dummy`](crate::SurfaceRole), so it is not an optical
    /// surface for [`ResolvedSystem::last_optical_index`](crate::ResolvedSystem::last_optical_index),
    /// it takes no clear aperture and it cannot vignette or block a ray.
    #[must_use]
    pub fn dummy(mut self) -> Self {
        self.pass_through = true;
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
            let geometry: Arc<dyn taffeta_core::Geometry> = if row.is_asphere() {
                // A flat asphere base is legitimate (a polynomial phase plate),
                // and `Asphere::from_radius` refuses a zero radius, so the
                // curvature is taken from the radius here.
                let curvature = if row.radius_mm == 0.0 || row.radius_mm.is_infinite() {
                    0.0
                } else {
                    1.0 / row.radius_mm
                };
                Arc::new(taffeta_core::geometry::Asphere::from_curvature(
                    curvature,
                    row.conic_constant,
                    row.even_asphere.clone(),
                )?)
            } else if row.radius_mm == 0.0 || row.radius_mm.is_infinite() {
                Arc::new(Conic::plane())
            } else {
                Arc::new(Conic::from_radius(row.radius_mm, row.conic_constant)?)
            };
            let interaction: Arc<dyn taffeta_core::Interaction> = if row.pass_through {
                Arc::new(interaction::PassThrough)
            } else if row.mirror {
                Arc::new(interaction::Reflective::default())
            } else {
                Arc::new(interaction::Refractive::default())
            };
            let mut surface = Surface::new(geometry, interaction);
            if let Some(sd) = row.semi_diameter_mm {
                surface = surface.with_aperture(Aperture::circular(sd));
            }
            let mut entry = if row.pass_through {
                // A reference plane is transparent: it neither acts on the ray
                // nor changes the medium the next row is measured in.
                SeqSurface::new(surface, Arc::clone(&current), row.thickness_mm)
                    .with_role(SurfaceRole::Dummy)
            } else if row.mirror {
                // A mirror returns the ray into the medium it came from.
                SeqSurface::new(surface, Arc::clone(&current), row.thickness_mm)
            } else {
                let medium = resolve_medium(&row.medium, catalogue)?;
                let entry = SeqSurface::new(surface, Arc::clone(&medium), row.thickness_mm);
                current = medium;
                entry
            };
            if row.semi_diameter_solved {
                entry = entry.with_solved_semi_diameter();
            }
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

#[cfg(test)]
mod tests {
    use super::*;
    use taffeta_core::material::Constant;

    fn air_catalogue() -> MaterialLibrary {
        let mut catalogue = MaterialLibrary::new();
        catalogue.insert(Arc::new(Constant::real("air", 1.0)));
        catalogue
    }

    #[test]
    fn a_row_without_terms_is_the_plain_conic() -> Result<()> {
        let system = SystemBuilder::new()
            .row(Row::new(100.0, 10.0).conic(-1.0))
            .build(&air_catalogue())?;
        let resolved = system.resolve()?;
        let sag = resolved.surfaces()[0].surface.geometry.sag(10.0, 0.0);
        // The parabola z = c·r² / 2 with c = 0.01 at r = 10 mm, the same value
        // `taffeta_core`'s own parabola test gives.
        assert!(sag.is_some_and(|s| (s - 0.5).abs() < 1e-12), "{sag:?}");
        assert!(!Row::new(1.0, 1.0).is_asphere());
        Ok(())
    }

    #[test]
    fn an_asphere_row_adds_its_polynomial_terms() -> Result<()> {
        let row = Row::new(0.0, 10.0).even_asphere([0.0, 1e-4]);
        assert!(row.is_asphere());
        let system = SystemBuilder::new().row(row).build(&air_catalogue())?;
        let resolved = system.resolve()?;
        let geometry = &resolved.surfaces()[0].surface.geometry;
        assert!(geometry.is_rotationally_symmetric());
        // A flat base and a single r⁴ term: z = 1e-4 · r⁴.
        let sag = geometry.sag(2.0, 0.0).ok_or(SeqError::Analysis("no sag".into()))?;
        assert!((sag - 1e-4 * 16.0).abs() < 1e-15, "{sag}");
        Ok(())
    }

    #[test]
    fn a_dummy_row_is_a_reference_plane() -> Result<()> {
        // It carries a vertex and a gap and nothing else: no power, no loss, no
        // effect on the medium the next row is measured in.
        let system = SystemBuilder::new()
            .row(Row::new(100.0, 5.0).glass("air"))
            .row(Row::new(0.0, 12.0).dummy().tilt_deg(Vec3::new(45.0, 0.0, 0.0)))
            .row(Row::new(0.0, 0.0))
            .build(&air_catalogue())?;
        assert_eq!(system.surfaces[1].role, SurfaceRole::Dummy);
        let resolved = system.resolve()?;
        let dummy = &resolved.surfaces()[1];
        assert_eq!(dummy.kind(), taffeta_core::InteractionKind::PassThrough);
        assert!((dummy.paraxial_power(1.0, 1.5, 587.5618)).abs() < 1e-15, "no power");
        // The gap runs along the frame the break turned, and the medium the next
        // row sees is the one before the reference plane.
        let origin = dummy.vertex();
        let next = resolved.surfaces()[2].vertex();
        let expected = origin + dummy.frame().axis() * 12.0;
        assert!((next - expected).norm() < 1e-12, "{next:?} against {expected:?}");
        assert!((resolved.index_before(2, 587.5618)? - 1.0).abs() < 1e-15);
        Ok(())
    }
}
