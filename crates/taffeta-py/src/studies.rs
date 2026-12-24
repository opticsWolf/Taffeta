//! The studies: a singlet, a cemented achromat, a diffractive or reflective
//! slab, and a projector's source at a waveguide.
//!
//! These are `taffeta`'s own builders, which assemble rows and scenes from a
//! specification. Nothing is re-derived here; the binding converts and calls.

use pyo3::prelude::*;
use taffeta::core::Vec3;
use taffeta::lenses::{AchromatSpec, SingletSpec};
use taffeta::seq::FieldGroup;
use taffeta::waveguides::{CouplerRegion, DiffractiveSlabSpec, MirrorPlane, ReflectiveSlabSpec, SlabMedia};

use crate::error;
use crate::materials::Library;
use crate::sequential::{Field, Row, System};
use crate::waveguide::{Cascade, Face, Plate, Walls};

/// A singlet lens specification: focal length, glass, bending and thickness.
#[pyclass(module = "taffeta", name = "SingletSpec")]
#[derive(Clone)]
pub struct SingletDesign {
    /// The engine's specification.
    inner: SingletSpec,
}

#[pymethods]
impl SingletDesign {
    /// A plano-convex singlet of `focal_length_mm` in `glass`.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] for a zero or non-finite focal
    /// length.
    #[new]
    fn new(focal_length_mm: f64, glass: &str) -> PyResult<Self> {
        Ok(Self {
            inner: SingletSpec::new(focal_length_mm, glass).map_err(error::taffeta)?,
        })
    }

    /// The bending factor: `0.0` is equiconvex, `1.0` plano-convex.
    #[must_use]
    fn bending(&self, bending: f64) -> Self {
        Self {
            inner: self.inner.clone().bending(bending),
        }
    }

    /// The centre thickness in mm.
    #[must_use]
    fn thickness_mm(&self, center_thickness_mm: f64) -> Self {
        Self {
            inner: self.inner.clone().thickness_mm(center_thickness_mm),
        }
    }

    /// The clear semi-diameter in mm.
    #[must_use]
    fn semi_diameter_mm(&self, semi_diameter_mm: f64) -> Self {
        Self {
            inner: self.inner.clone().semi_diameter_mm(semi_diameter_mm),
        }
    }

    /// Leaves the image plane out, so nothing vignettes a field before the exit
    /// pupil a projector reads.
    #[must_use]
    fn without_image_plane(&self) -> Self {
        Self {
            inner: self.inner.clone().without_image_plane(),
        }
    }
}

/// A designed singlet: the radii it was solved for, and its back focal distance.
#[pyclass(module = "taffeta", name = "Singlet")]
#[derive(Clone)]
pub struct SingletLens {
    /// The engine's design.
    inner: taffeta::lenses::Singlet,
}

impl SingletLens {
    /// Wraps a design.
    pub fn wrap(inner: taffeta::lenses::Singlet) -> Self {
        Self { inner }
    }
}

#[pymethods]
impl SingletLens {
    /// Solves a specification into radii.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] for a glass the catalogue
    /// lacks or a specification the solve cannot satisfy.
    #[staticmethod]
    fn design(spec: &SingletDesign, catalogue: &Library) -> PyResult<Self> {
        Ok(Self {
            inner: taffeta::lenses::Singlet::design(&spec.inner, catalogue.inner()).map_err(error::taffeta)?,
        })
    }

    /// The sequential system the design builds.
    ///
    /// # Errors
    /// See [`SingletLens::design`].
    fn build(&self, catalogue: &Library) -> PyResult<System> {
        Ok(System::wrap(
            self.inner.build(catalogue.inner()).map_err(error::taffeta)?,
        ))
    }

    /// The front radius in mm.
    #[getter]
    fn front_radius_mm(&self) -> f64 {
        self.inner.front_radius_mm
    }

    /// The back radius in mm.
    #[getter]
    fn back_radius_mm(&self) -> f64 {
        self.inner.back_radius_mm
    }

    /// The back focal distance in mm.
    #[getter]
    fn back_focal_distance_mm(&self) -> f64 {
        self.inner.back_focal_distance_mm
    }

    fn __repr__(&self) -> String {
        format!(
            "<Singlet r1={:.6} r2={:.6} bfd={:.6}>",
            self.inner.front_radius_mm, self.inner.back_radius_mm, self.inner.back_focal_distance_mm
        )
    }
}

/// A cemented achromat specification: focal length, the crown and the flint.
#[pyclass(module = "taffeta", name = "AchromatSpec")]
#[derive(Clone)]
pub struct AchromatDesign {
    /// The engine's specification.
    inner: AchromatSpec,
}

#[pymethods]
impl AchromatDesign {
    /// An achromat of `focal_length_mm` from a crown and a flint glass.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] for a zero or non-finite focal
    /// length.
    #[new]
    fn new(focal_length_mm: f64, crown: &str, flint: &str) -> PyResult<Self> {
        Ok(Self {
            inner: AchromatSpec::new(focal_length_mm, crown, flint).map_err(error::taffeta)?,
        })
    }

    /// The crown and flint centre thicknesses in mm.
    #[must_use]
    fn thicknesses_mm(&self, crown_thickness_mm: f64, flint_thickness_mm: f64) -> Self {
        Self {
            inner: self
                .inner
                .clone()
                .thicknesses_mm(crown_thickness_mm, flint_thickness_mm),
        }
    }

    /// The clear semi-diameter in mm.
    #[must_use]
    fn semi_diameter_mm(&self, semi_diameter_mm: f64) -> Self {
        Self {
            inner: self.inner.clone().semi_diameter_mm(semi_diameter_mm),
        }
    }

    /// Leaves the image plane out, so nothing vignettes a field before the exit
    /// pupil a projector reads.
    #[must_use]
    fn without_image_plane(&self) -> Self {
        Self {
            inner: self.inner.clone().without_image_plane(),
        }
    }
}

/// A designed achromat: its three radii and its back focal distance.
#[pyclass(module = "taffeta", name = "Achromat")]
#[derive(Clone)]
pub struct AchromatLens {
    /// The engine's design.
    inner: taffeta::lenses::Achromat,
}

#[pymethods]
impl AchromatLens {
    /// Solves a specification into radii.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] for a glass the catalogue
    /// lacks, or a pair whose dispersions cannot achromatise it.
    #[staticmethod]
    fn design(spec: &AchromatDesign, catalogue: &Library) -> PyResult<Self> {
        Ok(Self {
            inner: taffeta::lenses::Achromat::design(&spec.inner, catalogue.inner()).map_err(error::taffeta)?,
        })
    }

    /// The sequential system the design builds.
    ///
    /// # Errors
    /// See [`AchromatLens::design`].
    fn build(&self, catalogue: &Library) -> PyResult<System> {
        Ok(System::wrap(
            self.inner.build(catalogue.inner()).map_err(error::taffeta)?,
        ))
    }

    /// The three radii in mm.
    #[getter]
    fn radii_mm(&self) -> (f64, f64, f64) {
        (self.inner.radii_mm[0], self.inner.radii_mm[1], self.inner.radii_mm[2])
    }

    /// The back focal distance in mm.
    #[getter]
    fn back_focal_distance_mm(&self) -> f64 {
        self.inner.back_focal_distance_mm
    }

    fn __repr__(&self) -> String {
        format!(
            "<Achromat radii=({:.6}, {:.6}, {:.6}) bfd={:.6}>",
            self.inner.radii_mm[0], self.inner.radii_mm[1], self.inner.radii_mm[2], self.inner.back_focal_distance_mm
        )
    }
}

/// A fold mirror: a tilted flat row.
///
/// # Errors
/// [`TaffetaError`][crate::error::TaffetaError] for an angle or a size the
/// builder refuses.
#[pyfunction]
#[pyo3(signature = (fold_deg, semi_diameter_mm = None))]
fn fold_mirror(fold_deg: f64, semi_diameter_mm: Option<f64>) -> PyResult<Row> {
    Ok(Row::wrap(
        taffeta::lenses::fold_mirror(fold_deg, semi_diameter_mm).map_err(error::taffeta)?,
    ))
}

/// The materials on each side of a slab.
#[pyclass(module = "taffeta", name = "SlabMedia", frozen)]
#[derive(Clone)]
pub struct Media {
    /// The engine's pair.
    inner: SlabMedia,
}

#[pymethods]
impl Media {
    /// A plate of index `n` in air.
    #[staticmethod]
    fn of_index(index: f64) -> Self {
        Self {
            inner: SlabMedia::of_index(index),
        }
    }

    /// A plate of a catalogue glass in air.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] for a glass the catalogue
    /// lacks.
    #[staticmethod]
    fn of_glass(catalogue: &Library, glass: &str) -> PyResult<Self> {
        Ok(Self {
            inner: SlabMedia::of_glass(catalogue.inner(), glass).map_err(error::taffeta)?,
        })
    }
}

/// A rectangular grating patch on a face.
#[pyclass(module = "taffeta", name = "CouplerRegion")]
#[derive(Clone)]
pub struct Coupler {
    /// The engine's region.
    inner: CouplerRegion,
}

#[pymethods]
impl Coupler {
    /// A patch centred at `(x_mm, y_mm)`, `2·half_width × 2·half_height` mm,
    /// working in order −1 with an efficiency of 0.5 until told otherwise.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] for a size that is not usable.
    #[new]
    fn new(center_x_mm: f64, center_y_mm: f64, half_width_mm: f64, half_height_mm: f64) -> PyResult<Self> {
        Ok(Self {
            inner: CouplerRegion::new(center_x_mm, center_y_mm, half_width_mm, half_height_mm)
                .map_err(error::taffeta)?,
        })
    }

    /// The grating vector's direction, radians from local `+x`.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] for a non-finite angle.
    fn azimuth_rad(&self, azimuth_rad: f64) -> PyResult<Self> {
        Ok(Self {
            inner: self.inner.clone().azimuth_rad(azimuth_rad).map_err(error::taffeta)?,
        })
    }

    /// The diffracted order and its efficiency.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] for an efficiency outside
    /// `[0, 1]`.
    fn order(&self, order: i32, efficiency: f64) -> PyResult<Self> {
        Ok(Self {
            inner: self.inner.clone().order(order, efficiency).map_err(error::taffeta)?,
        })
    }
}

/// A diffractive slab: thickness, grating period, couplers, size and rim.
#[pyclass(module = "taffeta", name = "DiffractiveSlabSpec")]
#[derive(Clone)]
pub struct DiffractiveSpec {
    /// The engine's specification.
    inner: DiffractiveSlabSpec,
}

#[pymethods]
impl DiffractiveSpec {
    /// A slab `thickness_mm` thick with a grating period of `period_mm`.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] for a period or thickness that
    /// is not positive and finite.
    #[new]
    fn new(thickness_mm: f64, period_mm: f64) -> PyResult<Self> {
        Ok(Self {
            inner: DiffractiveSlabSpec::new(thickness_mm, period_mm).map_err(error::taffeta)?,
        })
    }

    /// The face half-width and half-height in mm.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] for a size that is not usable.
    fn size(&self, half_width_mm: f64, half_height_mm: f64) -> PyResult<Self> {
        Ok(Self {
            inner: self
                .inner
                .clone()
                .size(half_width_mm, half_height_mm)
                .map_err(error::taffeta)?,
        })
    }

    /// The in-coupler region and the face it sits on.
    #[must_use]
    fn in_coupler(&self, region: &Coupler, face: &Face) -> Self {
        Self {
            inner: self.inner.clone().in_coupler(region.inner.clone(), face.inner()),
        }
    }

    /// The out-coupler region and the face it sits on.
    #[must_use]
    fn out_coupler(&self, region: &Coupler, face: &Face) -> Self {
        Self {
            inner: self.inner.clone().out_coupler(region.inner.clone(), face.inner()),
        }
    }

    /// The rim treatment.
    #[must_use]
    fn walls(&self, walls: &Walls) -> Self {
        Self {
            inner: self.inner.clone().walls(walls.inner()),
        }
    }

    /// The name prefix of the built surfaces.
    #[must_use]
    fn named(&self, name: &str) -> Self {
        Self {
            inner: self.inner.clone().named(name),
        }
    }
}

/// Builds a diffractive slab from a specification.
///
/// # Errors
/// [`TaffetaError`][crate::error::TaffetaError] for a region outside its face or a
/// scene the engine refuses.
#[pyfunction]
fn diffractive_slab(media: &Media, spec: &DiffractiveSpec) -> PyResult<Plate> {
    Ok(Plate::wrap(
        taffeta::waveguides::diffractive_slab(&media.inner, &spec.inner).map_err(error::taffeta)?,
    ))
}

/// One partial mirror plane of a reflective slab.
#[pyclass(module = "taffeta", name = "MirrorPlane")]
#[derive(Clone)]
pub struct MirrorPlaneSpec {
    /// The engine's plane.
    inner: MirrorPlane,
}

#[pymethods]
impl MirrorPlaneSpec {
    /// A mirror centred at `center_mm`, `2·half_width × 2·half_height` mm.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] for a size that is not usable.
    #[new]
    fn new(center_mm: (f64, f64, f64), half_width_mm: f64, half_height_mm: f64) -> PyResult<Self> {
        Ok(Self {
            inner: MirrorPlane::new(
                Vec3::new(center_mm.0, center_mm.1, center_mm.2),
                half_width_mm,
                half_height_mm,
            )
            .map_err(error::taffeta)?,
        })
    }

    /// A tilt of the plane's frame, in degrees.
    #[must_use]
    fn tilted(&self, x_deg: f64, y_deg: f64, z_deg: f64) -> Self {
        Self {
            inner: self.inner.clone().tilted((x_deg, y_deg, z_deg)),
        }
    }

    /// A fixed reflectance.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] for a reflectance outside
    /// `[0, 1]`.
    fn reflectance(&self, reflectance: f64) -> PyResult<Self> {
        Ok(Self {
            inner: self.inner.clone().reflectance(reflectance).map_err(error::taffeta)?,
        })
    }
}

/// A reflective slab: a cascade of partial mirrors between two faces.
#[pyclass(module = "taffeta", name = "ReflectiveSlabSpec")]
#[derive(Clone)]
pub struct ReflectiveSpec {
    /// The engine's specification.
    inner: ReflectiveSlabSpec,
}

#[pymethods]
impl ReflectiveSpec {
    /// A slab `thickness_mm` thick.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] for a thickness that is not
    /// positive and finite.
    #[new]
    fn new(thickness_mm: f64) -> PyResult<Self> {
        Ok(Self {
            inner: ReflectiveSlabSpec::new(thickness_mm).map_err(error::taffeta)?,
        })
    }

    /// The face half-width and half-height in mm.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] for a size that is not usable.
    fn size(&self, half_width_mm: f64, half_height_mm: f64) -> PyResult<Self> {
        Ok(Self {
            inner: self
                .inner
                .clone()
                .size(half_width_mm, half_height_mm)
                .map_err(error::taffeta)?,
        })
    }

    /// Appends a mirror plane.
    #[must_use]
    fn mirror(&self, mirror: &MirrorPlaneSpec) -> Self {
        Self {
            inner: self.inner.clone().mirror(mirror.inner.clone()),
        }
    }

    /// `count` parallel 45° splitters on a pitch, with the reflectances that make
    /// every reflected beam carry an equal share.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] for a zero count or a
    /// non-finite position.
    fn cascade(
        &self,
        count: usize,
        first_z_mm: f64,
        pitch_x_mm: f64,
        half_width_mm: f64,
        half_height_mm: f64,
    ) -> PyResult<Self> {
        Ok(Self {
            inner: self
                .inner
                .clone()
                .cascade(count, first_z_mm, pitch_x_mm, half_width_mm, half_height_mm)
                .map_err(error::taffeta)?,
        })
    }

    /// The name prefix of the built surfaces.
    #[must_use]
    fn named(&self, name: &str) -> Self {
        Self {
            inner: self.inner.clone().named(name),
        }
    }
}

/// Builds a reflective slab from a specification.
///
/// # Errors
/// [`TaffetaError`][crate::error::TaffetaError] for a mirror outside the plate or
/// a slab with no mirror at all.
#[pyfunction]
fn reflective_slab(media: &Media, spec: &ReflectiveSpec) -> PyResult<Cascade> {
    Ok(Cascade::wrap(
        taffeta::waveguides::reflective_slab(&media.inner, &spec.inner).map_err(error::taffeta)?,
    ))
}

/// A set of field points.
#[pyclass(module = "taffeta", name = "FieldGroup")]
#[derive(Clone)]
pub struct Fields {
    /// The engine's group.
    inner: FieldGroup,
}

#[pymethods]
impl Fields {
    #[new]
    fn new(fields: Vec<PyRef<'_, Field>>) -> Self {
        Self {
            inner: FieldGroup::new(fields.iter().map(|field| field.inner()).collect()),
        }
    }

    /// The axial field alone.
    #[staticmethod]
    fn on_axis() -> Self {
        Self {
            inner: FieldGroup::on_axis(),
        }
    }

    /// `count` fields spread over `±half_field_deg`.
    #[staticmethod]
    fn fan(half_field_deg: f64, count: usize) -> Self {
        Self {
            inner: FieldGroup::fan(half_field_deg, count),
        }
    }

    /// The fields as `(kind, x, y)` rows: kind 0 is an angle in degrees, 1 a
    /// height in mm.
    fn points(&self) -> Vec<(u8, f64, f64)> {
        self.inner
            .fields()
            .iter()
            .map(|field| {
                if let Some(angles) = field.angles_deg() {
                    (0, angles.x, angles.y)
                } else if let Some(height) = field.height_mm() {
                    (1, height.x, height.y)
                } else {
                    (0, 0.0, 0.0)
                }
            })
            .collect()
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }
}

impl Fields {
    /// Wraps a group another builder produced.
    pub fn wrap(inner: FieldGroup) -> Self {
        Self { inner }
    }
}

/// Where a projector looks, and from how far.
#[pyclass(module = "taffeta", name = "ProjectorPlacement", frozen)]
#[derive(Clone)]
pub struct Placement {
    /// The engine's placement.
    inner: taffeta::projector::ProjectorPlacement,
}

#[pymethods]
impl Placement {
    /// A projector aimed along `forward` at the in-coupler centre, `+y` up.
    #[new]
    fn new(in_coupler_center_mm: (f64, f64, f64), forward: (f64, f64, f64)) -> Self {
        Self {
            inner: taffeta::projector::ProjectorPlacement::new(
                Vec3::new(in_coupler_center_mm.0, in_coupler_center_mm.1, in_coupler_center_mm.2),
                Vec3::new(forward.0, forward.1, forward.2),
            ),
        }
    }

    /// The lens's up axis in the waveguide's frame.
    #[must_use]
    fn up(&self, up: (f64, f64, f64)) -> Self {
        Self {
            inner: self.inner.up(Vec3::new(up.0, up.1, up.2)),
        }
    }

    /// The distance from the launch plane back to the in-coupler, in mm.
    #[must_use]
    fn exit_pupil_gap_mm(&self, gap_mm: f64) -> Self {
        Self {
            inner: self.inner.exit_pupil_gap_mm(gap_mm),
        }
    }
}

/// The source a projector delivers, with the numbers that explain it.
#[pyclass(module = "taffeta", name = "ProjectorSource")]
pub struct Projector {
    /// The engine's source.
    inner: taffeta::projector::ProjectorSource,
}

#[pymethods]
impl Projector {
    /// The exit pupil's diameter in mm.
    #[getter]
    fn exit_pupil_diameter_mm(&self) -> f64 {
        self.inner.exit_pupil_diameter_mm
    }

    /// The exit pupil's distance in mm from the projector's last vertex.
    #[getter]
    fn exit_pupil_distance_mm(&self) -> f64 {
        self.inner.exit_pupil_distance_mm
    }

    /// The beam angles per grid axis, in degrees.
    fn beam_angles_deg(&self) -> (Vec<f64>, Vec<f64>) {
        self.inner.beam_angles_deg()
    }

    /// The beam angles per grid axis, in radians.
    #[getter]
    fn beam_angles_rad(&self) -> (Vec<f64>, Vec<f64>) {
        self.inner.beam_angles_rad.clone()
    }

    /// The source grid at the in-coupler, ready for a `Tracer`.
    fn grid(&self) -> crate::waveguide::Source {
        crate::waveguide::Source::wrap(self.inner.grid.clone())
    }

    fn __repr__(&self) -> String {
        format!(
            "<ProjectorSource exit pupil {:.6} mm at {:.6} mm>",
            self.inner.exit_pupil_diameter_mm, self.inner.exit_pupil_distance_mm
        )
    }
}

/// A projector's exit pupil and field angles as a source at a waveguide
/// in-coupler.
///
/// # Errors
/// [`TaffetaError`][crate::error::TaffetaError] for a field list that mixes angles
/// and heights, a degenerate placement, or a field the projector vignettes.
#[pyfunction]
fn projector_source(
    system: &System,
    fields: &Fields,
    wavelength_nm: f64,
    pupil_rings: usize,
    placement: &Placement,
) -> PyResult<Projector> {
    Ok(Projector {
        inner: taffeta::projector::projector_source(
            system.inner(),
            &fields.inner,
            wavelength_nm,
            pupil_rings,
            &placement.inner,
        )
        .map_err(error::taffeta)?,
    })
}

/// The 50 mm f/4.5 Cooke triplet `taffeta-seq` ships as a reference
/// prescription.
///
/// # Errors
/// [`SeqError`][crate::error::SeqError] for a glass the catalogue lacks.
#[pyfunction]
fn cooke_triplet_50mm(catalogue: &Library) -> PyResult<System> {
    Ok(System::wrap(
        taffeta::seq::presets::cooke_triplet_50mm(catalogue.inner()).map_err(error::seq)?,
    ))
}

/// The 100 mm f/2 Double Gauss `taffeta-seq` ships as a reference prescription.
///
/// # Errors
/// [`SeqError`][crate::error::SeqError] for a glass the catalogue lacks.
#[pyfunction]
fn double_gauss_100mm(catalogue: &Library) -> PyResult<System> {
    Ok(System::wrap(
        taffeta::seq::presets::double_gauss_100mm(catalogue.inner()).map_err(error::seq)?,
    ))
}

/// A plano-convex singlet from a radius, a semi-diameter and an image distance.
///
/// # Errors
/// [`SeqError`][crate::error::SeqError] for a glass the catalogue lacks or a row
/// the model cannot place.
#[pyfunction]
fn plano_convex(
    catalogue: &Library,
    radius_mm: f64,
    semi_diameter_mm: f64,
    thickness_mm: f64,
    glass: &str,
    image_distance_mm: f64,
) -> PyResult<System> {
    Ok(System::wrap(
        taffeta::seq::presets::plano_convex(
            catalogue.inner(),
            radius_mm,
            semi_diameter_mm,
            thickness_mm,
            glass,
            image_distance_mm,
        )
        .map_err(error::seq)?,
    ))
}

/// Registers the module's classes and functions.
///
/// # Errors
/// Propagates a failed `add_class`/`add_function`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<SingletDesign>()?;
    m.add_class::<SingletLens>()?;
    m.add_class::<AchromatDesign>()?;
    m.add_class::<AchromatLens>()?;
    m.add_class::<Media>()?;
    m.add_class::<Coupler>()?;
    m.add_class::<DiffractiveSpec>()?;
    m.add_class::<MirrorPlaneSpec>()?;
    m.add_class::<ReflectiveSpec>()?;
    m.add_class::<Fields>()?;
    m.add_class::<Placement>()?;
    m.add_class::<Projector>()?;
    m.add_function(wrap_pyfunction!(fold_mirror, m)?)?;
    m.add_function(wrap_pyfunction!(diffractive_slab, m)?)?;
    m.add_function(wrap_pyfunction!(reflective_slab, m)?)?;
    m.add_function(wrap_pyfunction!(projector_source, m)?)?;
    m.add_function(wrap_pyfunction!(cooke_triplet_50mm, m)?)?;
    m.add_function(wrap_pyfunction!(double_gauss_100mm, m)?)?;
    m.add_function(wrap_pyfunction!(plano_convex, m)?)?;
    Ok(())
}
