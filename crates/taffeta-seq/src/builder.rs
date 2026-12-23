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
//! [`CoordinateBreak`] at the vertex; the
//! catalogue parameter is `taffeta-core`'s registry, so any materials crate can
//! fill it.

use std::sync::Arc;

use taffeta_core::coating::Coating;
use taffeta_core::geometry::{Biconic, Shape, Toroidal};
use taffeta_core::material::{GradientMedium, GradientProfile, Material, MaterialLibrary, Vacuum};
use taffeta_core::phase::{LinearGrating, RadialPhase};
use taffeta_core::snell::Side;
use taffeta_core::types::Vec3;
use taffeta_core::{Aperture, Conic, CoordinateBreak, Surface, interaction};

use crate::error::{Result, SeqError};
use crate::system::{AxisConvention, Conjugate, SeqSurface, SequentialSystem, SurfaceRole};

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
    /// An index that varies with position, measured from the row's vertex.
    Gradient {
        /// The medium at the vertex, which gives the dispersion.
        base: Box<MediumSpec>,
        /// The departure from it.
        profile: GradientProfile,
    },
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

    /// This medium with an index that varies with position.
    #[must_use]
    pub fn with_gradient(self, profile: GradientProfile) -> Self {
        Self::Gradient {
            base: Box::new(self),
            profile,
        }
    }

    /// Whether the row declares air.
    #[must_use]
    pub fn is_air(&self) -> bool {
        matches!(self, Self::Air)
    }
}

/// A diffraction grating on a row: its period, the order the trace follows and
/// the direction it disperses in.
///
/// The row's own radius and conic are the grating's substrate — a curved
/// grating is a conic with a phase on it — and the phase itself is
/// [`taffeta_core::phase::LinearGrating`], so the workspace keeps exactly one
/// grating equation and it is core's.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Grating {
    /// Line spacing in mm, i.e. the inverse of the line density.
    pub period_mm: f64,
    /// The order the sequential trace follows.
    pub order: i32,
    /// Direction of the grating vector in the surface frame, radians from
    /// local `+x`.
    ///
    /// [`Grating::new`] puts it along local `+y`, which is how a Zemax
    /// `DGRATING` disperses: a negative order then lands at negative `y`, and a
    /// meridional bundle is the one that is spread out.
    pub angle_rad: f64,
}

impl Grating {
    /// A grating of `period_mm` diffracting into `order`, dispersing along
    /// local `+y`.
    #[must_use]
    pub fn new(period_mm: f64, order: i32) -> Self {
        Self {
            period_mm,
            order,
            angle_rad: core::f64::consts::FRAC_PI_2,
        }
    }

    /// Disperses along local `+x` instead of `+y`.
    #[must_use]
    pub fn along_x(mut self) -> Self {
        self.angle_rad = 0.0;
        self
    }

    /// The phase profile the trace applies.
    #[must_use]
    pub fn phase(&self) -> LinearGrating {
        LinearGrating {
            period_mm: self.period_mm,
            angle_rad: self.angle_rad,
        }
    }
}

/// A rotationally symmetric diffractive structure on a row: a diffractive lens
/// or the kinoform of a hybrid lens.
#[derive(Debug, Clone, PartialEq)]
pub struct DiffractiveLens {
    /// The phase added at the surface, in radians for the first order.
    pub phase: RadialPhase,
    /// The order the sequential trace follows.
    pub order: i32,
}

/// A shared surface coating. Equality compares the identity of the model.
#[derive(Debug, Clone)]
pub struct RowCoating(pub Arc<dyn Coating>);

impl PartialEq for RowCoating {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.0, &other.0)
    }
}

/// A biconic surface profile: independent radii and conic constants along
/// the local `x` and `y` meridians.
///
/// A cylinder is the special case with one radius infinite (a flat
/// meridian): power in one meridian only. Radii follow the row convention —
/// `f64::INFINITY` is a flat meridian; a zero radius is refused at build.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BiconicSpec {
    /// Radius of curvature along `x`, in mm (`f64::INFINITY` = flat in `x`).
    pub radius_x_mm: f64,
    /// Conic constant along `x`.
    pub conic_x: f64,
    /// Radius of curvature along `y`, in mm (`f64::INFINITY` = flat in `y`).
    pub radius_y_mm: f64,
    /// Conic constant along `y`.
    pub conic_y: f64,
}

/// A toroidal surface profile: a base conic in the `y`–`z` plane swept about
/// an axis parallel to `y` at the rotation radius.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ToroidalSpec {
    /// Radius of the rotation in mm; its reciprocal is the `x`-meridian
    /// curvature. Infinite is a cylinder, flat along `x`; zero is refused.
    pub rotation_radius_mm: f64,
    /// Base-curve radius in the `y`–`z` plane, in mm (`f64::INFINITY` = a
    /// flat base curve).
    pub base_radius_mm: f64,
    /// Base-curve conic constant.
    pub base_conic: f64,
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
    /// A clear aperture that is not a centred circle: a ring, a rectangle, a
    /// decentered shape. Set by [`Row::aperture`]; takes precedence over
    /// `semi_diameter_mm`.
    pub aperture: Option<Aperture>,
    /// Whether the row is the aperture stop. The first such row counts, unless
    /// [`SystemBuilder::with_stop`] names another.
    pub stop: bool,
    /// Whether the row is the image surface, which has to be the last one. It
    /// leaves the light and its medium alone.
    pub image: bool,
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
    /// Odd polynomial terms added to the base conic, in `1/mm^(2j−2)`.
    ///
    /// The first entry is the coefficient of r¹, the second of r³, and so on —
    /// the ordering of [`taffeta_core::geometry::Asphere::odd_coefficients`].
    /// Empty is an even asphere.
    pub odd_asphere: Vec<f64>,
    /// A biconic profile (independent `x`/`y` meridians), when the surface
    /// is one. Set by [`Row::biconic`]; takes precedence over `radius_mm` /
    /// `conic_constant`, and cannot combine with asphere terms.
    pub biconic: Option<BiconicSpec>,
    /// A toroidal profile, when the surface is one. Set by
    /// [`Row::toroidal`]; takes precedence over `radius_mm` /
    /// `conic_constant`, and cannot combine with asphere terms or a biconic.
    pub toroidal: Option<ToroidalSpec>,
    /// Any other built-in surface shape, given by its full prescription. Set
    /// by [`Row::shape`]; takes precedence over `radius_mm` /
    /// `conic_constant`, and cannot combine with asphere terms, a biconic or a
    /// toroidal profile.
    pub shape: Option<Shape>,
    /// Focal length in mm of an ideal thin lens, when the row is one. Set by
    /// [`Row::thin_lens`].
    pub thin_lens_mm: Option<f64>,
    /// A diffractive lens on the surface, if it has one. Set by
    /// [`Row::diffractive_lens`].
    pub diffractive_lens: Option<DiffractiveLens>,
    /// Whether the surface is a mirror (the axis folds after it).
    pub mirror: bool,
    /// Whether the row is a reference plane: a `PassThrough` face that does
    /// nothing to the ray and leaves the medium as it found it.
    ///
    /// [`Row::dummy`] sets it. The built row's [`SurfaceRole`] is
    /// [`SurfaceRole::Dummy`], so it is not an optical surface for the focal
    /// distances, and a ray that runs past it is not blocked by it.
    pub pass_through: bool,
    /// A diffraction grating on the surface, if it has one.
    ///
    /// [`Row::grating`] sets it: the built row's interaction is
    /// [`taffeta_core::interaction::Diffractive`], transmitting into the
    /// grating's order, or reflecting into it when the row is also a mirror.
    pub grating: Option<Grating>,
    /// A coating applied at the built surface.
    pub coating: Option<RowCoating>,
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
            aperture: None,
            stop: false,
            image: false,
            semi_diameter_solved: false,
            conic_constant: 0.0,
            even_asphere: Vec::new(),
            odd_asphere: Vec::new(),
            biconic: None,
            toroidal: None,
            shape: None,
            thin_lens_mm: None,
            diffractive_lens: None,
            mirror: false,
            pass_through: false,
            grating: None,
            coating: None,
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

    /// Gives the medium after the surface an index that varies with position.
    /// Call it after the medium itself is set.
    #[must_use]
    pub fn gradient(mut self, profile: GradientProfile) -> Self {
        self.medium = self.medium.with_gradient(profile);
        self
    }

    /// Sets the coating applied at the built surface.
    #[must_use]
    pub fn coating(mut self, coating: Arc<dyn Coating>) -> Self {
        self.coating = Some(RowCoating(coating));
        self
    }

    /// Sets the clear semi-diameter in mm.
    #[must_use]
    pub fn semi_diameter(mut self, semi_diameter_mm: f64) -> Self {
        self.semi_diameter_mm = Some(semi_diameter_mm);
        self
    }

    /// Sets a clear aperture of any shape, in the surface's own frame.
    #[must_use]
    pub fn aperture(mut self, aperture: Aperture) -> Self {
        self.aperture = Some(aperture);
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

    /// Adds odd polynomial terms to the row, making it an odd or extended
    /// asphere.
    ///
    /// The coefficients are those of r¹, r³, r⁵, … in `1/mm^(2j−2)`, the
    /// ordering of [`taffeta_core::geometry::Asphere::odd_coefficients`].
    #[must_use]
    pub fn odd_asphere(mut self, coefficients: impl Into<Vec<f64>>) -> Self {
        self.odd_asphere = coefficients.into();
        self
    }

    /// Whether the row carries even or odd asphere terms.
    #[must_use]
    pub fn is_asphere(&self) -> bool {
        !self.even_asphere.is_empty() || !self.odd_asphere.is_empty()
    }

    /// Makes the row a biconic: independent radii and conic constants along
    /// the local `x` and `y` meridians, Zemax `BICONICX` style.
    ///
    /// A cylinder along `x` is `radius_y_mm = f64::INFINITY` (power in `x`
    /// only); along `y`, the `x` radius is infinite. The row's `radius_mm` /
    /// `conic_constant` mirror the `x` meridian for reporting, but the biconic
    /// profile is what builds.
    #[must_use]
    pub fn biconic(mut self, radius_x_mm: f64, conic_x: f64, radius_y_mm: f64, conic_y: f64) -> Self {
        self.radius_mm = radius_x_mm;
        self.conic_constant = conic_x;
        self.biconic = Some(BiconicSpec {
            radius_x_mm,
            conic_x,
            radius_y_mm,
            conic_y,
        });
        self
    }

    /// Makes the row a toroid: a base conic in the `y`–`z` plane (radius
    /// `base_radius_mm`, conic `base_conic`) swept about an axis parallel to
    /// `y` at `rotation_radius_mm`.
    #[must_use]
    pub fn toroidal(mut self, rotation_radius_mm: f64, base_radius_mm: f64, base_conic: f64) -> Self {
        self.radius_mm = base_radius_mm;
        self.conic_constant = base_conic;
        self.toroidal = Some(ToroidalSpec {
            rotation_radius_mm,
            base_radius_mm,
            base_conic,
        });
        self
    }

    /// Gives the row any built-in surface shape by its full prescription: an
    /// XY polynomial, Zernike or Forbes surface, a Powell roof, an axicon, a
    /// Fresnel lens.
    #[must_use]
    pub fn shape(mut self, shape: impl Into<Shape>) -> Self {
        self.shape = Some(shape.into());
        self
    }

    /// Makes the row an ideal thin lens of the given focal length in mm.
    #[must_use]
    pub fn thin_lens(mut self, focal_length_mm: f64) -> Self {
        self.thin_lens_mm = Some(focal_length_mm);
        self
    }

    /// Puts a diffractive lens on the row, followed in `order`.
    ///
    /// The row keeps its own shape and glass: they are the substrate the
    /// structure sits on. On a [`Row::mirror`] the order is reflected.
    #[must_use]
    pub fn diffractive_lens(mut self, phase: RadialPhase, order: i32) -> Self {
        self.diffractive_lens = Some(DiffractiveLens { phase, order });
        self
    }

    /// Whether the row carries a biconic or toroidal profile.
    #[must_use]
    pub fn is_anamorphic(&self) -> bool {
        self.biconic.is_some() || self.toroidal.is_some()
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

    /// Makes the row the aperture stop.
    #[must_use]
    pub fn stop(mut self) -> Self {
        self.stop = true;
        self
    }

    /// Makes the row the image surface.
    #[must_use]
    pub fn image(mut self) -> Self {
        self.image = true;
        self
    }

    /// Puts a diffraction grating on the row.
    ///
    /// The built interaction is [`taffeta_core::interaction::Diffractive`]:
    /// the light leaves the row in `grating.order`, and only in that order,
    /// because a `.zmx` `DGRATING` gives a density and an order and no
    /// efficiency model. A row that is also a [`Row::mirror`] reflects its
    /// order instead of transmitting it; a [`Row::dummy`] row cannot carry one,
    /// since a reference plane does nothing to the light.
    #[must_use]
    pub fn grating(mut self, grating: Grating) -> Self {
        self.grating = Some(grating);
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
    object_medium: MediumSpec,
    conjugate: Conjugate,
    axis: AxisConvention,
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

    /// Sets the object-space medium as a row states its own, resolved when the
    /// system is built. [`SystemBuilder::with_object`] takes precedence.
    #[must_use]
    pub fn with_object_medium(mut self, medium: MediumSpec) -> Self {
        self.object_medium = medium;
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

    /// Says how the gaps after a mirror are written.
    #[must_use]
    pub fn with_axis_convention(mut self, axis: AxisConvention) -> Self {
        self.axis = axis;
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
        let object = match &self.object {
            Some(object) => Arc::clone(object),
            None => resolve_medium(&self.object_medium, catalogue)?,
        };
        let mut system = SequentialSystem::new(object.clone(), self.conjugate).with_axis_convention(self.axis);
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
            if row.biconic.is_some() && row.toroidal.is_some() {
                return Err(SeqError::surface(index, "a row cannot be both biconic and toroidal"));
            }
            if row.is_anamorphic() && row.is_asphere() {
                return Err(SeqError::surface(
                    index,
                    "a biconic or toroidal profile cannot carry radial asphere terms; the row \
                     model has no such surface",
                ));
            }
            if let Some(spec) = &row.biconic
                && [spec.conic_x, spec.conic_y].iter().any(|value| !value.is_finite())
            {
                return Err(SeqError::surface(index, "biconic conic constants must be finite"));
            }
            if let Some(spec) = &row.toroidal
                && !(spec.rotation_radius_mm.abs() >= 1e-12 && spec.base_conic.is_finite())
            {
                return Err(SeqError::surface(
                    index,
                    "a toroidal profile needs a non-zero rotation radius and a finite base conic",
                ));
            }
            if row.shape.is_some() && (row.is_anamorphic() || row.is_asphere()) {
                return Err(SeqError::surface(
                    index,
                    "a row with an explicit shape cannot also carry asphere terms, a biconic or a toroidal profile",
                ));
            }
            check_interaction(index, row)?;
            let geometry: Arc<dyn taffeta_core::Geometry> = if let Some(shape) = &row.shape {
                shape.clone().into_geometry()
            } else if let Some(spec) = &row.biconic {
                Arc::new(Biconic::from_radii(
                    spec.radius_x_mm,
                    spec.conic_x,
                    spec.radius_y_mm,
                    spec.conic_y,
                )?)
            } else if let Some(spec) = &row.toroidal {
                Arc::new(Toroidal::from_radii(
                    spec.rotation_radius_mm,
                    spec.base_radius_mm,
                    spec.base_conic,
                )?)
            } else if row.is_asphere() {
                // A flat asphere base is legitimate (a polynomial phase plate),
                // and `Asphere::from_radius` refuses a zero radius, so the
                // curvature is taken from the radius here.
                let curvature = if row.radius_mm == 0.0 || row.radius_mm.is_infinite() {
                    0.0
                } else {
                    1.0 / row.radius_mm
                };
                let asphere = taffeta_core::geometry::Asphere::from_curvature(
                    curvature,
                    row.conic_constant,
                    row.even_asphere.clone(),
                )?;
                let asphere = if row.odd_asphere.is_empty() {
                    asphere
                } else {
                    asphere.with_odd_terms(row.odd_asphere.clone())?
                };
                Arc::new(asphere)
            } else if row.radius_mm == 0.0 || row.radius_mm.is_infinite() {
                Arc::new(Conic::plane())
            } else {
                Arc::new(Conic::from_radius(row.radius_mm, row.conic_constant)?)
            };
            let interaction: Arc<dyn taffeta_core::Interaction> = if let Some(grating) = &row.grating {
                // A grating is the whole interaction: the row's radius and
                // conic are the substrate the phase sits on, and core's
                // diffractive interaction carries the order.
                let side = if row.mirror { Side::Reflect } else { Side::Transmit };
                Arc::new(interaction::Diffractive::ideal(
                    Arc::new(grating.phase()),
                    side,
                    grating.order,
                ))
            } else if let Some(lens) = &row.diffractive_lens {
                let side = if row.mirror { Side::Reflect } else { Side::Transmit };
                Arc::new(interaction::Diffractive::ideal(
                    Arc::new(lens.phase.clone()),
                    side,
                    lens.order,
                ))
            } else if let Some(focal_length_mm) = row.thin_lens_mm {
                Arc::new(interaction::ThinLens { focal_length_mm })
            } else if row.pass_through || row.image {
                Arc::new(interaction::PassThrough)
            } else if row.mirror {
                Arc::new(interaction::Reflective::default())
            } else {
                Arc::new(interaction::Refractive::default())
            };
            let mut surface = Surface::new(geometry, interaction);
            if let Some(coating) = &row.coating {
                surface = surface.with_coating(Arc::clone(&coating.0));
            }
            if let Some(aperture) = &row.aperture {
                surface = surface.with_aperture(aperture.clone());
            } else if let Some(sd) = row.semi_diameter_mm {
                surface = surface.with_aperture(Aperture::circular(sd));
            }
            let mut entry = if row.image {
                SeqSurface::new(surface, Arc::clone(&current), row.thickness_mm).with_role(SurfaceRole::Image)
            } else if row.pass_through {
                // A reference plane is transparent: it neither acts on the ray
                // nor changes the medium the next row is measured in.
                SeqSurface::new(surface, Arc::clone(&current), row.thickness_mm).with_role(SurfaceRole::Dummy)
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
        if let Some(index) = self.stop_index.or_else(|| self.rows.iter().position(|row| row.stop)) {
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

/// Checks that a row asks for one interaction, with usable numbers.
fn check_interaction(index: usize, row: &Row) -> Result<()> {
    let refuse = |message: String| Err(SeqError::surface(index, message));
    let special = [
        row.grating.is_some(),
        row.diffractive_lens.is_some(),
        row.thin_lens_mm.is_some(),
    ];
    let count = special.iter().filter(|&&set| set).count();
    if row.pass_through && count > 0 {
        return refuse(
            "a reference plane does nothing to the light, so it cannot carry a grating, a diffractive lens or a \
             thin lens"
                .into(),
        );
    }
    if count > 1 {
        return refuse("a row can be only one of a grating, a diffractive lens and a thin lens".into());
    }
    if let Some(grating) = &row.grating
        && !(grating.period_mm.is_finite() && grating.period_mm > 0.0)
    {
        return refuse(format!(
            "a grating period must be positive and finite, got {} mm",
            grating.period_mm
        ));
    }
    if let Some(lens) = &row.diffractive_lens
        && !(lens.phase.norm_radius_mm.is_finite()
            && lens.phase.norm_radius_mm > 0.0
            && lens.phase.coefficients.iter().all(|a| a.is_finite()))
    {
        return refuse("a diffractive lens needs a positive norm radius and finite phase coefficients".into());
    }
    if let Some(focal_length_mm) = row.thin_lens_mm {
        if row.mirror {
            return refuse("a thin lens transmits; it cannot also be a mirror".into());
        }
        if focal_length_mm.is_nan() || focal_length_mm.abs() <= 1e-12 {
            return refuse("a thin lens needs a non-zero focal length".into());
        }
    }
    Ok(())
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
        MediumSpec::Gradient { base, profile } => {
            let base = resolve_medium(base, catalogue)?;
            let name = format!("gradient {}", base.name());
            Ok(Arc::new(GradientMedium::new(name, base, profile.clone())?))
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

    // ---- gratings --------------------------------------------------------

    use taffeta_core::types::Ray;

    use crate::trace::{self, BlockReason};

    type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

    /// One ray along the axis, starting `distance_mm` in front of the origin.
    fn axial_ray(wavelength_nm: f64) -> Result<Ray> {
        Ok(Ray::new(Vec3::new(0.0, 0.0, -10.0), Vec3::z(), wavelength_nm, 1.0)?)
    }

    #[test]
    fn a_grating_row_diffracts_into_its_order() -> TestResult {
        // A 5 µm period into order −1 at 587 nm: sin θ = −0.1174, and the
        // grating vector is along local +y, so the kick is in y and not in x.
        let system = SystemBuilder::new()
            .row(Row::new(0.0, 0.0).grating(Grating::new(0.005, -1)))
            .row(Row::new(0.0, 10.0))
            .build(&air_catalogue())?;
        let resolved = system.resolve()?;
        assert_eq!(resolved.surfaces()[0].kind(), taffeta_core::InteractionKind::Diffract);
        let result = trace::trace(&resolved, &axial_ray(587.0)?)?;
        let record = result.record(0).ok_or(SeqError::Analysis("no grating record".into()))?;
        assert!(
            (record.direction.y + 0.1174).abs() < 1e-12,
            "sin θ = {} against −0.1174",
            record.direction.y
        );
        assert!(record.direction.x.abs() < 1e-15, "no kick in x: {}", record.direction.x);
        Ok(())
    }

    #[test]
    fn a_mirror_grating_reflects_its_order() -> TestResult {
        // The same 5 µm period into order +1, on a mirror: the order leaves
        // back along the way the ray came, kicked in +y.
        let system = SystemBuilder::new()
            .row(Row::new(0.0, 0.0).mirror().grating(Grating::new(0.005, 1)))
            .row(Row::new(0.0, 0.0))
            .build(&air_catalogue())?;
        let resolved = system.resolve()?;
        assert!(resolved.surfaces()[0].surface.interaction.is_reflective());
        let result = trace::trace(&resolved, &axial_ray(587.0)?)?;
        let record = result.record(0).ok_or(SeqError::Analysis("no grating record".into()))?;
        assert!((record.direction.y - 0.1174).abs() < 1e-12, "{}", record.direction.y);
        assert!(record.direction.z < 0.0, "the order goes back: {}", record.direction.z);
        Ok(())
    }

    #[test]
    fn a_grating_order_that_cannot_propagate_is_a_reported_failure() -> TestResult {
        // A 0.5 µm period at 587 nm needs n sin θ = 1.174 from a medium of
        // index 1: no order propagates, and that is a named block reason
        // rather than a ray that silently vanishes.
        let system = SystemBuilder::new()
            .row(Row::new(0.0, 0.0).grating(Grating::new(0.0005, 1)))
            .row(Row::new(0.0, 10.0))
            .build(&air_catalogue())?;
        let resolved = system.resolve()?;
        let result = trace::trace(&resolved, &axial_ray(587.0)?)?;
        assert_eq!(result.blocked, Some(BlockReason::Evanescent { surface: 0 }));
        assert_eq!(result.reached(), 1, "the trace stops at the grating");
        assert_eq!(result.kind_at(0), None, "the grating emitted nothing");
        Ok(())
    }

    #[test]
    fn a_grating_needs_a_period_and_a_surface_that_acts() {
        let catalogue = air_catalogue();
        for row in [
            Row::new(0.0, 10.0).grating(Grating::new(0.0, -1)),
            Row::new(0.0, 10.0).grating(Grating::new(f64::NAN, -1)),
            Row::new(0.0, 10.0).dummy().grating(Grating::new(0.005, -1)),
        ] {
            match SystemBuilder::new().row(row).build(&catalogue) {
                Err(SeqError::InvalidSurface { index: 0, .. }) => {}
                other => panic!("the row is refused: {other:?}"),
            }
        }
    }
}
