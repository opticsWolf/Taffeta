//! Sources: a collimated field grid times a pupil footprint times wavelengths.
//!
//! An eyebox study needs more than a cone of rays: it needs every field angle
//! of the virtual image, every pupil position at the eye, and every
//! wavelength, each carrying the flux that makes the resulting map radiometric
//! rather than a hit count (MANIFEST §5.8).
//!
//! [`SourceGrid`] lays that product out. The flux of the whole grid is
//! [`SourceGrid::total_flux`] and it is split equally over the field samples
//! and the pupil samples of each wavelength, so every wavelength carries the
//! same flux and a per-wavelength efficiency is directly comparable. An
//! efficiency is a ratio of fluxes, so the choice of total only sets the
//! scale.

use taffeta_core::irradiance::TubeMesh;
use taffeta_core::sampling::{
    Sequence, SpectralSource, Spectrum, concentric_disk, field_cone, rectangle, wavelength_band,
};
use taffeta_core::{Ray, Vec2, Vec3};

use crate::error::{Error, Result, non_negative, positive};
use crate::hero::{HeroImportance, HeroRay};

/// The field angles a source launches.
#[derive(Debug, Clone, PartialEq)]
pub struct FieldGrid {
    /// Angles along the source's right axis, radians.
    pub thetas_x_rad: Vec<f64>,
    /// Angles along the source's up axis, radians.
    pub thetas_y_rad: Vec<f64>,
}

impl FieldGrid {
    /// The single on-axis field.
    #[must_use]
    pub fn axial() -> Self {
        Self {
            thetas_x_rad: vec![0.0],
            thetas_y_rad: vec![0.0],
        }
    }

    /// A rectangular field grid.
    ///
    /// # Errors
    /// [`Error::ShapeMismatch`] if either list is empty;
    /// [`Error::InvalidParameter`] if an angle is not finite.
    pub fn new(thetas_x_rad: Vec<f64>, thetas_y_rad: Vec<f64>) -> Result<Self> {
        if thetas_x_rad.is_empty() || thetas_y_rad.is_empty() {
            return Err(Error::ShapeMismatch("empty field grid".into()));
        }
        if !thetas_x_rad.iter().chain(thetas_y_rad.iter()).all(|v| v.is_finite()) {
            return Err(Error::InvalidParameter("field angles must be finite".into()));
        }
        Ok(Self {
            thetas_x_rad,
            thetas_y_rad,
        })
    }

    /// `count` fields spread symmetrically over `±half_angle_rad` in x, on
    /// axis in y.
    ///
    /// An odd `count` includes the on-axis field.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the angle is not positive or `count` is
    /// zero.
    pub fn symmetric_x(half_angle_rad: f64, count: usize) -> Result<Self> {
        positive(half_angle_rad, "field half-angle")?;
        if count == 0 {
            return Err(Error::InvalidParameter("field count must be at least one".into()));
        }
        let thetas = (0..count)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let t = if count == 1 { 0.5 } else { i as f64 / (count - 1) as f64 };
                -half_angle_rad + 2.0 * half_angle_rad * t
            })
            .collect();
        Ok(Self {
            thetas_x_rad: thetas,
            thetas_y_rad: vec![0.0],
        })
    }

    /// Number of field samples, the product of the two axes.
    #[must_use]
    pub fn len(&self) -> usize {
        self.thetas_x_rad.len() * self.thetas_y_rad.len()
    }

    /// Whether there are no field samples; never, through the constructors.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The field angles, flattened in x-then-y order.
    #[must_use]
    pub fn angles(&self) -> Vec<(f64, f64)> {
        let mut out = Vec::with_capacity(self.len());
        for &ty in &self.thetas_y_rad {
            for &tx in &self.thetas_x_rad {
                out.push((tx, ty));
            }
        }
        out
    }
}

/// Source-plane topology of a [`PupilGrid`], used to construct a [`TubeMesh`]
/// directly from the launch grid without triangulating detector hits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PupilTopology {
    /// Row-major `nx × ny` rectangular grid (from [`PupilGrid::square`]).
    Rectangular {
        /// Columns along pupil x.
        nx: usize,
        /// Rows along pupil y.
        ny: usize,
    },
    /// Concentric hexapolar rings around a centre point (from [`PupilGrid::disc`]).
    Hexapolar {
        /// Number of concentric rings.
        rings: usize,
    },
    /// Arbitrary 2-D point set, meshed on the source plane via Delaunay
    /// triangulation.
    Unstructured,
}

/// The pupil positions a source launches from.
#[derive(Debug, Clone, PartialEq)]
pub struct PupilGrid {
    /// Sample offsets in the launch plane, mm.
    pub points: Vec<Vec2>,
    /// Source-plane topology used by [`PupilGrid::tube_mesh`].
    topology: PupilTopology,
}

impl PupilGrid {
    /// A single on-axis pupil point.
    #[must_use]
    pub fn point() -> Self {
        Self {
            points: vec![Vec2::zeros()],
            topology: PupilTopology::Unstructured,
        }
    }

    /// A custom pupil point set, triangulated via Delaunay when meshed for ray
    /// tubes.
    ///
    /// # Errors
    /// [`Error::ShapeMismatch`] if `points` is empty;
    /// [`Error::InvalidParameter`] if any coordinate is non-finite.
    pub fn from_points(points: Vec<Vec2>) -> Result<Self> {
        if points.is_empty() {
            return Err(Error::ShapeMismatch("empty pupil grid".into()));
        }
        if !points.iter().all(|p| p.x.is_finite() && p.y.is_finite()) {
            return Err(Error::InvalidParameter("pupil points must be finite".into()));
        }
        Ok(Self {
            points,
            topology: PupilTopology::Unstructured,
        })
    }

    /// A rectangular grid of cell centres over `±half_width × ±half_height`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if a size is not positive or a count zero.
    pub fn square(half_width_mm: f64, half_height_mm: f64, nx: usize, ny: usize) -> Result<Self> {
        positive(half_width_mm, "pupil half-width")?;
        positive(half_height_mm, "pupil half-height")?;
        if nx == 0 || ny == 0 {
            return Err(Error::InvalidParameter("pupil counts must be at least one".into()));
        }
        let x = cell_centres(half_width_mm, nx);
        let y = cell_centres(half_height_mm, ny);
        let mut points = Vec::with_capacity(nx * ny);
        for &py in &y {
            for &px in &x {
                points.push(Vec2::new(px, py));
            }
        }
        Ok(Self {
            points,
            topology: PupilTopology::Rectangular { nx, ny },
        })
    }

    /// A disc of `rings` concentric rings, the innermost a single point.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the diameter is not positive or `rings`
    /// is zero.
    pub fn disc(diameter_mm: f64, rings: usize) -> Result<Self> {
        let radius = positive(diameter_mm, "pupil diameter")? / 2.0;
        if rings == 0 {
            return Err(Error::InvalidParameter("pupil rings must be at least one".into()));
        }
        let mut points = vec![Vec2::zeros()];
        for ring in 1..=rings {
            #[allow(clippy::cast_precision_loss)]
            let r = radius * ring as f64 / rings as f64;
            let count = 6 * ring.max(1);
            for k in 0..count {
                #[allow(clippy::cast_precision_loss)]
                let phi = core::f64::consts::TAU * k as f64 / count as f64;
                points.push(Vec2::new(r * phi.cos(), r * phi.sin()));
            }
        }
        Ok(Self {
            points,
            topology: PupilTopology::Hexapolar { rings },
        })
    }

    /// Source-plane topology of this pupil grid.
    #[must_use]
    pub fn topology(&self) -> PupilTopology {
        self.topology
    }

    /// Builds the source-plane [`TubeMesh`] from this pupil grid's topology:
    /// rectangular for [`PupilGrid::square`], hexapolar for [`PupilGrid::disc`],
    /// and Delaunay triangulation otherwise.
    ///
    /// # Errors
    /// Propagates [`TubeMesh::delaunay`] errors for unstructured grids.
    pub fn tube_mesh(&self) -> Result<TubeMesh> {
        match self.topology {
            PupilTopology::Rectangular { nx, ny } => Ok(TubeMesh::rectangular(nx, ny)),
            PupilTopology::Hexapolar { rings } => Ok(TubeMesh::hexapolar(rings)),
            PupilTopology::Unstructured => Ok(TubeMesh::delaunay(&self.points)?),
        }
    }

    /// Number of pupil samples.
    #[must_use]
    pub fn len(&self) -> usize {
        self.points.len()
    }

    /// Whether there are no pupil samples; never, through the constructors.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }
}

/// Cell centres of `count` equal cells across `±half`.
fn cell_centres(half: f64, count: usize) -> Vec<f64> {
    #[allow(clippy::cast_precision_loss)]
    let step = 2.0 * half / count as f64;
    (0..count)
        .map(|i| {
            #[allow(clippy::cast_precision_loss)]
            let centre = -half + step * (i as f64 + 0.5);
            centre
        })
        .collect()
}

/// One launched ray with the indices of the sample it belongs to.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SourceRay {
    /// The ray, with its flux weight in [`Ray::energy`].
    pub ray: Ray,
    /// Field index, an index into [`SourceGrid::field_angles`].
    pub field: usize,
    /// Wavelength index, an index into the source's wavelength list.
    pub wavelength: usize,
}

/// A field grid times a pupil footprint times a wavelength list.
///
/// Collimated (plane-wave) by default; call [`SourceGrid::with_point_source`]
/// to launch a diverging spherical wavefront from a finite distance behind the
/// pupil plane.
#[derive(Debug, Clone, PartialEq)]
pub struct SourceGrid {
    /// Chief-ray launch point in global mm.
    pub origin: Vec3,
    /// Direction of the on-axis field (unit).
    pub forward: Vec3,
    /// The source's up axis, orthogonalised against `forward`.
    pub up: Vec3,
    /// Optional explicit orthonormal `(u_axis, v_axis)` spanning the pupil
    /// plane (for example an oblique coupling face). When `None`, the pupil
    /// lies in the plane perpendicular to `forward`, spanned by `(right, up)`.
    pub pupil_axes: Option<(Vec3, Vec3)>,
    /// Optional back-off distance along `-direction` from each pupil point, mm.
    pub backoff_mm: f64,
    /// Optional finite point-source distance behind [`Self::origin`] along
    /// `-chief_direction`, in mm. When `None`, rays launch collimated.
    pub source_distance_mm: Option<f64>,
    /// Field angles.
    pub fields: FieldGrid,
    /// Pupil offsets.
    pub pupil: PupilGrid,
    /// Vacuum wavelengths in nm.
    pub wavelengths_nm: Vec<f64>,
    /// Flux of the whole grid; split equally over the samples of each λ.
    pub total_flux: f64,
}

impl SourceGrid {
    /// An on-axis source at `origin` looking along `forward`, with the given
    /// wavelengths, one pupil point and one field.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `forward` or `up` is degenerate, a
    /// wavelength is not positive, or any input is not finite.
    pub fn new(origin: Vec3, forward: Vec3, wavelengths_nm: Vec<f64>) -> Result<Self> {
        Self::with_axes(origin, forward, Vec3::y(), wavelengths_nm)
    }

    /// A source with an explicit up axis.
    ///
    /// # Errors
    /// See [`SourceGrid::new`]; additionally the up axis must not be parallel
    /// to `forward`.
    pub fn with_axes(origin: Vec3, forward: Vec3, up: Vec3, wavelengths_nm: Vec<f64>) -> Result<Self> {
        if !origin.iter().all(|v| v.is_finite()) {
            return Err(Error::InvalidParameter("source origin must be finite".into()));
        }
        let forward = unit(forward, "source forward")?;
        // Gram–Schmidt: the up axis only has to fix the roll.
        let up = unit(up, "source up")?;
        let orthogonal = up - forward * up.dot(&forward);
        let up = if orthogonal.norm() < 1e-9 {
            return Err(Error::InvalidParameter(
                "source up is parallel to its forward axis".into(),
            ));
        } else {
            orthogonal / orthogonal.norm()
        };
        if wavelengths_nm.is_empty() {
            return Err(Error::ShapeMismatch("empty wavelength list".into()));
        }
        if !wavelengths_nm.iter().all(|w| w.is_finite() && *w > 0.0) {
            return Err(Error::InvalidParameter(
                "wavelengths must be positive and finite".into(),
            ));
        }
        Ok(Self {
            origin,
            forward,
            up,
            pupil_axes: None,
            backoff_mm: 0.0,
            source_distance_mm: None,
            fields: FieldGrid::axial(),
            pupil: PupilGrid::point(),
            wavelengths_nm,
            total_flux: 1.0,
        })
    }

    /// Sets explicit axes `(u_axis, v_axis)` spanning the pupil plane (for
    /// example an oblique coupling face). Both vectors are orthonormalized.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if either axis is degenerate or parallel.
    pub fn with_pupil_axes(mut self, u_axis: Vec3, v_axis: Vec3) -> Result<Self> {
        let u = unit(u_axis, "pupil u axis")?;
        let v = unit(v_axis, "pupil v axis")?;
        let v_orth = v - u * v.dot(&u);
        if v_orth.norm() < 1e-9 {
            return Err(Error::InvalidParameter("pupil axes must not be parallel".into()));
        }
        self.pupil_axes = Some((u, v_orth / v_orth.norm()));
        Ok(self)
    }

    /// Sets a back-off distance along `-direction` from each pupil point, mm.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `backoff_mm` is negative or non-finite.
    pub fn with_backoff(mut self, backoff_mm: f64) -> Result<Self> {
        self.backoff_mm = non_negative(backoff_mm, "source backoff")?;
        Ok(self)
    }

    /// Sets a finite-distance point source `distance_mm` behind [`Self::origin`]
    /// along each field's chief direction, so rays diverge from that point
    /// through the pupil plane.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `distance_mm` is not positive and finite.
    pub fn with_point_source(mut self, distance_mm: f64) -> Result<Self> {
        self.source_distance_mm = Some(positive(distance_mm, "point source distance")?);
        Ok(self)
    }

    /// Replaces the field grid, keeping every other setting.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the flux does not match the new grid.
    pub fn with_fields(mut self, fields: FieldGrid) -> Result<Self> {
        self.fields = fields;
        self.check_flux()
    }

    /// Replaces the pupil grid.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the flux does not match the new grid.
    pub fn with_pupil(mut self, pupil: PupilGrid) -> Result<Self> {
        self.pupil = pupil;
        self.check_flux()
    }

    /// Sets the flux of the whole grid.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if it is negative or not finite.
    pub fn with_total_flux(mut self, total_flux: f64) -> Result<Self> {
        self.total_flux = non_negative(total_flux, "source flux")?;
        Ok(self)
    }

    /// Rejects a state that cannot be split evenly.
    fn check_flux(self) -> Result<Self> {
        non_negative(self.total_flux, "source flux")?;
        if self.fields.is_empty() || self.pupil.is_empty() {
            return Err(Error::ShapeMismatch("source grid has no samples".into()));
        }
        Ok(self)
    }

    /// The field angles, flattened in x-then-y order.
    #[must_use]
    pub fn field_angles(&self) -> Vec<(f64, f64)> {
        self.fields.angles()
    }

    /// Number of field samples.
    #[must_use]
    pub fn n_fields(&self) -> usize {
        self.fields.len()
    }

    /// Number of pupil samples.
    #[must_use]
    pub fn n_pupil(&self) -> usize {
        self.pupil.len()
    }

    /// Number of wavelengths.
    #[must_use]
    pub fn n_wavelengths(&self) -> usize {
        self.wavelengths_nm.len()
    }

    /// Flux launched per field sample at one wavelength.
    #[must_use]
    pub fn flux_per_field(&self) -> f64 {
        #[allow(clippy::cast_precision_loss)]
        let n = self.n_fields() as f64;
        self.total_flux / n
    }

    /// Flux of one ray: the whole grid's flux split equally over the field,
    /// pupil and wavelength samples.
    #[must_use]
    pub fn weight(&self) -> f64 {
        #[allow(clippy::cast_precision_loss)]
        let n = (self.n_fields() * self.n_pupil() * self.n_wavelengths()) as f64;
        self.total_flux / n
    }

    /// The source's right axis: `up × forward`.
    #[must_use]
    pub fn right(&self) -> Vec3 {
        self.up.cross(&self.forward)
    }

    /// The launched rays, fields fastest in y, then pupil, then wavelength.
    ///
    /// # Errors
    /// Propagates [`Ray::new`] errors for a non-finite result.
    pub fn rays(&self) -> Result<Vec<SourceRay>> {
        let right = self.right();
        let (pu, pv) = self.pupil_axes.unwrap_or((right, self.up));
        let angles = self.field_angles();
        let weight = self.weight();
        let mut out = Vec::with_capacity(self.n_fields() * self.n_pupil() * self.n_wavelengths());
        for (wavelength, &wavelength_nm) in self.wavelengths_nm.iter().enumerate() {
            for (field, &(theta_x, theta_y)) in angles.iter().enumerate() {
                let chief_dir = (self.forward * ((theta_x.cos()) * theta_y.cos())
                    + right * theta_x.sin()
                    + self.up * (theta_y.sin() * theta_x.cos()))
                .normalize();
                for point in &self.pupil.points {
                    let face_pt = self.origin + pu * point.x + pv * point.y;
                    let direction = if let Some(distance) = self.source_distance_mm {
                        let focus = self.origin - chief_dir * distance;
                        (face_pt - focus).normalize()
                    } else {
                        chief_dir
                    };
                    let origin = if self.backoff_mm > 0.0 {
                        face_pt - direction * self.backoff_mm
                    } else {
                        face_pt
                    };
                    let ray = Ray::new(origin, direction, wavelength_nm, weight)?;
                    out.push(SourceRay { ray, field, wavelength });
                }
            }
        }
        Ok(out)
    }
}

/// A finite unit vector.
fn unit(v: Vec3, what: &str) -> Result<Vec3> {
    let norm = v.norm();
    if !(norm.is_finite() && norm > 1e-15) {
        return Err(Error::InvalidParameter(format!(
            "{what} must be a non-zero finite vector"
        )));
    }
    Ok(v / norm)
}

/// Continuous spatial pupil domain for [`StochasticSource`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PupilDomain {
    /// Circular pupil of radius `radius_mm`, sampled via the Shirley–Chiu
    /// concentric disk map (uniform area density, no rejection).
    Disk {
        /// Pupil radius in mm (must be non-negative; 0 collapses to a point).
        radius_mm: f64,
    },
    /// Rectangular pupil `[-half_x_mm, half_x_mm) × [-half_y_mm, half_y_mm)`.
    Rectangle {
        /// Half-width along the pupil's first axis, mm.
        half_x_mm: f64,
        /// Half-height along the pupil's second axis, mm.
        half_y_mm: f64,
    },
}

impl PupilDomain {
    /// Validates the domain parameters.
    fn validate(self) -> Result<()> {
        match self {
            Self::Disk { radius_mm } => {
                non_negative(radius_mm, "pupil radius")?;
            }
            Self::Rectangle { half_x_mm, half_y_mm } => {
                non_negative(half_x_mm, "pupil half-width")?;
                non_negative(half_y_mm, "pupil half-height")?;
            }
        }
        Ok(())
    }

    /// Maps `(u0, u1)` in `[0, 1)^2` to local pupil offsets `(px, py)` in mm.
    #[inline]
    fn sample(self, u0: f64, u1: f64) -> (f64, f64) {
        match self {
            Self::Disk { radius_mm } => {
                if radius_mm == 0.0 {
                    (0.0, 0.0)
                } else {
                    let (dx, dy) = concentric_disk(u0, u1);
                    (dx * radius_mm, dy * radius_mm)
                }
            }
            Self::Rectangle { half_x_mm, half_y_mm } => rectangle(u0, u1, half_x_mm, half_y_mm),
        }
    }
}

/// Continuous angular field domain for [`StochasticSource`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FieldDomain {
    /// Circular cone of half-angle `half_angle_rad` around the source's forward
    /// axis, uniform in transverse direction cosines (projected solid angle)
    /// via [`taffeta_core::sampling::field_cone`].
    Cone {
        /// Cone half-angle in radians (`0 <= half_angle_rad <= π/2`).
        half_angle_rad: f64,
    },
    /// Rectangular field `[-half_x_rad, half_x_rad) × [-half_y_rad, half_y_rad)`
    /// in angular offsets mapped through `(forward + right * tan(dx) + up * tan(dy)).normalize()`.
    Rectangle {
        /// Half-angle along the source's right axis, radians (`0 <= half_x_rad < π/2`).
        half_x_rad: f64,
        /// Half-angle along the source's up axis, radians (`0 <= half_y_rad < π/2`).
        half_y_rad: f64,
    },
}

impl FieldDomain {
    /// Validates the domain parameters.
    fn validate(self) -> Result<()> {
        match self {
            Self::Cone { half_angle_rad } => {
                non_negative(half_angle_rad, "field cone half-angle")?;
                if half_angle_rad > core::f64::consts::FRAC_PI_2 {
                    return Err(Error::InvalidParameter("field cone half-angle must be <= pi/2".into()));
                }
            }
            Self::Rectangle { half_x_rad, half_y_rad } => {
                non_negative(half_x_rad, "field half_x")?;
                non_negative(half_y_rad, "field half_y")?;
                if half_x_rad >= core::f64::consts::FRAC_PI_2 || half_y_rad >= core::f64::consts::FRAC_PI_2 {
                    return Err(Error::InvalidParameter(
                        "rectangular field half-angles must be < pi/2".into(),
                    ));
                }
            }
        }
        Ok(())
    }

    /// Maps `(u2, u3)` in `[0, 1)^2` to a unit direction in the `(right, up, forward)` frame.
    #[inline]
    fn sample(self, u2: f64, u3: f64, right: Vec3, up: Vec3, forward: Vec3) -> Vec3 {
        match self {
            Self::Cone { half_angle_rad } => {
                let d = field_cone(u2, u3, half_angle_rad);
                (right * d.x + up * d.y + forward * d.z).normalize()
            }
            Self::Rectangle { half_x_rad, half_y_rad } => {
                let (dx, dy) = rectangle(u2, u3, half_x_rad, half_y_rad);
                (forward + right * dx.tan() + up * dy.tan()).normalize()
            }
        }
    }
}

/// Wavelength distribution for [`StochasticSource`].
#[derive(Debug, Clone, PartialEq)]
pub enum WavelengthDomain {
    /// Monochromatic source at a fixed vacuum wavelength, nm.
    Fixed(f64),
    /// Uniform wavelength band `[min_nm, max_nm)`.
    Band {
        /// Lower wavelength bound, nm.
        min_nm: f64,
        /// Upper wavelength bound, nm.
        max_nm: f64,
    },
    /// Tabulated optical spectrum sampled via piecewise-linear inverse CDF.
    Spectrum(Spectrum),
    /// Multi-line spectral source sampled via continuous inverse CDF (no extra
    /// Sobol dimension).
    Spectral(SpectralSource),
}

impl WavelengthDomain {
    /// Validates the wavelength domain.
    fn validate(&self) -> Result<()> {
        match self {
            Self::Fixed(wl) => {
                positive(*wl, "wavelength")?;
            }
            Self::Band { min_nm, max_nm } => {
                positive(*min_nm, "wavelength band min")?;
                positive(*max_nm, "wavelength band max")?;
                if max_nm <= min_nm {
                    return Err(Error::InvalidParameter("wavelength band max must exceed min".into()));
                }
            }
            Self::Spectrum(spec) => {
                let (lo, _) = spec.bounds();
                positive(lo, "spectrum min wavelength")?;
            }
            Self::Spectral(src) => {
                let (lo, _) = src.bounds();
                positive(lo, "spectral source min wavelength")?;
            }
        }
        Ok(())
    }

    /// Maps `u4` in `[0, 1)` to a vacuum wavelength in nm.
    #[inline]
    pub(crate) fn sample(&self, u4: f64) -> f64 {
        match self {
            Self::Fixed(wl) => *wl,
            Self::Band { min_nm, max_nm } => wavelength_band(u4, *min_nm, *max_nm),
            Self::Spectrum(spec) => spec.sample(u4),
            Self::Spectral(src) => src.sample(u4),
        }
    }

    /// Wavelength support `(min_nm, max_nm)` of this domain.
    #[must_use]
    pub fn bounds(&self) -> (f64, f64) {
        match self {
            Self::Fixed(wl) => (*wl, *wl),
            Self::Band { min_nm, max_nm } => (*min_nm, *max_nm),
            Self::Spectrum(spec) => spec.bounds(),
            Self::Spectral(src) => src.bounds(),
        }
    }

    /// Normalized spectral probability density `S(λ)` in `nm⁻¹` at
    /// `wavelength_nm`.
    ///
    /// Returns `0.0` outside the domain's support (and `0.0` for
    /// [`Self::Fixed`], which is a Dirac delta).
    #[must_use]
    pub fn pdf(&self, wavelength_nm: f64) -> f64 {
        match self {
            Self::Fixed(_) => 0.0,
            Self::Band { min_nm, max_nm } => {
                if wavelength_nm >= *min_nm && wavelength_nm <= *max_nm {
                    1.0 / (*max_nm - *min_nm)
                } else {
                    0.0
                }
            }
            Self::Spectrum(spec) => spec.pdf(wavelength_nm),
            Self::Spectral(src) => src.pdf(wavelength_nm),
        }
    }
}

/// A continuous stochastic source over pupil, field and wavelength.
///
/// Each ray consumes one 5-D point `(u0, u1, u2, u3, u4)` from
/// [`taffeta_core::sampling::Sequence`] (default [`Sequence::Sobol`]):
/// - `(u0, u1)` → [`PupilDomain`] (disk or rectangle on the coupler);
/// - `(u2, u3)` → [`FieldDomain`] (cone or rectangle of field angles);
/// - `u4` → [`WavelengthDomain`] (fixed, uniform band, or tabulated [`Spectrum`]).
///
/// Stratification guarantees of [`Sequence::Sobol`] hold for power-of-two batch
/// sizes starting at index `0` within each scramble.
#[derive(Debug, Clone, PartialEq)]
pub struct StochasticSource {
    /// Centre of the pupil on the launch or coupler plane, global mm.
    pub origin: Vec3,
    /// Nominal on-axis launch direction (unit vector).
    pub forward: Vec3,
    /// Source up axis, orthogonalized against `forward`.
    pub up: Vec3,
    /// Optional explicit orthonormal `(u_axis, v_axis)` spanning the pupil
    /// plane (for example an oblique coupling face). When `None`, the pupil
    /// lies in the plane perpendicular to `forward`, spanned by `(right, up)`.
    pub pupil_axes: Option<(Vec3, Vec3)>,
    /// Optional back-off distance along `-direction` from the sampled pupil
    /// point, mm. Useful when the pupil lies on a coupling face and rays
    /// launch inside an index-matched prism slightly before the face.
    pub backoff_mm: f64,
    /// Spatial pupil domain.
    pub pupil: PupilDomain,
    /// Angular field domain.
    pub field: FieldDomain,
    /// Wavelength domain.
    pub wavelength: WavelengthDomain,
    /// Point-sequence family (`Sobol` by default).
    pub sequence: Sequence,
    /// Total radiometric flux of the source (default `1.0`).
    pub total_flux: f64,
}

impl StochasticSource {
    /// Builds a monochromatic on-axis stochastic source at `origin` looking
    /// along `forward`, using [`Sequence::Sobol`] by default.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `origin` is non-finite, `forward` or `up`
    /// is degenerate, or `wavelength_nm` is not positive.
    pub fn new(origin: Vec3, forward: Vec3, wavelength_nm: f64) -> Result<Self> {
        let up = if forward.normalize().dot(&Vec3::y()).abs() < 0.99 {
            Vec3::y()
        } else {
            Vec3::x()
        };
        Self::with_axes(origin, forward, up, wavelength_nm)
    }

    /// Builds a stochastic source with an explicit up axis.
    ///
    /// # Errors
    /// See [`StochasticSource::new`]; also fails if `up` is parallel to `forward`.
    pub fn with_axes(origin: Vec3, forward: Vec3, up: Vec3, wavelength_nm: f64) -> Result<Self> {
        if !origin.iter().all(|v| v.is_finite()) {
            return Err(Error::InvalidParameter("source origin must be finite".into()));
        }
        let forward = unit(forward, "source forward")?;
        let up = unit(up, "source up")?;
        let orthogonal = up - forward * up.dot(&forward);
        let up = if orthogonal.norm() < 1e-9 {
            return Err(Error::InvalidParameter(
                "source up is parallel to its forward axis".into(),
            ));
        } else {
            orthogonal / orthogonal.norm()
        };
        let wavelength = WavelengthDomain::Fixed(wavelength_nm);
        wavelength.validate()?;
        Ok(Self {
            origin,
            forward,
            up,
            pupil_axes: None,
            backoff_mm: 0.0,
            pupil: PupilDomain::Disk { radius_mm: 0.0 },
            field: FieldDomain::Cone { half_angle_rad: 0.0 },
            wavelength,
            sequence: Sequence::Sobol,
            total_flux: 1.0,
        })
    }

    /// Sets the spatial pupil domain.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if any pupil extent is negative or non-finite.
    pub fn with_pupil(mut self, pupil: PupilDomain) -> Result<Self> {
        pupil.validate()?;
        self.pupil = pupil;
        Ok(self)
    }

    /// Sets explicit axes `(u_axis, v_axis)` spanning the pupil plane (for
    /// example an oblique coupling face). Both vectors are orthonormalized.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if either axis is degenerate or parallel.
    pub fn with_pupil_axes(mut self, u_axis: Vec3, v_axis: Vec3) -> Result<Self> {
        let u = unit(u_axis, "pupil u axis")?;
        let v = unit(v_axis, "pupil v axis")?;
        let v_orth = v - u * v.dot(&u);
        if v_orth.norm() < 1e-9 {
            return Err(Error::InvalidParameter("pupil axes must not be parallel".into()));
        }
        self.pupil_axes = Some((u, v_orth / v_orth.norm()));
        Ok(self)
    }

    /// Sets a back-off distance along `-direction` from the sampled pupil
    /// point, mm.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `backoff_mm` is negative or non-finite.
    pub fn with_backoff(mut self, backoff_mm: f64) -> Result<Self> {
        self.backoff_mm = non_negative(backoff_mm, "source backoff")?;
        Ok(self)
    }

    /// Sets the angular field domain.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if any half-angle is out of range.
    pub fn with_field(mut self, field: FieldDomain) -> Result<Self> {
        field.validate()?;
        self.field = field;
        Ok(self)
    }

    /// Sets the wavelength domain (fixed, uniform band, or tabulated [`Spectrum`]).
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the wavelength domain is invalid.
    pub fn with_wavelength(mut self, wavelength: WavelengthDomain) -> Result<Self> {
        wavelength.validate()?;
        self.wavelength = wavelength;
        Ok(self)
    }

    /// Chooses the point-sequence family ([`Sequence::Sobol`] or [`Sequence::Pseudo`]).
    #[must_use]
    pub fn with_sequence(mut self, sequence: Sequence) -> Self {
        self.sequence = sequence;
        self
    }

    /// Sets the total radiometric flux of the source.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `total_flux` is negative or non-finite.
    pub fn with_total_flux(mut self, total_flux: f64) -> Result<Self> {
        self.total_flux = non_negative(total_flux, "source flux")?;
        Ok(self)
    }

    /// The source's right axis: `up × forward`.
    #[must_use]
    pub fn right(&self) -> Vec3 {
        self.up.cross(&self.forward)
    }

    /// Samples a single ray at `(index, scramble_seed)` carrying `energy`.
    ///
    /// Stateless and index-based, so parallel evaluation is bit-identical
    /// regardless of thread count.
    ///
    /// # Errors
    /// Propagates [`Ray::new`] errors.
    pub fn sample_ray(&self, index: u32, scramble_seed: u64, energy: f64) -> Result<Ray> {
        let u = self.sequence.point::<5>(index, scramble_seed);
        let right = self.right();
        let (pu, pv) = self.pupil_axes.unwrap_or((right, self.up));
        let (px, py) = self.pupil.sample(u[0], u[1]);
        let face_pt = self.origin + pu * px + pv * py;
        let direction = self.field.sample(u[2], u[3], right, self.up, self.forward);
        let origin = if self.backoff_mm > 0.0 {
            face_pt - direction * self.backoff_mm
        } else {
            face_pt
        };
        let wavelength_nm = self.wavelength.sample(u[4]);
        Ok(Ray::new(origin, direction, wavelength_nm, energy)?)
    }

    /// Samples a batch of `count` rays under `scramble_seed`, each carrying
    /// `total_flux / count` so the batch's total flux equals [`Self::total_flux`].
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `count == 0`, or any ray error.
    pub fn sample_batch(&self, count: usize, scramble_seed: u64) -> Result<Vec<Ray>> {
        if count == 0 {
            return Err(Error::InvalidParameter("sampled batch needs at least one ray".into()));
        }
        #[allow(clippy::cast_precision_loss)]
        let energy = self.total_flux / count as f64;
        self.sample_batch_with_energy(count, scramble_seed, energy)
    }

    /// Samples `count` rays under `scramble_seed`, each carrying `energy`.
    ///
    /// Used internally by [`crate::Tracer::trace_to_target_sampled`] with
    /// `energy = self.total_flux` (followed by dividing the batch map by
    /// `count`) so `TraceConfig::energy_cutoff` stays scale-invariant across
    /// batch sizes.
    pub(crate) fn sample_batch_with_energy(&self, count: usize, scramble_seed: u64, energy: f64) -> Result<Vec<Ray>> {
        if count == 0 {
            return Err(Error::InvalidParameter("sampled batch needs at least one ray".into()));
        }
        let mut out = Vec::with_capacity(count);
        for i in 0..count {
            #[allow(clippy::cast_possible_truncation)]
            out.push(self.sample_ray(i as u32, scramble_seed, energy)?);
        }
        Ok(out)
    }

    /// Samples a single hero-wavelength ray bundle of `N` companions at
    /// `(index, scramble_seed)` carrying total flux `energy`, using `importance`
    /// to map `u[4]` to `(wavelengths, weights)`.
    ///
    /// Keeps the exact 5-D Sobol layout `(u0, u1, u2, u3, u4)`: `u[4]` is
    /// stratified across rays and rotated by `k / N` within each bundle.
    ///
    /// # Errors
    /// Propagates [`HeroRay::new`] validation errors.
    pub fn sample_hero_ray<const N: usize>(
        &self,
        index: u32,
        scramble_seed: u64,
        energy: f64,
        importance: &HeroImportance,
    ) -> Result<HeroRay<N>> {
        let u = self.sequence.point::<5>(index, scramble_seed);
        let right = self.right();
        let (pu, pv) = self.pupil_axes.unwrap_or((right, self.up));
        let (px, py) = self.pupil.sample(u[0], u[1]);
        let face_pt = self.origin + pu * px + pv * py;
        let direction = self.field.sample(u[2], u[3], right, self.up, self.forward);
        let origin = if self.backoff_mm > 0.0 {
            face_pt - direction * self.backoff_mm
        } else {
            face_pt
        };
        let (wavelengths, factors) = importance.sample::<N>(u[4]);
        let mut weights = [0.0; N];
        for k in 0..N {
            weights[k] = energy * factors[k];
        }
        HeroRay::new(origin, direction, wavelengths, weights)
    }

    /// Samples a batch of `count` hero-wavelength ray bundles under
    /// `scramble_seed`, each carrying `total_flux / count`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `count == 0`, or any ray construction
    /// error.
    pub fn sample_hero_batch<const N: usize>(
        &self,
        count: usize,
        scramble_seed: u64,
        importance: &HeroImportance,
    ) -> Result<Vec<HeroRay<N>>> {
        if count == 0 {
            return Err(Error::InvalidParameter("sampled batch needs at least one ray".into()));
        }
        #[allow(clippy::cast_precision_loss)]
        let energy = self.total_flux / count as f64;
        let mut out = Vec::with_capacity(count);
        for i in 0..count {
            #[allow(clippy::cast_possible_truncation)]
            out.push(self.sample_hero_ray::<N>(i as u32, scramble_seed, energy, importance)?);
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_source_is_a_single_ray_per_wavelength() -> Result<()> {
        let source = SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![532.0, 630.0])?;
        let rays = source.rays()?;
        assert_eq!(rays.len(), 2);
        assert_eq!(rays[0].field, 0);
        assert_eq!(rays[0].wavelength, 0);
        assert_eq!(rays[1].wavelength, 1);
        assert!((rays[0].ray.direction - Vec3::z()).norm() < 1e-15);
        assert!((rays[0].ray.energy - 0.5).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn flux_adds_up_over_the_grid() -> Result<()> {
        let source = SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![532.0, 600.0, 650.0])?
            .with_fields(FieldGrid::symmetric_x(0.1, 5)?)?
            .with_pupil(PupilGrid::square(1.0, 1.0, 3, 3)?)?
            .with_total_flux(2.0)?;
        let rays = source.rays()?;
        assert_eq!(rays.len(), 5 * 9 * 3);
        let total: f64 = rays.iter().map(|r| r.ray.energy).sum();
        assert!((total - 2.0).abs() < 1e-12, "total {total}");
        // Every field of every wavelength carries the same flux.
        assert!((source.flux_per_field() - 2.0 / 5.0).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn a_single_axis_field_deflects_by_its_angle() -> Result<()> {
        let x_only = SourceGrid::new(Vec3::zeros(), Vec3::z(), vec![532.0])?
            .with_fields(FieldGrid::new(vec![0.2], vec![0.0])?)?;
        let d = x_only.rays()?[0].ray.direction;
        assert!((d.dot(&x_only.right()) - 0.2_f64.sin()).abs() < 1e-12);
        assert!((d.dot(&x_only.forward) - 0.2_f64.cos()).abs() < 1e-12);
        assert!((d.norm() - 1.0).abs() < 1e-15);

        let y_only = SourceGrid::new(Vec3::zeros(), Vec3::z(), vec![532.0])?
            .with_fields(FieldGrid::new(vec![0.0], vec![-0.1])?)?;
        let d = y_only.rays()?[0].ray.direction;
        assert!((d.dot(&y_only.up) + 0.1_f64.sin()).abs() < 1e-12);
        assert!((d.dot(&y_only.right())).abs() < 1e-15);
        // The right axis of a +z source with +y up is +x, so x is not mirrored.
        assert!((x_only.right() - Vec3::x()).norm() < 1e-15);
        Ok(())
    }

    #[test]
    fn pupil_offsets_stay_in_the_launch_plane() -> Result<()> {
        let source = SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![532.0])?
            .with_pupil(PupilGrid::square(2.0, 2.0, 2, 2)?)?;
        let rays = source.rays()?;
        assert_eq!(rays.len(), 4);
        for r in &rays {
            assert!((r.ray.origin.z + 5.0).abs() < 1e-12);
            assert!(r.ray.origin.x.abs() <= 2.0 && r.ray.origin.y.abs() <= 2.0);
        }
        Ok(())
    }

    #[test]
    fn degenerate_axes_are_rejected() {
        assert!(SourceGrid::new(Vec3::zeros(), Vec3::zeros(), vec![532.0]).is_err());
        assert!(SourceGrid::with_axes(Vec3::zeros(), Vec3::z(), Vec3::z(), vec![532.0]).is_err());
        assert!(SourceGrid::new(Vec3::zeros(), Vec3::z(), vec![]).is_err());
        assert!(SourceGrid::new(Vec3::zeros(), Vec3::z(), vec![0.0]).is_err());
    }
}
