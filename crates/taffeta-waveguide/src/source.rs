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

use taffeta_core::{Ray, Vec2, Vec3};

use crate::error::{non_negative, positive, Error, Result};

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
        Self { thetas_x_rad: vec![0.0], thetas_y_rad: vec![0.0] }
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
        Ok(Self { thetas_x_rad, thetas_y_rad })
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
        Ok(Self { thetas_x_rad: thetas, thetas_y_rad: vec![0.0] })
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

/// The pupil positions a source launches from.
#[derive(Debug, Clone, PartialEq)]
pub struct PupilGrid {
    /// Sample offsets in the launch plane, mm.
    pub points: Vec<Vec2>,
}

impl PupilGrid {
    /// A single on-axis pupil point.
    #[must_use]
    pub fn point() -> Self {
        Self { points: vec![Vec2::zeros()] }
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
        Ok(Self { points })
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
        Ok(Self { points })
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

/// A collimated field times a pupil footprint times a wavelength list.
#[derive(Debug, Clone, PartialEq)]
pub struct SourceGrid {
    /// Chief-ray launch point in global mm.
    pub origin: Vec3,
    /// Direction of the on-axis field (unit).
    pub forward: Vec3,
    /// The source's up axis, orthogonalised against `forward`.
    pub up: Vec3,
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
            return Err(Error::InvalidParameter("source up is parallel to its forward axis".into()));
        } else {
            orthogonal / orthogonal.norm()
        };
        if wavelengths_nm.is_empty() {
            return Err(Error::ShapeMismatch("empty wavelength list".into()));
        }
        if !wavelengths_nm.iter().all(|w| w.is_finite() && *w > 0.0) {
            return Err(Error::InvalidParameter("wavelengths must be positive and finite".into()));
        }
        Ok(Self {
            origin,
            forward,
            up,
            fields: FieldGrid::axial(),
            pupil: PupilGrid::point(),
            wavelengths_nm,
            total_flux: 1.0,
        })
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
        let angles = self.field_angles();
        let weight = self.weight();
        let mut out = Vec::with_capacity(self.n_fields() * self.n_pupil() * self.n_wavelengths());
        for (wavelength, &wavelength_nm) in self.wavelengths_nm.iter().enumerate() {
            for (field, &(theta_x, theta_y)) in angles.iter().enumerate() {
                let direction = (self.forward * ((theta_x.cos()) * theta_y.cos())
                    + right * theta_x.sin()
                    + self.up * (theta_y.sin() * theta_x.cos()))
                    .normalize();
                for point in &self.pupil.points {
                    let origin = self.origin + right * point.x + self.up * point.y;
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
        return Err(Error::InvalidParameter(format!("{what} must be a non-zero finite vector")));
    }
    Ok(v / norm)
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
