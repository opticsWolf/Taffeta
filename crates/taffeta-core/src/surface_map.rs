//! The geometry of a map on a curved surface: the surface's local axes, the map's
//! coordinates and the true area of a map cell.
//!
//! The sensor maps of the waveguide engine and the image analyses of the
//! sequential engine share it. The words here are those of a detector.
//!
//! # Shapes
//!
//! Smooth surfaces are supported: planes, conics, aspheres, biconics, toroids,
//! Forbes surfaces and the polynomial freeforms. A cone, a Powell roof and a
//! Fresnel lens have a point, a ridge or steps where no normal exists, so they
//! are refused. So is a shape from outside `taffeta-core`, whose smoothness is
//! not known.
//!
//! Every surface is a sheet `z = sag(x, y)`. A sphere is therefore at most the
//! hemisphere around its vertex.
//!
//! # Local axes
//!
//! At a hit, `ẑ'` is the surface normal on the detector's `+z` side. `x̂'` and `ŷ'`
//! are the detector's `x` and `y`, turned by the shortest rotation that takes the
//! detector axis to `ẑ'`. On a flat detector they are the detector's own axes.
//!
//! On a surface of revolution this is the same as carrying the axes from the
//! vertex along the meridian without twist. The angle between `x̂'` and the
//! meridian is then the azimuth of the hit, everywhere on the surface.
//!
//! No choice of axes can be free of twist in every direction on a curved surface.
//! Here the twist is in the azimuthal direction. Going once around the vertex at
//! slope `β`, the axes turn against the surface by `2π(1 − cos β)`: 0.8 % of a turn
//! at 7°, 13 % at 30° and a full turn at the edge of a hemisphere. The axes stay
//! smooth, because a sheet never turns by 180°.

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use crate::error::{Error, Result};
use crate::geometry::{Conic, Geometry, Shape};
use crate::irradiance::MapGrid;
use crate::{Frame, Vec2, Vec3};

/// What the two axes of a sensor's cell grid measure.
///
/// The last two are azimuthal: a point at azimuth `φ` around the detector's axis
/// is drawn at azimuth `φ`, at a radius that depends on the mapping. They need a
/// surface of revolution. On a map, `x` and `y` keep the detector's directions;
/// the inversion of an eye's image is not undone.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum SensorCoordinates {
    /// Detector-local `(x, y)` in mm: the surface seen along the detector's axis.
    /// This is the map of a flat detector.
    #[default]
    Projected,
    /// The radius is the arc length in mm from the vertex along the surface.
    ArcLength,
    /// The radius is the angle in **degrees**, seen from the point `(0, 0,
    /// from_z_mm)` of the detector's frame, between the vertex and the hit.
    ///
    /// The nodal point of an eye gives the visual angle. The centre of a sphere
    /// gives the arc length over the radius.
    FieldAngle {
        /// Local `z` of the point the angle is seen from, in mm. For light along
        /// the detector's `+z` a point in front of the detector is negative.
        from_z_mm: f64,
    },
}

impl SensorCoordinates {
    /// Checks the parameters alone, without a surface.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the point a field angle is seen from is not a
    /// finite distance other than zero from the vertex.
    pub fn validate(self) -> Result<Self> {
        match self {
            Self::FieldAngle { from_z_mm } if !(from_z_mm.is_finite() && from_z_mm != 0.0) => {
                Err(Error::InvalidParameter(format!(
                    "a field angle must be seen from a finite distance other than zero, got {from_z_mm} mm"
                )))
            }
            other => Ok(other),
        }
    }
}

/// The world-frame axes `(x̂', ŷ', ẑ')` at a point of the detector.
#[derive(Debug, Clone, Copy)]
pub struct LocalAxes {
    /// The detector's `x`, turned into the tangent plane.
    pub x: Vec3,
    /// The detector's `y`, turned into the tangent plane.
    pub y: Vec3,
    /// The surface normal on the detector's `+z` side.
    pub z: Vec3,
}

impl LocalAxes {
    /// The axes of a flat detector.
    #[must_use]
    pub fn flat(frame: &Frame) -> Self {
        Self {
            x: frame.to_global_direction(Vec3::x()),
            y: frame.to_global_direction(Vec3::y()),
            z: frame.axis(),
        }
    }

    /// The axes at `local`, a point on `geometry` in the detector's frame.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the surface has no normal there.
    pub fn curved(frame: &Frame, geometry: &dyn Geometry, local: &Vec3) -> Result<Self> {
        // The geometry's normal points to −z.
        let n = geometry
            .normal(local)
            .map(|normal| -normal)
            .filter(|n| n.z > -0.5 && n.iter().all(|c| c.is_finite()))
            .ok_or_else(|| {
                Error::InvalidParameter(format!(
                    "the detector has no normal at local ({}, {})",
                    local.x, local.y
                ))
            })?;
        // The shortest rotation from ẑ to n, applied to x̂ and ŷ.
        let scale = 1.0 / (1.0 + n.z);
        let xy = -n.x * n.y * scale;
        Ok(Self {
            x: frame.to_global_direction(Vec3::new(1.0 - n.x * n.x * scale, xy, -n.x)),
            y: frame.to_global_direction(Vec3::new(xy, 1.0 - n.y * n.y * scale, -n.y)),
            z: frame.to_global_direction(n),
        })
    }
}

/// Whether the shape is smooth, so that every point has a normal.
fn is_smooth(shape: &Shape) -> bool {
    match shape {
        Shape::Conic(_)
        | Shape::Asphere(_)
        | Shape::Biconic(_)
        | Shape::Toroidal(_)
        | Shape::XyPolynomial(_)
        | Shape::Zernike(_)
        | Shape::ForbesQcon(_)
        | Shape::ForbesQbfs(_) => true,
        Shape::ZernikeDeparture { base, .. } => is_smooth(base),
        Shape::AcylindricalRoof(_) | Shape::Axicon(_) | Shape::Fresnel(_) => false,
    }
}

/// Whether the shape is a surface of revolution about its axis.
fn is_radial(shape: &Shape) -> bool {
    matches!(
        shape,
        Shape::Conic(_) | Shape::Asphere(_) | Shape::ForbesQcon(_) | Shape::ForbesQbfs(_)
    )
}

/// The true area in mm² of the detector surface inside every cell of `grid`,
/// row-major `[iy·nx + ix]`.
///
/// `geometry` is the detector's surface. Divide a power map by the areas to get the irradiance per surface area. For a flat
/// detector in [`SensorCoordinates::Projected`] every entry is
/// [`MapGrid::cell_area`].
///
/// A cell that reaches past the rim of a hemisphere, or of an ellipsoid, has the
/// area of the part on the surface, and zero if there is none. The detector's
/// aperture is not considered, as on a flat map: a cell cut by it reads low.
///
/// # Errors
/// [`Error::InvalidParameter`] if the shape is not supported, the grid is not valid, an azimuthal mapping is asked of a
/// surface that is not one of revolution, the mapping folds or never reaches the
/// grid's corners, or a freeform is not defined over the whole grid.
pub fn cell_areas_mm2(
    geometry: &Arc<dyn Geometry>,
    grid: &MapGrid,
    coordinates: SensorCoordinates,
) -> Result<Vec<f64>> {
    grid.validate()?;
    let coordinates = coordinates.validate()?;
    let shape = smooth_shape(geometry.as_ref())?;
    let flat = matches!(&shape, Shape::Conic(conic) if conic.radius().is_infinite());
    if flat && coordinates == SensorCoordinates::Projected {
        return Ok(vec![grid.cell_area(); grid.len()]);
    }
    if is_radial(&shape) {
        return Ok(Meridian::new(geometry, coordinates, corner_radius(grid))?.cell_areas(grid));
    }
    if coordinates != SensorCoordinates::Projected {
        return Err(not_radial());
    }
    let mut areas = Vec::with_capacity(grid.len());
    for iy in 0..grid.ny {
        for ix in 0..grid.nx {
            let (x, y) = (edge(grid.x_mm, grid.nx, ix), edge(grid.y_mm, grid.ny, iy));
            let far = (edge(grid.x_mm, grid.nx, ix + 1), edge(grid.y_mm, grid.ny, iy + 1));
            areas.push(patch_area(geometry.as_ref(), (x, far.0), (y, far.1))?);
        }
    }
    Ok(areas)
}

/// The shape of a detector this module can treat.
///
/// # Errors
/// [`Error::InvalidParameter`] for a shape that is not smooth or not built in.
pub fn smooth_shape(geometry: &dyn Geometry) -> Result<Shape> {
    geometry
        .shape()
        .filter(is_smooth)
        .ok_or_else(|| Error::InvalidParameter("a curved detector must be a smooth built-in shape".into()))
}

fn not_radial() -> Error {
    Error::InvalidParameter(
        "arc-length and field-angle coordinates need a detector that is a surface of revolution".into(),
    )
}

/// The largest distance of the grid's corners from the origin.
#[must_use]
pub fn corner_radius(grid: &MapGrid) -> f64 {
    let far = |(a, b): (f64, f64)| a.abs().max(b.abs());
    far(grid.x_mm).hypot(far(grid.y_mm))
}

/// Line `index` of the `count + 1` cell borders of one axis.
#[allow(clippy::cast_precision_loss)]
fn edge((low, high): (f64, f64), count: usize, index: usize) -> f64 {
    if index == count {
        high
    } else {
        low + (high - low) * (index as f64 / count as f64)
    }
}

/// The eight-point Gauss-Legendre rule on `[-1, 1]`: positive nodes, weights.
const GAUSS_8: [(f64, f64); 4] = [
    (0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.525_532_409_916_329, 0.313_706_645_877_887_3),
    (0.796_666_477_413_626_7, 0.222_381_034_453_374_48),
    (0.960_289_856_497_536_2, 0.101_228_536_290_376_26),
];

/// The nodes and weights of the rule on `[a, b]`.
fn gauss(a: f64, b: f64) -> impl Iterator<Item = (f64, f64)> {
    let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
    GAUSS_8
        .into_iter()
        .flat_map(move |(x, w)| [(mid - half * x, half * w), (mid + half * x, half * w)])
}

fn integrate(a: f64, b: f64, f: &impl Fn(f64) -> f64) -> f64 {
    // An empty interval may sit on the rim, where the integrand has no value.
    if a >= b {
        return 0.0;
    }
    gauss(a, b).map(|(x, w)| w * f(x)).sum()
}

/// `∫ f` over `[a, b]` by bisection, for a positive integrand that may end in a
/// square root.
fn integrate_adaptive(a: f64, b: f64, f: &impl Fn(f64) -> f64) -> f64 {
    fn refine(a: f64, b: f64, whole: f64, scale: f64, depth: u32, f: &impl Fn(f64) -> f64) -> f64 {
        let mid = 0.5 * (a + b);
        let (left, right) = (integrate(a, mid, f), integrate(mid, b, f));
        if depth == 0 || (left + right - whole).abs() <= 1e-14 * scale {
            return left + right;
        }
        refine(a, mid, left, scale, depth - 1, f) + refine(mid, b, right, scale, depth - 1, f)
    }
    if a >= b {
        return 0.0;
    }
    let whole = integrate(a, b, f);
    refine(a, b, whole, whole.abs(), 48, f)
}

/// The area of a freeform over the rectangle `x × y`.
fn patch_area(geometry: &dyn Geometry, x: (f64, f64), y: (f64, f64)) -> Result<f64> {
    fn rule(geometry: &dyn Geometry, x: (f64, f64), y: (f64, f64)) -> Option<f64> {
        let mut sum = 0.0;
        for (px, wx) in gauss(x.0, x.1) {
            for (py, wy) in gauss(y.0, y.1) {
                let (zx, zy) = geometry.sag_gradient(px, py)?;
                sum += wx * wy * (1.0 + zx * zx + zy * zy).sqrt();
            }
        }
        sum.is_finite().then_some(sum)
    }
    fn refine(geometry: &dyn Geometry, x: (f64, f64), y: (f64, f64), whole: f64, depth: u32) -> Option<f64> {
        let (mx, my) = (0.5 * (x.0 + x.1), 0.5 * (y.0 + y.1));
        let quarters = [
            ((x.0, mx), (y.0, my)),
            ((mx, x.1), (y.0, my)),
            ((x.0, mx), (my, y.1)),
            ((mx, x.1), (my, y.1)),
        ];
        let mut parts = [0.0; 4];
        for (part, (x, y)) in parts.iter_mut().zip(quarters) {
            *part = rule(geometry, x, y)?;
        }
        let sum: f64 = parts.iter().sum();
        if depth == 0 || (sum - whole).abs() <= 1e-12 * sum {
            return Some(sum);
        }
        let mut total = 0.0;
        for (part, (x, y)) in parts.into_iter().zip(quarters) {
            total += refine(geometry, x, y, part, depth - 1)?;
        }
        Some(total)
    }
    rule(geometry, x, y)
        .and_then(|whole| refine(geometry, x, y, whole, 8))
        .ok_or_else(|| {
            Error::InvalidParameter(format!(
                "the detector is not defined over the whole cell at local ({}, {})",
                x.0, y.0
            ))
        })
}

/// Panels of the tabulated meridian.
const PANELS: usize = 256;

/// The meridian of a surface of revolution, from the vertex outwards.
///
/// It is followed in a parameter `t` in which everything is smooth. Where the
/// surface has a rim of vertical slope at radius `ρ_max`, `ρ = ρ_max·sin t`;
/// otherwise `t = ρ`. Arc length, cap area and map radius are tabulated at the
/// panel borders and completed by quadrature inside a panel, which is exact to
/// round-off.
#[derive(Debug)]
pub struct Meridian {
    geometry: Arc<dyn Geometry>,
    /// The undeformed conic, whose slope has a closed form at the rim.
    conic: Option<Conic>,
    rim_mm: Option<f64>,
    coordinates: SensorCoordinates,
    step: f64,
    arc: Vec<f64>,
    area: Vec<f64>,
    map: Vec<f64>,
}

impl Meridian {
    /// Follows the meridian as far as a map radius of `reach`, or to the rim.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] for a shape that is not a smooth surface of
    /// revolution, or a mapping that folds or never gets to `reach`.
    pub fn new(geometry: &Arc<dyn Geometry>, coordinates: SensorCoordinates, reach: f64) -> Result<Self> {
        let shape = smooth_shape(geometry.as_ref())?;
        if !is_radial(&shape) {
            return Err(not_radial());
        }
        let rim_mm = geometry.base_conic().and_then(|base| {
            let q = (1.0 + base.conic_constant) * base.curvature * base.curvature;
            (q > 0.0).then(|| 1.0 / q.sqrt())
        });
        let mut meridian = Self {
            geometry: Arc::clone(geometry),
            conic: match shape {
                Shape::Conic(conic) => Some(conic),
                _ => None,
            },
            rim_mm,
            coordinates,
            step: 0.0,
            arc: vec![0.0],
            area: vec![0.0],
            map: vec![0.0],
        };
        #[allow(clippy::cast_precision_loss)]
        let step = meridian.end(reach)? / PANELS as f64;
        meridian.step = step;
        #[allow(clippy::cast_precision_loss)]
        for i in 0..PANELS {
            let (a, b) = (i as f64 * step, (i + 1) as f64 * step);
            // Arc length grows by itself; a view from outside may fold.
            if gauss(a, b).any(|(t, _)| !matches!(meridian.map_speed(t), Some(speed) if speed > 0.0)) {
                return Err(Error::InvalidParameter(
                    "the detector folds over in these coordinates, or is not defined out to the map's corners".into(),
                ));
            }
            meridian
                .arc
                .push(meridian.arc[i] + integrate(a, b, &|t| meridian.speed(t)));
            meridian
                .area
                .push(meridian.area[i] + integrate(a, b, &|t| TAU * meridian.rho(t) * meridian.speed(t)));
            let map = meridian.map_radius(b);
            meridian.map.push(map);
        }
        if !meridian.area[PANELS].is_finite() || !meridian.map[PANELS].is_finite() {
            return Err(Error::InvalidParameter("the detector's area is not finite".into()));
        }
        Ok(meridian)
    }

    /// The parameter to stop at.
    fn end(&self, reach: f64) -> Result<f64> {
        if self.rim_mm.is_some() {
            return Ok(FRAC_PI_2);
        }
        let SensorCoordinates::FieldAngle { from_z_mm } = self.coordinates else {
            // Neither the radius nor the arc length is shorter than ρ.
            return Ok(reach);
        };
        let mut end = from_z_mm.abs();
        for _ in 0..40 {
            if self.map_radius(end) >= reach {
                return Ok(end);
            }
            end *= 2.0;
        }
        Err(Error::InvalidParameter(format!(
            "the detector is not seen at {reach} degrees from local z = {from_z_mm} mm"
        )))
    }

    fn rho(&self, t: f64) -> f64 {
        self.rim_mm.map_or(t, |rim| rim * t.sin())
    }

    /// `dρ/dt` and `dz/dt`.
    fn velocity(&self, t: f64) -> Option<(f64, f64)> {
        let rho = self.rho(t);
        let along = self.rim_mm.map_or(1.0, |rim| rim * t.cos());
        match (&self.conic, self.rim_mm) {
            // The slope is cρ/cos t, so the cosine cancels.
            (Some(conic), Some(rim)) => Some((along, conic.curvature * rho * rim)),
            _ => {
                let (slope, _) = self.geometry.sag_gradient(rho, 0.0)?;
                Some((along, slope * along))
            }
        }
    }

    /// `ds/dt`, the arc length per parameter.
    fn speed(&self, t: f64) -> f64 {
        self.velocity(t).map_or(f64::NAN, |(rho, z)| rho.hypot(z))
    }

    fn sag(&self, t: f64) -> f64 {
        let rho = self.rho(t);
        let sag = match (&self.conic, self.rim_mm) {
            (Some(conic), Some(_)) => Some(conic.curvature * rho * rho / (1.0 + t.cos())),
            // Just inside the rim, where round-off may leave the domain.
            (None, Some(_)) => self.geometry.sag(rho * (1.0 - 1e-15), 0.0),
            _ => self.geometry.sag(rho, 0.0),
        };
        sag.unwrap_or(f64::NAN)
    }

    /// The map radius at `t`.
    fn map_radius(&self, t: f64) -> f64 {
        match self.coordinates {
            SensorCoordinates::Projected => self.rho(t),
            SensorCoordinates::ArcLength => self.arc_at(t),
            SensorCoordinates::FieldAngle { from_z_mm } => field_angle_deg(self.rho(t), self.sag(t), from_z_mm),
        }
    }

    /// The derivative of [`Self::map_radius`].
    fn map_speed(&self, t: f64) -> Option<f64> {
        let (rho_speed, z_speed) = self.velocity(t)?;
        Some(match self.coordinates {
            SensorCoordinates::Projected => rho_speed,
            SensorCoordinates::ArcLength => rho_speed.hypot(z_speed),
            SensorCoordinates::FieldAngle { from_z_mm } => {
                let toward = -from_z_mm.signum();
                let (rho, w) = (self.rho(t), toward * (self.sag(t) - from_z_mm));
                ((rho_speed * w - rho * toward * z_speed) / (rho * rho + w * w)).to_degrees()
            }
        })
    }

    /// The panel `t` lies in.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    fn panel(&self, t: f64) -> usize {
        ((t / self.step) as usize).min(self.arc.len() - 1)
    }

    fn arc_at(&self, t: f64) -> f64 {
        let i = self.panel(t);
        #[allow(clippy::cast_precision_loss)]
        let start = i as f64 * self.step;
        self.arc[i] + integrate(start, t, &|t| self.speed(t))
    }

    /// The area of the cap from the vertex to `t`.
    fn area_at(&self, t: f64) -> f64 {
        let i = self.panel(t);
        #[allow(clippy::cast_precision_loss)]
        let start = i as f64 * self.step;
        self.area[i] + integrate(start, t, &|t| TAU * self.rho(t) * self.speed(t))
    }

    /// The arc length from the vertex to a hit, or `None` past the tabulated
    /// part, which no cell of the map reaches.
    #[must_use]
    pub fn arc_to(&self, local: &Vec3) -> Option<f64> {
        let rho = local.x.hypot(local.y);
        let t = match (self.rim_mm, &self.conic) {
            (None, _) => rho,
            // sin and cos of t; well conditioned up to the rim.
            (Some(rim), Some(conic)) => {
                (rho / rim).atan2(1.0 - (1.0 + conic.conic_constant) * conic.curvature * local.z)
            }
            (Some(rim), None) => (rho / rim).min(1.0).asin(),
        };
        #[allow(clippy::cast_precision_loss)]
        let end = self.step * PANELS as f64;
        // A hit on the rim of the surface may round past it.
        let t = if self.rim_mm.is_some() { t.min(end) } else { t };
        (t <= end).then(|| self.arc_at(t))
    }

    /// The parameter at map radius `m`, inside the tabulated part.
    fn parameter(&self, m: f64) -> f64 {
        if self.coordinates == SensorCoordinates::Projected {
            return self.rim_mm.map_or(m, |rim| (m / rim).min(1.0).asin());
        }
        let i = self.map.partition_point(|&at| at <= m).clamp(1, PANELS) - 1;
        #[allow(clippy::cast_precision_loss)]
        let (mut low, mut high) = (i as f64 * self.step, (i + 1) as f64 * self.step);
        let share = (m - self.map[i]) / (self.map[i + 1] - self.map[i]);
        let mut t = low + (high - low) * share.clamp(0.0, 1.0);
        // Newton's iteration, held inside the panel.
        for _ in 0..60 {
            let error = self.map_radius(t) - m;
            if error > 0.0 {
                high = t;
            } else {
                low = t;
            }
            let next = t - error / self.map_speed(t).unwrap_or(f64::NAN);
            let next = if next >= low && next <= high {
                next
            } else {
                0.5 * (low + high)
            };
            if (next - t).abs() <= 4.0 * f64::EPSILON * t {
                return next;
            }
            t = next;
        }
        t
    }

    /// The area of every cell, by Stokes' theorem.
    ///
    /// With `A(m)` the area of the cap out to map radius `m`, the area element is
    /// `d(A/2π) ∧ dφ`. The area of a cell is thus the integral of `A/2π dφ` along its
    /// border, which is smooth and one-dimensional. Neighbours share their border
    /// integrals. Where the rim cuts a cell, the border follows the rim.
    fn cell_areas(&self, grid: &MapGrid) -> Vec<f64> {
        let rim = if self.rim_mm.is_some() {
            self.map[PANELS]
        } else {
            f64::INFINITY
        };
        // ∫ A/(2π m²) dp along the line at distance `q`, times q.
        let line = |q: f64, a: f64, b: f64| {
            if q == 0.0 || q.abs() >= rim {
                return 0.0;
            }
            let half = if rim.is_finite() {
                ((rim - q) * (rim + q)).sqrt()
            } else {
                f64::INFINITY
            };
            let density = |p: f64| {
                let m = p.hypot(q);
                self.area_at(self.parameter(m)) / (TAU * m * m)
            };
            q * integrate_adaptive(a.max(-half), b.min(half), &density)
        };
        let (nx, ny) = (grid.nx, grid.ny);
        let x = |ix| edge(grid.x_mm, nx, ix);
        let y = |iy| edge(grid.y_mm, ny, iy);
        let rows: Vec<f64> = (0..=ny)
            .flat_map(|iy| (0..nx).map(move |ix| (ix, iy)))
            .map(|(ix, iy)| line(y(iy), x(ix), x(ix + 1)))
            .collect();
        let columns: Vec<f64> = (0..ny)
            .flat_map(|iy| (0..=nx).map(move |ix| (ix, iy)))
            .map(|(ix, iy)| line(x(ix), y(iy), y(iy + 1)))
            .collect();
        let mut areas = Vec::with_capacity(nx * ny);
        for iy in 0..ny {
            for ix in 0..nx {
                let cell = [(x(ix), x(ix + 1)), (y(iy), y(iy + 1))];
                let nearest = nearest(cell[0]).hypot(nearest(cell[1]));
                if nearest >= rim {
                    areas.push(0.0);
                    continue;
                }
                let around = rows[(iy + 1) * nx + ix] - rows[iy * nx + ix] + columns[iy * (nx + 1) + ix + 1]
                    - columns[iy * (nx + 1) + ix];
                let on_rim = self.area[PANELS] / TAU * arc_inside(cell, rim);
                areas.push((around + on_rim).max(0.0));
            }
        }
        areas
    }
}

/// The distance of an interval from zero.
fn nearest((low, high): (f64, f64)) -> f64 {
    if low > 0.0 {
        low
    } else if high < 0.0 {
        -high
    } else {
        0.0
    }
}

/// The angle of the circle of radius `m` about the origin that lies in the cell.
fn arc_inside([x, y]: [(f64, f64); 2], m: f64) -> f64 {
    let farthest = x.0.abs().max(x.1.abs()).hypot(y.0.abs().max(y.1.abs()));
    if farthest <= m {
        return 0.0;
    }
    // Half the chord a line cuts off; well conditioned for a line close to the rim.
    let half = |line: f64| ((m - line) * (m + line)).sqrt();
    let mut cuts = vec![0.0, TAU];
    for line in [x.0, x.1] {
        if line.abs() < m {
            let angle = half(line).atan2(line);
            cuts.extend([angle, TAU - angle]);
        }
    }
    for line in [y.0, y.1] {
        if line.abs() < m {
            let angle = line.atan2(half(line));
            cuts.extend([angle.rem_euclid(TAU), PI - angle]);
        }
    }
    cuts.sort_by(f64::total_cmp);
    cuts.windows(2)
        .filter(|pair| {
            let (sin, cos) = (0.5 * (pair[0] + pair[1])).sin_cos();
            let (px, py) = (m * cos, m * sin);
            // A border that touches the rim has its middle right on it.
            px >= x.0 && px <= x.1 && py >= y.0 && py <= y.1
        })
        .map(|pair| pair[1] - pair[0])
        .sum()
}

/// The angle in degrees between the vertex and the point `(ρ, z)`, seen from
/// `from_z_mm` on the axis.
#[must_use]
pub fn field_angle_deg(rho: f64, z: f64, from_z_mm: f64) -> f64 {
    rho.atan2(-from_z_mm.signum() * (z - from_z_mm)).to_degrees()
}

/// A point at radius `m` in the azimuth of `local`.
#[must_use]
pub fn azimuthal(local: &Vec3, m: f64) -> Vec2 {
    let rho = local.x.hypot(local.y);
    if rho == 0.0 {
        return Vec2::zeros();
    }
    Vec2::new(local.x / rho * m, local.y / rho * m)
}
