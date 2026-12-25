//! What a generated lens does: blur, distortion, vignetting and focus from real rays.
//!
//! The rays are aimed at the edge of the real stop and followed to the last surface. The image plane
//! is then put where the blur, over all fields and wavelengths together, is smallest. That distance
//! may be negative: an eyepiece can have its focal plane inside.

use taffeta_core::{Ray, Vec3};
use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::analysis::sampling::PupilPattern;
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::{
    BundleOptions, Conjugate, Field, Pupil, ResolvedSystem, SequentialSystem, SurfaceRole, trace_bundle,
};

use crate::error::{Error, Result};

/// The rays stop this fraction inside the rim of the stop, so rounding never clips the outer ring.
const RIM: f64 = 0.999;

/// How the image height should grow with the field.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum Mapping {
    /// `f·tan θ`: straight lines stay straight.
    #[default]
    Rectilinear,
    /// `f·θ`: equal angles make equal heights, as in most fisheye lenses.
    Equidistant,
}

/// What to measure a lens with.
#[derive(Debug, Clone, PartialEq)]
pub struct Probe {
    /// Fields, the first one on the axis.
    pub fields: Vec<Field>,
    /// Vacuum wavelengths in nm; the first one is the reference for distortion.
    pub wavelengths_nm: Vec<f64>,
    /// Rings of rays in the pupil.
    pub rings: usize,
    /// The image height that counts as free of distortion.
    pub mapping: Mapping,
}

impl Probe {
    /// The axis, 70 % and 100 % of a half field in degrees, at the d, F and C lines.
    #[must_use]
    pub fn visible(half_field_deg: f64) -> Self {
        Self::new([0.0, 0.7, 1.0].map(|h| Field::angle_y(h * half_field_deg)).to_vec())
    }

    /// The given fields at the d, F and C lines.
    #[must_use]
    pub fn new(fields: Vec<Field>) -> Self {
        use taffeta_core::material::lines;
        Self {
            fields,
            wavelengths_nm: vec![lines::D, lines::F, lines::C],
            rings: 4,
            mapping: Mapping::Rectilinear,
        }
    }

    /// Sets the wavelengths.
    #[must_use]
    pub fn wavelengths(mut self, wavelengths_nm: &[f64]) -> Self {
        self.wavelengths_nm = wavelengths_nm.to_vec();
        self
    }

    /// Sets the number of rings of rays in the pupil.
    #[must_use]
    pub fn rings(mut self, rings: usize) -> Self {
        self.rings = rings;
        self
    }

    /// Sets the image height that counts as free of distortion.
    #[must_use]
    pub fn mapping(mut self, mapping: Mapping) -> Self {
        self.mapping = mapping;
        self
    }
}

/// The image of one field point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FieldPerformance {
    /// The field.
    pub field: Field,
    /// RMS blur radius over all wavelengths about their common centre, in mm.
    pub rms_spot_mm: f64,
    /// Where the chief ray of the reference wavelength lands, `[x, y]` in mm.
    pub image_mm: [f64; 2],
    /// Distance from the ideal image point over the ideal height, in percent; `None` on the axis.
    pub distortion_percent: Option<f64>,
    /// Angle of the chief ray to the axis in image space, in degrees.
    pub chief_angle_deg: f64,
    /// Fraction of the rays through the stop that no other surface cuts off.
    pub transmitted: f64,
}

/// The traced performance of a lens.
#[derive(Debug, Clone, PartialEq)]
pub struct Performance {
    /// One entry per field, in the order of the probe.
    pub fields: Vec<FieldPerformance>,
    /// Distance from the last surface to the plane of best focus, in mm.
    pub focus_mm: f64,
}

impl Performance {
    /// The RMS blur radius over all fields, in mm.
    #[must_use]
    pub fn mean_spot_mm(&self) -> f64 {
        let sum: f64 = self.fields.iter().map(|f| f.rms_spot_mm.powi(2)).sum();
        (sum / self.fields.len().max(1) as f64).sqrt()
    }

    /// The largest RMS blur radius of any field, in mm.
    #[must_use]
    pub fn worst_spot_mm(&self) -> f64 {
        self.fields.iter().map(|f| f.rms_spot_mm).fold(0.0, f64::max)
    }

    /// The largest distortion of any field, in percent, without its sign.
    #[must_use]
    pub fn distortion_percent(&self) -> f64 {
        self.fields
            .iter()
            .filter_map(|f| f.distortion_percent)
            .fold(0.0, |worst, value| f64::max(worst, value.abs()))
    }

    /// The largest chief-ray angle in image space, in degrees.
    #[must_use]
    pub fn chief_angle_deg(&self) -> f64 {
        self.fields.iter().map(|f| f.chief_angle_deg).fold(0.0, f64::max)
    }

    /// The smallest transmitted fraction of any field.
    #[must_use]
    pub fn transmitted(&self) -> f64 {
        self.fields.iter().map(|f| f.transmitted).fold(1.0, f64::min)
    }
}

/// A ray after the last surface: where it crosses the last vertex plane, and its slope.
#[derive(Clone, Copy)]
struct Exit {
    at: [f64; 2],
    slope: [f64; 2],
}

/// The axis the light leaves along, with the two directions across it.
struct ExitFrame {
    origin: Vec3,
    along: Vec3,
    x: Vec3,
    y: Vec3,
}

impl ExitFrame {
    fn of(system: &ResolvedSystem, axial: &Ray) -> Result<Self> {
        let last = system
            .last_optical_index()
            .and_then(|index| system.surfaces().get(index))
            .ok_or_else(|| Error::InvalidParameter("the lens has no surface".to_string()))?;
        let along = axial.direction.normalize();
        let y = Vec3::y() - along * along.y;
        let y = if y.norm() > 1e-6 {
            y
        } else {
            Vec3::z() - along * along.z
        };
        let y = y.normalize();
        Ok(Self {
            origin: last.vertex(),
            along,
            x: y.cross(&along),
            y,
        })
    }

    fn exit(&self, ray: &Ray) -> Option<Exit> {
        let forward = ray.direction.dot(&self.along);
        if forward < 1e-6 {
            return None;
        }
        let from = ray.origin - self.origin;
        let slope = [
            ray.direction.dot(&self.x) / forward,
            ray.direction.dot(&self.y) / forward,
        ];
        let depth = from.dot(&self.along);
        Some(Exit {
            at: [
                from.dot(&self.x) - depth * slope[0],
                from.dot(&self.y) - depth * slope[1],
            ],
            slope,
        })
    }
}

/// `system` without its image plane.
pub(super) fn without_image(system: &SequentialSystem) -> SequentialSystem {
    let mut bare = system.clone();
    bare.surfaces.retain(|surface| surface.role != SurfaceRole::Image);
    if let Some(last) = bare.surfaces.last_mut() {
        last.thickness_mm = 0.0;
    }
    bare
}

/// Traces `system` for every field and wavelength of `probe` and finds its best focus.
///
/// An image plane in `system` is ignored.
///
/// # Errors
/// [`Error::InvalidParameter`] when a field cannot be traced at all, and the errors of the trace.
pub fn evaluate(system: &SequentialSystem, probe: &Probe) -> Result<Performance> {
    let bare = without_image(system);
    let resolved = bare.resolve()?;
    let reference = *probe
        .wavelengths_nm
        .first()
        .ok_or_else(|| Error::InvalidParameter("a probe needs a wavelength".to_string()))?;
    let paraxial = ParaxialSystem::new(&resolved, reference)?;
    // Rays are aimed through the lens without its mounts, which would hide the way to the stop.
    let open = if paraxial.is_astigmatic() {
        let mut open = bare.clone();
        for surface in &mut open.surfaces {
            surface.surface.aperture = None;
        }
        open.resolve()?
    } else {
        resolved.clone()
    };
    let mut pupils = vec![Pupil::on_axis()];
    pupils.extend(
        PupilPattern::hexapolar(probe.rings)
            .points()
            .into_iter()
            .filter(|pupil| pupil.radius() > 0.0)
            .map(|pupil| pupil.scaled(RIM)),
    );
    let on_axis = match resolved.conjugate() {
        Conjugate::Infinite => Field::on_axis(),
        Conjugate::Finite { .. } => Field::height(0.0, 0.0),
    };
    let axial = launch(&open, &paraxial, on_axis, &pupils[..1], reference)?
        .first()
        .copied()
        .flatten()
        .ok_or_else(|| Error::InvalidParameter("no ray along the axis reaches the stop".to_string()))?;
    let axial = follow(&resolved, &[axial], reference)?
        .first()
        .copied()
        .flatten()
        .ok_or_else(|| Error::InvalidParameter("no ray along the axis leaves the lens".to_string()))?;
    let frame = ExitFrame::of(&resolved, &axial)?;

    // Per field: the chief ray, the exits, and the transmitted fraction.
    let mut traced = Vec::with_capacity(probe.fields.len());
    for &field in &probe.fields {
        let launched: Vec<Ray> = launch(&open, &paraxial, field, &pupils, reference)?
            .into_iter()
            .flatten()
            .collect();
        let mut exits = Vec::with_capacity(launched.len() * probe.wavelengths_nm.len());
        let mut chief = None;
        for (index, &wavelength_nm) in probe.wavelengths_nm.iter().enumerate() {
            let passed = follow(&resolved, &launched, wavelength_nm)?;
            if index == 0 {
                chief = passed.first().copied().flatten().and_then(|ray| frame.exit(&ray));
            }
            exits.extend(passed.iter().flatten().filter_map(|ray| frame.exit(ray)));
        }
        let chief = chief
            .or_else(|| middle(&exits))
            .ok_or_else(|| Error::InvalidParameter(format!("no ray of the field {field:?} passes through the lens")))?;
        let transmitted = exits.len() as f64 / (pupils.len() * probe.wavelengths_nm.len()) as f64;
        traced.push((field, chief, exits, transmitted));
    }

    let focus_mm = best_focus(traced.iter().map(|(_, _, exits, _)| exits.as_slice()))?;
    let fields = traced
        .iter()
        .map(|(field, chief, exits, transmitted)| {
            let image_mm = [0, 1].map(|axis| chief.at[axis] + focus_mm * chief.slope[axis]);
            FieldPerformance {
                field: *field,
                rms_spot_mm: spread(exits, focus_mm),
                image_mm,
                distortion_percent: ideal_image(&paraxial, *field, probe.mapping).and_then(|ideal| {
                    let height = ideal[0].hypot(ideal[1]);
                    // The sign of the image depends on the number of mirrors, so compare sizes.
                    (height > 1e-9).then(|| {
                        let miss = [0, 1].map(|axis| image_mm[axis].abs() - ideal[axis].abs());
                        let outward = (miss[0] * ideal[0].abs() + miss[1] * ideal[1].abs()).signum();
                        100.0 * outward * miss[0].hypot(miss[1]) / height
                    })
                }),
                chief_angle_deg: chief.slope[0].hypot(chief.slope[1]).atan().to_degrees(),
                transmitted: *transmitted,
            }
        })
        .collect();
    Ok(Performance { fields, focus_mm })
}

/// The mean of the exits, standing in for a chief ray that a mirror's hole or a stop swallows.
fn middle(exits: &[Exit]) -> Option<Exit> {
    if exits.is_empty() {
        return None;
    }
    let count = exits.len() as f64;
    let mean = |pick: &dyn Fn(&Exit) -> f64| exits.iter().map(pick).sum::<f64>() / count;
    Some(Exit {
        at: [mean(&|e| e.at[0]), mean(&|e| e.at[1])],
        slope: [mean(&|e| e.slope[0]), mean(&|e| e.slope[1])],
    })
}

/// The plane that minimises the summed blur of the fields: the blur is a parabola in the distance.
fn best_focus<'a>(fields: impl Iterator<Item = &'a [Exit]>) -> Result<f64> {
    let (mut cross, mut square) = (0.0, 0.0);
    for exits in fields {
        let Some(mean) = middle(exits) else { continue };
        let count = exits.len() as f64;
        for exit in exits {
            for axis in 0..2 {
                let slope = exit.slope[axis] - mean.slope[axis];
                cross += (exit.at[axis] - mean.at[axis]) * slope / count;
                square += slope * slope / count;
            }
        }
    }
    if square < 1e-18 {
        return Err(Error::InvalidParameter(
            "the light leaves the lens parallel, so there is no image to measure".to_string(),
        ));
    }
    Ok(-cross / square)
}

fn spread(exits: &[Exit], focus_mm: f64) -> f64 {
    let Some(mean) = middle(exits) else { return f64::NAN };
    let sum: f64 = exits
        .iter()
        .map(|exit| {
            (0..2)
                .map(|axis| (exit.at[axis] - mean.at[axis] + focus_mm * (exit.slope[axis] - mean.slope[axis])).powi(2))
                .sum::<f64>()
        })
        .sum();
    (sum / exits.len() as f64).sqrt()
}

fn ideal_image(paraxial: &ParaxialSystem, field: Field, mapping: Mapping) -> Option<[f64; 2]> {
    match field {
        Field::Angle { x_deg, y_deg } => {
            let map = |degrees: f64| match mapping {
                Mapping::Rectilinear => degrees.to_radians().tan(),
                Mapping::Equidistant => degrees.to_radians(),
            };
            let along = |efl: Option<f64>, degrees: f64| {
                if degrees == 0.0 {
                    Some(0.0)
                } else {
                    efl.map(|efl| efl * map(degrees))
                }
            };
            Some([along(paraxial.efl_x(), x_deg)?, along(paraxial.efl_y(), y_deg)?])
        }
        Field::Height { x_mm, y_mm } => paraxial.magnification().map(|m| [m * x_mm, m * y_mm]),
    }
}

/// The rays of one field through the given points of the stop; `None` where the aim fails.
pub(super) fn launch(
    system: &ResolvedSystem,
    paraxial: &ParaxialSystem,
    field: Field,
    pupils: &[Pupil],
    wavelength_nm: f64,
) -> Result<Vec<Option<Ray>>> {
    if paraxial.is_astigmatic() {
        return launch_astigmatic(system, paraxial, field, pupils, wavelength_nm);
    }
    let stop_radius = paraxial.stop_radius()?;
    let launcher = Launcher::new(system, wavelength_nm)?
        .with_mode(AimingMode::RealIterative)
        .with_tolerance(1e-5 * stop_radius);
    let aimed = launcher.for_field(field)?;
    Ok(pupils
        .iter()
        .map(|&pupil| {
            aimed
                .aim(pupil)
                .ok()
                .filter(|aim| launcher.unreachable_reason(aim).is_none())
                .map(|aim| aim.ray)
        })
        .collect())
}

/// [`launch`] for a lens with cylinders, whose entrance pupil is at two places at once: every ray is
/// aimed at the real stop with Newton steps, each starting from the ray before it.
fn launch_astigmatic(
    system: &ResolvedSystem,
    paraxial: &ParaxialSystem,
    field: Field,
    pupils: &[Pupil],
    wavelength_nm: f64,
) -> Result<Vec<Option<Ray>>> {
    let direction = field.direction().ok_or_else(|| {
        Error::InvalidParameter("a lens with cylinders is measured with its object at infinity".to_string())
    })?;
    let stop = paraxial
        .stop_index()
        .ok_or_else(|| Error::InvalidParameter("the lens has no stop".to_string()))?;
    let stop_radius = paraxial.stop_radius()?;
    let largest = system
        .surfaces()
        .iter()
        .filter_map(|surface| surface.semi_diameter_mm())
        .fold(paraxial_reach(paraxial, stop_radius), f64::max);
    let start_z = system.surfaces()[0].vertex().z - 2.0 * largest;
    let ray_from =
        |at: [f64; 2], direction: Vec3| Ray::new(Vec3::new(at[0], at[1], start_z), direction, wavelength_nm, 1.0);
    // The front of the lens is crossed about where the smaller field before crossed it.
    let slope = [direction.x / direction.z, direction.y / direction.z];
    let mut crossing = [0.0; 2];
    let step = 1e-3 * stop_radius;
    let aim = |target: [f64; 2], mut at: [f64; 2], direction: Vec3| -> Option<[f64; 2]> {
        let hit = |at: [f64; 2]| -> Option<[f64; 2]> {
            let result = taffeta_seq::trace::trace(system, &ray_from(at, direction).ok()?).ok()?;
            result.record(stop).map(|record| [record.local.x, record.local.y])
        };
        for _ in 0..25 {
            let here = hit(at)?;
            let miss = [here[0] - target[0], here[1] - target[1]];
            if miss[0].hypot(miss[1]) < 1e-5 * stop_radius {
                return Some(at);
            }
            let (dx, dy) = (hit([at[0] + step, at[1]])?, hit([at[0], at[1] + step])?);
            let (a, c) = ((dx[0] - here[0]) / step, (dx[1] - here[1]) / step);
            let (b, d) = ((dy[0] - here[0]) / step, (dy[1] - here[1]) / step);
            let determinant = a * d - b * c;
            if determinant.abs() < 1e-12 {
                return None;
            }
            let mut change = [
                (d * miss[0] - b * miss[1]) / determinant,
                (a * miss[1] - c * miss[0]) / determinant,
            ];
            // Never move farther than the lens is wide, or the next ray may miss everything.
            let length = change[0].hypot(change[1]);
            if length > 0.5 * largest {
                change.iter_mut().for_each(|value| *value *= 0.5 * largest / length);
            }
            at = [at[0] - change[0], at[1] - change[1]];
        }
        None
    };
    const STEPS: u32 = 8;
    let mut start = [0.0; 2];
    for step in 1..=STEPS {
        let slope = slope.map(|value| value * f64::from(step) / f64::from(STEPS));
        let direction = Vec3::new(slope[0], slope[1], 1.0).normalize();
        start = [0, 1].map(|axis| crossing[axis] - 2.0 * largest * slope[axis]);
        if let Some(found) = aim([0.0; 2], start, direction) {
            start = found;
            crossing = [0, 1].map(|axis| found[axis] + 2.0 * largest * slope[axis]);
        }
    }
    let mut rays = Vec::with_capacity(pupils.len());
    for pupil in pupils {
        let aimed = aim([pupil.px * stop_radius, pupil.py * stop_radius], start, direction);
        if let Some(found) = aimed {
            start = found;
        }
        rays.push(aimed.map(|at| ray_from(at, direction)).transpose()?);
    }
    Ok(rays)
}

/// The height of the beam on the first surface, or the stop's radius if that is more.
fn paraxial_reach(paraxial: &ParaxialSystem, stop_radius: f64) -> f64 {
    let stop = paraxial
        .stop_index()
        .and_then(|stop| paraxial.marginal_ray_y().get(stop).map(|state| state.0.abs()));
    match stop {
        Some(height) if height > 1e-9 => stop_radius.max(stop_radius / height),
        _ => stop_radius,
    }
}

/// The rays after the last surface, at another wavelength if asked; `None` where one is cut off.
fn follow(system: &ResolvedSystem, rays: &[Ray], wavelength_nm: f64) -> Result<Vec<Option<Ray>>> {
    let rays: Vec<Ray> = rays.iter().map(|ray| Ray { wavelength_nm, ..*ray }).collect();
    let mut traced = Vec::new();
    trace_bundle(system, &rays, BundleOptions::default(), &mut traced)?;
    Ok(traced
        .into_iter()
        .map(|ray| ray.summary.blocked.is_none().then_some(ray.summary.exit))
        .collect())
}
