//! Getting a ray to a surface when the gap is not a straight run forward.
//!
//! In almost every gap the ray runs straight to the next surface, and the trace
//! loops do that themselves. Two kinds of gap need more, and every loop asks
//! [`approach`] for them:
//!
//! - **A gradient medium.** The ray bends all the way. It is integrated to
//!   within a micrometre of the surface, and the loop does the last step.
//! - **A virtual gap.** The next vertex is behind the ray, as when a stop is
//!   written before the lens it sits inside. The ray is followed backwards,
//!   with a negative path.
//!
//! Either way the ray that comes back starts just short of the surface, so the
//! loop's ordinary "nearest hit ahead" picks the right side of a sphere.
//!
//! # The ray in a gradient
//!
//! With `T = n·dr/ds` and the parameter `dτ = ds/n`, the ray equation is
//!
//! ```text
//! dr/dτ = T,   dT/dτ = ½·∇(n²),   d(OPL)/dτ = n²
//! ```
//!
//! (Sharma, Kumar and Ghatak, Appl. Opt. 21, 984 (1982)). It is stepped with the
//! fourth-order Runge–Kutta rule, each step taken once whole and once in two
//! halves; the difference sets the step length and is used to extrapolate.

use taffeta_core::fresnel::Index;
use taffeta_core::material::gradient::GradientProfile;
use taffeta_core::nalgebra::{Matrix3, Rotation3};
use taffeta_core::types::{Ray, Vec3};

use crate::error::Result;
use crate::system::ResolvedSystem;

/// How far short of the surface the returned ray starts, in mm.
///
/// Over the last micrometre a bending ray is straight to far below a rounding.
const MARGIN_MM: f64 = 1e-6;
/// Position error allowed in one step, in mm.
const STEP_TOLERANCE_MM: f64 = 1e-11;
/// Steps after which a ray is given up as trapped.
const MAX_STEPS: usize = 200_000;

/// A ray brought close to its next surface.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Approach {
    /// The ray, starting just short of the surface, in global coordinates.
    pub(crate) ray: Ray,
    /// Path already covered in mm; negative in a virtual gap.
    pub(crate) path_mm: f64,
    /// Optical path already covered in mm.
    pub(crate) opl_mm: f64,
    /// Index at the surface, on the incoming side.
    pub(crate) n_before: Index,
    /// Index at the surface, on the outgoing side.
    pub(crate) n_after: Index,
    /// Index a chief-ray reference length is weighted with: the medium's index
    /// at the vertex, which is one number for every ray.
    pub(crate) n_reference: f64,
    /// Rotation the field has undergone along a bent path, in global
    /// coordinates; `None` for a straight one.
    pub(crate) transport: Option<Matrix3<f64>>,
}

/// Brings `ray` to surface `index`, or `None` when it does not get there.
///
/// `n_before` and `n_after` are the indices of the two media at their
/// vertices.
///
/// # Errors
/// Propagates frame and ray construction errors.
pub(crate) fn approach(
    system: &ResolvedSystem,
    index: usize,
    ray: &Ray,
    n_before: Index,
    n_after: Index,
) -> Result<Option<Approach>> {
    let surfaces = system.surfaces();
    let target = &surfaces[index];
    let mut lead = Approach {
        ray: *ray,
        path_mm: 0.0,
        opl_mm: 0.0,
        n_before,
        n_after,
        n_reference: n_before.re,
        transport: None,
    };
    let bending = index
        .checked_sub(1)
        .and_then(|previous| Some((&surfaces[previous], surfaces[previous].medium_after.gradient()?)));
    if let Some((start, profile)) = bending {
        let Some(bent) = bend(profile, start.frame(), &target.surface, ray, n_before)? else {
            return Ok(None);
        };
        lead = bent;
        lead.n_after = n_after;
    } else if target.virtual_approach {
        let along = ray.direction.dot(&target.frame().axis());
        if along.abs() > 1e-12 {
            let to_vertex_plane = (target.vertex() - ray.origin).dot(&target.frame().axis()) / along;
            if to_vertex_plane < 0.0 {
                let step = to_vertex_plane - MARGIN_MM;
                lead.ray = Ray::new(ray.at(step), ray.direction, ray.wavelength_nm, ray.energy)?;
                lead.path_mm = step;
                lead.opl_mm = n_before.re * step;
            }
        }
    }
    // The hit itself: a miss is reported here, before the caller has moved its
    // ray, and a gradient that starts at this surface is read where the ray
    // enters it.
    let Some(hit) = target.surface.intersect(&lead.ray, 0.0)? else {
        return Ok(None);
    };
    if let Some(profile) = target.medium_after.gradient() {
        lead.n_after = local_index(profile, n_after, &hit.local.point);
    }
    Ok(Some(lead))
}

/// The index of a gradient medium at a local point.
pub(crate) fn local_index(profile: &GradientProfile, at_vertex: Index, point: &Vec3) -> Index {
    Index::new(profile.index(at_vertex.re, point), at_vertex.im)
}

/// Position, optical direction `T = n·t̂`, and the two path lengths.
#[derive(Clone, Copy)]
struct State {
    point: Vec3,
    optical: Vec3,
    path_mm: f64,
    opl_mm: f64,
}

/// One Runge–Kutta step of `dτ`; `None` where the profile has no index.
fn step(profile: &GradientProfile, n0: f64, from: &State, dt: f64) -> Option<State> {
    let field = |point: &Vec3| {
        let (n2, gradient) = profile.squared(n0, point);
        (n2 > 0.0).then_some((n2, gradient * 0.5))
    };
    let half = 0.5 * dt;
    let (n1, f1) = field(&from.point)?;
    let t1 = from.optical;
    let (n2, f2) = field(&(from.point + t1 * half))?;
    let t2 = from.optical + f1 * half;
    let (n3, f3) = field(&(from.point + t2 * half))?;
    let t3 = from.optical + f2 * half;
    let (n4, f4) = field(&(from.point + t3 * dt))?;
    let t4 = from.optical + f3 * dt;
    let sixth = dt / 6.0;
    Some(State {
        point: from.point + (t1 + (t2 + t3) * 2.0 + t4) * sixth,
        optical: from.optical + (f1 + (f2 + f3) * 2.0 + f4) * sixth,
        path_mm: from.path_mm + (n1.sqrt() + 2.0 * (n2.sqrt() + n3.sqrt()) + n4.sqrt()) * sixth,
        opl_mm: from.opl_mm + (n1 + 2.0 * (n2 + n3) + n4) * sixth,
    })
}

/// The better of a whole step and two halves, and how far the two differ.
fn doubled_step(profile: &GradientProfile, n0: f64, from: &State, dt: f64) -> Option<(State, f64)> {
    let whole = step(profile, n0, from, dt)?;
    let middle = step(profile, n0, from, 0.5 * dt)?;
    let halves = step(profile, n0, &middle, 0.5 * dt)?;
    let error = (halves.point - whole.point).norm() + dt.abs() * (halves.optical - whole.optical).norm();
    let better = |a: f64, b: f64| a + (a - b) / 15.0;
    Some((
        State {
            point: halves.point + (halves.point - whole.point) / 15.0,
            optical: halves.optical + (halves.optical - whole.optical) / 15.0,
            path_mm: better(halves.path_mm, whole.path_mm),
            opl_mm: better(halves.opl_mm, whole.opl_mm),
        },
        error,
    ))
}

/// Follows a ray through a gradient medium to just short of `target`.
pub(crate) fn bend(
    profile: &GradientProfile,
    frame: &taffeta_core::Frame,
    target: &taffeta_core::Surface,
    ray: &Ray,
    at_vertex: Index,
) -> Result<Option<Approach>> {
    let n0 = at_vertex.re;
    let point = frame.to_local_point(ray.origin);
    let direction = frame.to_local_direction(ray.direction);
    let mut state = State {
        point,
        optical: direction * profile.index(n0, &point),
        path_mm: 0.0,
        opl_mm: 0.0,
    };
    let global = |state: &State| {
        Ray::new(
            frame.to_global_point(state.point),
            frame.to_global_direction(state.optical),
            ray.wavelength_nm,
            ray.energy,
        )
    };
    let axis = target.frame.axis();
    let vertex = target.frame.origin();
    let mut transport = Matrix3::identity();
    let mut step_length = f64::INFINITY;
    // How far behind the ray a hit still counts: a landing step may overshoot
    // by a little, never by much.
    let mut slack = 0.0;
    for _ in 0..MAX_STEPS {
        if !state.optical.iter().all(|v| v.is_finite()) || state.optical.norm_squared() == 0.0 {
            return Ok(None);
        }
        let here = global(&state)?;
        let hit = target
            .intersect(&here, -slack)?
            .map(|hit| hit.global.t)
            .filter(|t| *t >= -slack);
        let n = profile.index(n0, &state.point);
        if n.is_nan() || n <= 0.0 {
            return Ok(None);
        }
        let distance = match hit {
            Some(t) if t.abs() <= MARGIN_MM => {
                let rotation = frame.rotation_matrix();
                let ray = Ray::new(here.at(-MARGIN_MM), here.direction, here.wavelength_nm, here.energy)?;
                return Ok(Some(Approach {
                    ray,
                    path_mm: state.path_mm - MARGIN_MM,
                    opl_mm: state.opl_mm - n * MARGIN_MM,
                    n_before: Index::new(n, at_vertex.im),
                    n_after: at_vertex,
                    n_reference: n0,
                    transport: Some(rotation * transport * rotation.transpose()),
                }));
            }
            Some(t) => t,
            None => {
                // Not aimed at the surface yet, but the path may still bend
                // onto it: go half way to its vertex plane and look again.
                let along = here.direction.dot(&axis);
                let to_plane = (vertex - here.origin).dot(&axis) / along;
                if !(to_plane.is_finite() && to_plane > MARGIN_MM) {
                    return Ok(None);
                }
                0.5 * to_plane
            }
        };
        let landing = distance / n;
        let tolerance = STEP_TOLERANCE_MM.max(16.0 * f64::EPSILON * state.point.norm());
        let mut dt = landing.clamp(-step_length, step_length);
        let next = loop {
            let attempt = doubled_step(profile, n0, &state, dt);
            let error = attempt.map_or(f64::INFINITY, |(_, error)| error);
            let growth = if error > 0.0 {
                (0.9 * (tolerance / error).powf(0.2)).clamp(0.2, 4.0)
            } else {
                4.0
            };
            if let Some((next, _)) = attempt.filter(|_| error <= tolerance) {
                // A step cut short by the landing says nothing about the length
                // the medium allows.
                if dt.abs() >= step_length {
                    step_length = dt.abs() * growth;
                }
                break Some(next);
            }
            dt *= growth.min(0.5);
            step_length = dt.abs();
            if dt.abs() < 1e-12 {
                break None;
            }
        };
        let Some(next) = next else {
            return Ok(None);
        };
        slack = if dt == landing {
            0.25 * distance.abs() + 10.0 * MARGIN_MM
        } else {
            0.0
        };
        // The field stays transverse without turning about the ray, so each
        // step carries it by the smallest rotation between the two directions.
        if let Some(turn) = Rotation3::rotation_between(&state.optical, &next.optical) {
            transport = turn.matrix() * transport;
        }
        state = next;
    }
    Ok(None)
}

/// The first-order transfer `[[A, B], [C, D]]` of `(y, u)` through a gradient
/// gap, for the `x` and the `y` meridian, and the index on the axis at its end.
///
/// `depth_mm` is the signed distance along the local `z`; the light runs from
/// 0 to there. The equation is `d(n·u)/ds = y·∂²n/∂y²` with `u = dy/ds`.
pub(crate) fn paraxial_transfer(profile: &GradientProfile, n0: f64, depth_mm: f64) -> ([[f64; 4]; 2], f64) {
    let length = depth_mm.abs();
    let sense = if depth_mm < 0.0 { -1.0 } else { 1.0 };
    // The strongest focusing on the way sets the step.
    let strongest = (0..=16)
        .map(|i| {
            let (n, x, y) = profile.on_axis(n0, depth_mm * f64::from(i) / 16.0);
            (x.abs().max(y.abs()) / n).sqrt()
        })
        .fold(0.0_f64, f64::max);
    let steps = ((length * strongest * 200.0).ceil().clamp(64.0, 100_000.0)) as usize;
    let h = length / steps as f64;
    let start = profile.on_axis(n0, 0.0).0;
    let end = profile.on_axis(n0, depth_mm).0;
    let meridian = |y_meridian: bool| {
        let slope = |s: f64, y: f64, p: f64| {
            let (n, xx, yy) = profile.on_axis(n0, sense * s);
            (p / n, y * if y_meridian { yy } else { xx })
        };
        let run = |mut y: f64, u: f64| {
            // `p = n·u`
            let mut p = start * u;
            for i in 0..steps {
                let s = h * i as f64;
                let (a1, b1) = slope(s, y, p);
                let (a2, b2) = slope(s + 0.5 * h, y + 0.5 * h * a1, p + 0.5 * h * b1);
                let (a3, b3) = slope(s + 0.5 * h, y + 0.5 * h * a2, p + 0.5 * h * b2);
                let (a4, b4) = slope(s + h, y + h * a3, p + h * b3);
                y += h / 6.0 * (a1 + 2.0 * (a2 + a3) + a4);
                p += h / 6.0 * (b1 + 2.0 * (b2 + b3) + b4);
            }
            (y, p / end)
        };
        let ((a, c), (b, d)) = (run(1.0, 0.0), run(0.0, 1.0));
        [a, b, c, d]
    };
    ([meridian(false), meridian(true)], end)
}
