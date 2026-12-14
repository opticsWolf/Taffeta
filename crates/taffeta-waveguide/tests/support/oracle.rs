//! An independent ray walk over a prism's closed-form planes.
//!
//! This is the oracle the prism fixtures compare the tracer against, and it
//! shares nothing with the engine: the planes come from the closed forms the
//! documentation states, the refraction is vector Snell's law written out here,
//! and a mirror is a Householder reflection. It walks the solid by asking which
//! plane the ray meets first *while still inside every other half-space*, which
//! is the definition of a convex solid's boundary, so it never needs a polygon
//! or a face ordering.
//!
//! The walk follows the **primary** branch of each hit: refracting where Snell's
//! law has a real solution, reflecting where it does not (total internal
//! reflection), and reflecting at a mirror. Ghosts are the tracer's business; the
//! oracle answers "where does the beam go".

#![allow(dead_code)]

use taffeta_core::Vec3;

/// What one face does to the light that reaches it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Optic {
    /// A refractive interface between `n_inside` and `n_outside`, where
    /// `n_inside` is the solid's own index on the inward side.
    Refractive {
        /// The solid's index.
        n_inside: f64,
        /// The surrounding index.
        n_outside: f64,
    },
    /// An ideal reflector: `R = 1` at every angle.
    Mirror,
    /// A face that ends the walk: an absorbing end, or a detector.
    Stop,
}

/// One face of a convex solid: the plane `normal · x = offset`, with the solid
/// on the inward side.
#[derive(Debug, Clone, Copy)]
pub struct Face {
    /// Unit outward normal.
    pub normal: Vec3,
    /// Plane offset along the normal, mm.
    pub offset: f64,
    /// What the face does.
    pub optic: Optic,
}

impl Face {
    /// A face on the plane through `point` with outward `normal`.
    #[must_use]
    pub fn through(point: Vec3, normal: Vec3, optic: Optic) -> Self {
        let normal = normal.normalize();
        Self {
            normal,
            offset: normal.dot(&point),
            optic,
        }
    }

    /// Whether `point` is inside this half-space, to round-off.
    #[must_use]
    pub fn holds(&self, point: &Vec3) -> bool {
        self.normal.dot(point) <= self.offset + 1e-9
    }
}

/// Where the walk went: the faces it met, in order, and the ray at each.
#[derive(Debug, Clone, Default)]
pub struct Walk {
    /// The faces met, in order.
    pub faces: Vec<usize>,
    /// The hit point on each.
    pub points: Vec<Vec3>,
    /// The direction leaving each.
    pub directions: Vec<Vec3>,
    /// The point where the walk ended, outside the solid.
    pub exit_point: Vec3,
    /// The direction the walk ended in.
    pub exit_direction: Vec3,
}

impl Walk {
    /// The incidence angle at step `index`, radians from the face's normal.
    #[must_use]
    pub fn incidence(&self, faces: &[Face], index: usize) -> Option<f64> {
        let face = faces.get(*self.faces.get(index)?)?;
        // The normal oriented against the incoming ray.
        let incoming = if index == 0 {
            *self.directions.first()?
        } else {
            *self.directions.get(index - 1)?
        };
        Some((-incoming.dot(&face.normal)).clamp(-1.0, 1.0).acos())
    }
}

/// Vector Snell's law.
///
/// `normal` is the unit normal oriented **against** the incoming ray, so
/// `direction · normal < 0`; `n_from` is the index the ray comes from and `n_to`
/// the one it goes into. `None` where the law has no real solution, i.e. where
/// the interface reflects by total internal reflection.
#[must_use]
pub fn refract(direction: Vec3, normal: Vec3, n_from: f64, n_to: f64) -> Option<Vec3> {
    let cos_from = -direction.dot(&normal);
    let eta = n_from / n_to;
    let sin_squared_to = eta * eta * (1.0 - cos_from * cos_from);
    if sin_squared_to > 1.0 {
        return None;
    }
    let out = direction * eta + normal * (eta * cos_from - (1.0 - sin_squared_to).sqrt());
    Some(out.normalize())
}

/// The Householder reflection of `direction` in the plane with unit `normal`.
#[must_use]
pub fn reflect(direction: Vec3, normal: Vec3) -> Vec3 {
    (direction - normal * (2.0 * direction.dot(&normal))).normalize()
}

/// Walks the ray from `origin` along `direction` through the solid the faces
/// enclose, and reports where it went.
///
/// The ray may start outside the solid (an entrance ray) or inside it; the
/// planes decide which, from the side of each face the ray arrives on.
#[must_use]
pub fn walk(faces: &[Face], origin: Vec3, direction: Vec3) -> Walk {
    let mut walk = Walk {
        exit_point: origin,
        exit_direction: direction,
        ..Walk::default()
    };
    let mut point = origin;
    let mut direction = direction.normalize();
    // A solid's faces are a handful; the cap only guards against a ray that runs
    // along a face and is reflected forever.
    for _ in 0..64 {
        let mut best: Option<(f64, usize)> = None;
        for (index, face) in faces.iter().enumerate() {
            let denominator = direction.dot(&face.normal);
            if denominator.abs() < 1e-12 {
                continue;
            }
            let distance = (face.offset - face.normal.dot(&point)) / denominator;
            if distance <= 1e-9 {
                continue;
            }
            // The hit is on the boundary only if it is inside every other
            // half-space as well, which is exactly what makes a convex solid's
            // faces the intersections of its half-spaces.
            let hit = point + direction * distance;
            if !faces
                .iter()
                .enumerate()
                .all(|(other, space)| other == index || space.holds(&hit))
            {
                continue;
            }
            let closer = best.is_none_or(|(closest, _)| distance < closest);
            if closer {
                best = Some((distance, index));
            }
        }
        let Some((distance, index)) = best else {
            break;
        };
        let hit = point + direction * distance;
        let face = faces[index];
        let leaving = direction.dot(&face.normal) > 0.0;
        walk.faces.push(index);
        walk.points.push(hit);
        let outgoing = match face.optic {
            Optic::Stop => {
                walk.directions.push(direction);
                walk.exit_point = hit;
                walk.exit_direction = direction;
                return walk;
            }
            Optic::Mirror => reflect(direction, face.normal),
            Optic::Refractive { n_inside, n_outside } => {
                // The normal oriented against the incoming ray, and the media in
                // the order the ray meets them.
                let oriented = if leaving { -face.normal } else { face.normal };
                let (from, to) = if leaving {
                    (n_inside, n_outside)
                } else {
                    (n_outside, n_inside)
                };
                match refract(direction, oriented, from, to) {
                    Some(refracted) if leaving => {
                        walk.directions.push(refracted);
                        walk.exit_point = hit;
                        walk.exit_direction = refracted;
                        return walk;
                    }
                    Some(refracted) => refracted,
                    None => reflect(direction, oriented),
                }
            }
        };
        walk.directions.push(outgoing);
        point = hit;
        direction = outgoing;
    }
    walk.exit_point = point;
    walk.exit_direction = direction;
    walk
}

/// A small deterministic sequence of numbers in `[0, 1)`, so a fixture's
/// "random" directions are the same on every run and on every machine.
#[derive(Debug, Clone)]
pub struct Draws {
    /// The LCG's state.
    state: u64,
}

impl Draws {
    /// A sequence starting from `seed`.
    #[must_use]
    pub fn new(seed: u64) -> Self {
        Self {
            state: seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407),
        }
    }

    /// The next number in `[0, 1)`.
    pub fn next(&mut self) -> f64 {
        self.state = self
            .state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.state >> 11) as f64) / ((1u64 << 53) as f64)
    }

    /// The next number in `[-1, 1)`.
    pub fn signed(&mut self) -> f64 {
        2.0 * self.next() - 1.0
    }
}
