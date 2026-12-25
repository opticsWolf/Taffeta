//! Lenses calculated from their glasses: first-order conditions solved exactly, the free shapes
//! searched for the smallest blur.

use std::sync::Arc;

use taffeta_core::geometry::{Biconic, Conic};
use taffeta_core::interaction::Refractive;
use taffeta_core::material::{Material, Vacuum};
use taffeta_core::nalgebra::{DMatrix, DVector};
use taffeta_core::{Aperture, Geometry, Surface};
use taffeta_seq::{SeqSurface, SequentialSystem};

use crate::error::Result;

/// A row of refracting surfaces, all spherical or all cylindrical.
#[derive(Debug, Clone, Default)]
pub(super) struct Stack {
    /// Curvature of each surface, in 1/mm.
    pub curvatures: Vec<f64>,
    /// Distance from each surface to the next, in mm.
    pub gaps_mm: Vec<f64>,
    /// What follows each surface.
    pub media: Vec<Arc<dyn Material>>,
    /// Clear semi-diameter of each surface, in mm.
    pub semi_mm: Vec<f64>,
}

impl Stack {
    pub fn push(&mut self, curvature: f64, gap_mm: f64, medium: &Arc<dyn Material>, semi_mm: f64) {
        self.curvatures.push(curvature);
        self.gaps_mm.push(gap_mm);
        self.media.push(Arc::clone(medium));
        self.semi_mm.push(semi_mm);
    }

    /// The ray matrix `[a, b, c, d]` from the first to the last vertex, in air on both sides.
    pub fn matrix(&self, wavelength_nm: f64) -> [f64; 4] {
        let run = |mut y: f64, mut u: f64| {
            let mut before = 1.0;
            let count = self.curvatures.len();
            for (index, curvature) in self.curvatures.iter().enumerate() {
                let after = self.media[index].n(wavelength_nm);
                u = (before * u - y * curvature * (after - before)) / after;
                before = after;
                if index + 1 < count {
                    y += self.gaps_mm[index] * u;
                }
            }
            (y, u)
        };
        let ((a, c), (b, d)) = (run(1.0, 0.0), run(0.0, 1.0));
        [a, b, c, d]
    }

    /// Focal power in 1/mm, and distance from the last vertex to the focus in mm.
    pub fn power_and_focus(&self, wavelength_nm: f64) -> (f64, f64) {
        let [a, _, c, _] = self.matrix(wavelength_nm);
        (-c, -a / c)
    }

    /// The same surfaces met from the other side.
    pub fn reversed(&self) -> Self {
        let count = self.curvatures.len();
        let air: Arc<dyn Material> = Arc::new(Vacuum);
        let mut turned = Self::default();
        for index in (0..count).rev() {
            let (gap, medium) = if index == 0 {
                (0.0, &air)
            } else {
                (self.gaps_mm[index - 1], &self.media[index - 1])
            };
            turned.push(-self.curvatures[index], gap, medium, self.semi_mm[index]);
        }
        turned
    }

    /// The stack as a system without a stop. `cylinder` bends the horizontal meridian only.
    pub fn system(&self, cylinder: bool) -> Result<SequentialSystem> {
        let mut system = SequentialSystem::vacuum();
        for index in 0..self.curvatures.len() {
            let curvature = self.curvatures[index];
            let geometry: Arc<dyn Geometry> = if curvature.abs() < 1e-12 {
                Arc::new(Conic::plane())
            } else if cylinder {
                Arc::new(Biconic::from_radii(1.0 / curvature, 0.0, f64::INFINITY, 0.0)?)
            } else {
                Arc::new(Conic::from_radius(1.0 / curvature, 0.0)?)
            };
            let surface = Surface::new(geometry, Arc::new(Refractive::default()))
                .with_aperture(Aperture::circular(self.semi_mm[index]));
            system.push(SeqSurface::new(
                surface,
                Arc::clone(&self.media[index]),
                self.gaps_mm[index],
            ));
        }
        Ok(system)
    }
}

/// Depth of a spherical surface at a height; `None` where it is steeper than a lens can be polished.
pub(super) fn sag(curvature: f64, height_mm: f64) -> Option<f64> {
    let slope = curvature * height_mm;
    (slope.abs() < 0.9).then(|| curvature * height_mm * height_mm / (1.0 + (1.0 - slope * slope).sqrt()))
}

/// Centre thickness of an element that leaves a sound edge and is not too thin in the middle.
pub(super) fn thickness(front: f64, back: f64, semi_mm: f64) -> Option<f64> {
    const LEAST_EDGE: f64 = 0.08;
    const LEAST_CENTRE: f64 = 0.16;
    let bulge = sag(front, semi_mm)? - sag(back, semi_mm)?;
    Some((LEAST_CENTRE * semi_mm).max(LEAST_EDGE * semi_mm + bulge))
}

/// Finds a zero of `residual` with damped Newton steps. The unknowns must be of order one.
pub(super) fn newton(start: Vec<f64>, residual: impl Fn(&[f64]) -> Option<Vec<f64>>) -> Option<Vec<f64>> {
    const DONE: f64 = 1e-10;
    let size = |r: &[f64]| r.iter().map(|v| v * v).sum::<f64>().sqrt();
    let mut at = start;
    let mut here = residual(&at)?;
    for _ in 0..40 {
        if size(&here) < DONE {
            return Some(at);
        }
        let count = at.len();
        let mut jacobian = DMatrix::zeros(here.len(), count);
        for column in 0..count {
            let step = 1e-6 * at[column].abs().max(1.0);
            let mut moved = at.clone();
            moved[column] += step;
            let there = residual(&moved)?;
            for row in 0..here.len() {
                jacobian[(row, column)] = (there[row] - here[row]) / step;
            }
        }
        let change = jacobian.lu().solve(&DVector::from_column_slice(&here))?;
        let mut fraction = 1.0;
        loop {
            let next: Vec<f64> = at.iter().zip(change.iter()).map(|(x, d)| x - fraction * d).collect();
            if let Some(there) = residual(&next)
                && size(&there) < size(&here)
            {
                at = next;
                here = there;
                break;
            }
            fraction *= 0.5;
            if fraction < 1e-4 {
                // As good as rounding allows, or stuck.
                return (size(&here) < 1e-7).then_some(at);
            }
        }
    }
    (size(&here) < 1e-7).then_some(at)
}

/// The simplex search of Nelder and Mead: the lowest `cost` reached from `start`, and where.
///
/// `cost` may return infinity for a point that cannot be built.
pub(super) fn minimise(start: &[f64], step: f64, rounds: usize, cost: impl Fn(&[f64]) -> f64) -> (Vec<f64>, f64) {
    let rate = |at: Vec<f64>| {
        let value = cost(&at);
        (at, if value.is_nan() { f64::INFINITY } else { value })
    };
    let count = start.len();
    let mut simplex = vec![rate(start.to_vec())];
    for index in 0..count {
        let mut corner = start.to_vec();
        corner[index] += step;
        simplex.push(rate(corner));
    }
    for _ in 0..rounds {
        simplex.sort_by(|a, b| a.1.total_cmp(&b.1));
        let (best, worst) = (simplex[0].1, simplex[count].1);
        if best.is_finite() && (worst - best).abs() <= 1e-4 * best.abs() {
            break;
        }
        let centre: Vec<f64> = (0..count)
            .map(|axis| simplex[..count].iter().map(|(at, _)| at[axis]).sum::<f64>() / count as f64)
            .collect();
        let along = |factor: f64| {
            let last = &simplex[count].0;
            (0..count)
                .map(|axis| centre[axis] + factor * (centre[axis] - last[axis]))
                .collect::<Vec<f64>>()
        };
        let mirrored = rate(along(1.0));
        let replacement = if mirrored.1 < best {
            let farther = rate(along(2.0));
            if farther.1 < mirrored.1 { farther } else { mirrored }
        } else if mirrored.1 < simplex[count - 1].1 {
            mirrored
        } else {
            let nearer = rate(along(if mirrored.1 < worst { 0.5 } else { -0.5 }));
            if nearer.1 < worst.min(mirrored.1) {
                nearer
            } else {
                let anchor = simplex[0].0.clone();
                for corner in &mut simplex[1..] {
                    let shrunk = corner.0.iter().zip(&anchor).map(|(x, a)| a + 0.5 * (x - a)).collect();
                    *corner = rate(shrunk);
                }
                continue;
            }
        };
        simplex[count] = replacement;
    }
    simplex.sort_by(|a, b| a.1.total_cmp(&b.1));
    simplex.swap_remove(0)
}
