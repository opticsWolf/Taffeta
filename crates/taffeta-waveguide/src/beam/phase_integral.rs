//! Integrals of a linear phase over a polygon.
//!
//! The optical path difference of two plane waves is linear across the detector,
//! `ΔL(r) = L₀ + g·r`. Their mutual coherence, integrated over an overlap
//! polygon, is then a function of the polygon's edges alone:
//!
//! - [`linear_phase`] gives `∫ exp(i k·r) dA` in closed form;
//! - [`gaussian_phase`] gives `∫ exp(-ΔL²/2L_c²) exp(i k·r) dA` by quadrature
//!   along the gradient.
//!
//! Behind media that absorb, both beams can fall off across the polygon. The
//! integrand then has a further factor `exp(-d·r)`, which makes the wave vector
//! of the first form complex and the chords of the second one weighted.
//!
//! Both take the polygon relative to a local origin, and leave the constant
//! phase of `L₀` to the caller. Polygons may be concave and may have holes.

use core::f64::consts::TAU;

use taffeta_core::fresnel::Index;

use crate::beam::coherence::{gaussian_coherence_length_mm, gaussian_coherence_weight};
use crate::beam::poly::Poly2;

/// Half-width, in coherence lengths, of the path window that
/// [`gaussian_phase`] integrates. Outside it the weight is below
/// `exp(-9²/2) < 2.6e-18`, so at most `2.6e-18` of the polygon area is lost.
const WINDOW: f64 = 9.0;

/// Longest quadrature panel, in fringes and in coherence lengths. On the
/// Bernstein ellipse `ρ = 7` this bounds the 16-point rule's error by `2e-18` of
/// the panel, so round-off dominates.
const PANEL: f64 = 1.5;

/// Positive nodes and weights of the 16-point Gauss–Legendre rule on `[-1, 1]`.
const GAUSS_16: [(f64, f64); 8] = [
    (0.095_012_509_837_637_44, 0.189_450_610_455_068_5),
    (0.281_603_550_779_258_9, 0.182_603_415_044_923_58),
    (0.458_016_777_657_227_37, 0.169_156_519_395_002_54),
    (0.617_876_244_402_643_7, 0.149_595_988_816_576_74),
    (0.755_404_408_355_003, 0.124_628_971_255_533_88),
    (0.865_631_202_387_831_8, 0.095_158_511_682_492_78),
    (0.944_575_023_073_232_6, 0.062_253_523_938_647_894),
    (0.989_400_934_991_649_9, 0.027_152_459_411_754_096),
];

/// The path difference of two beams, `constant + gradient · position`, in mm.
#[derive(Debug, Clone, Copy)]
pub(crate) struct LinearPath {
    /// Value at the detector's local origin.
    pub(crate) constant: f64,
    pub(crate) gradient: [f64; 2],
}

impl LinearPath {
    /// The path difference at `position`.
    fn at(&self, position: [f64; 2]) -> f64 {
        self.constant + self.gradient[0] * position[0] + self.gradient[1] * position[1]
    }

    /// Carrier phase at `position` in radians.
    ///
    /// Every large part is reduced modulo the wavelength first, and the
    /// products' rounding errors are kept. Cells that share a pair of beams thus
    /// see one consistent phase, however far they are from the origin.
    fn carrier_phase(&self, position: [f64; 2], lambda_mm: f64) -> f64 {
        let mut path = self.constant % lambda_mm;
        for (slope, x) in self.gradient.into_iter().zip(position) {
            let product = slope * x;
            path += product % lambda_mm + slope.mul_add(x, -product);
        }
        TAU * (path % lambda_mm) / lambda_mm
    }

    /// `∫ μ(ΔL) exp(i 2π ΔL/λ) dA` over `polygon`, for a line of Gaussian FWHM
    /// `spectral_width_nm`, or `μ = 1` for `None`.
    ///
    /// `origin` should lie in the polygon's middle; its centroid is best.
    pub(crate) fn mutual_coherence(
        &self,
        polygon: &Poly2,
        origin: [f64; 2],
        wavelength_nm: f64,
        spectral_width_nm: Option<f64>,
        damping: [f64; 2],
    ) -> Index {
        let lambda_mm = wavelength_nm * 1e-6;
        let k = self.gradient.map(|slope| TAU * slope / lambda_mm);
        let carrier = Index::from_polar(1.0, self.carrier_phase(origin, lambda_mm));
        let Some(width) = spectral_width_nm else {
            return carrier * damped_phase(polygon, origin, k, damping);
        };
        let offset = self.at(origin);
        // Largest path variation from the origin.
        let reach = contours(polygon)
            .flatten()
            .map(|p| (self.gradient[0] * (p[0] - origin[0]) + self.gradient[1] * (p[1] - origin[1])).abs())
            .fold(0.0, f64::max);
        let length = gaussian_coherence_length_mm(wavelength_nm, width);
        // The exponent's change across the polygon. Below round-off the weight
        // is a constant; that includes parallel beams.
        if reach == 0.0 || (offset.abs() + 0.5 * reach) * reach <= f64::EPSILON * length * length {
            let weight = gaussian_coherence_weight(offset, wavelength_nm, width);
            return carrier * weight * damped_phase(polygon, origin, k, damping);
        }
        let weight = |path: f64| gaussian_coherence_weight(path, wavelength_nm, width);
        carrier
            * gaussian_phase(
                polygon,
                origin,
                self.gradient,
                offset,
                lambda_mm,
                length,
                damping,
                weight,
            )
    }
}

/// `∫ exp(i k·(r − origin)) dA` over `polygon`.
///
/// Two exact forms are used. The divergence theorem gives a sum over edges,
/// [`edge_sum`], whose terms grow like `1/|k|` while the result does not, so it
/// loses digits when the phase varies little. The power series [`edge_series`]
/// has no such loss but its terms grow like `exp(κ)`, with `κ` the largest phase
/// from the origin. Each form's round-off is estimated from the size of its
/// terms, and the smaller estimate decides.
fn linear_phase(polygon: &Poly2, origin: [f64; 2], k: [f64; 2]) -> Index {
    let mut kappa = 0.0_f64;
    let mut fan = 0.0;
    let mut flux = 0.0;
    for edge in edges(polygon, origin) {
        kappa = kappa.max(dot(k, edge.a).abs());
        fan += 0.5 * cross(edge.a, edge.b).abs();
        flux += cross(k, edge.delta).abs();
    }
    let series_error = fan * kappa.exp();
    let closed_error = flux / dot(k, k);
    // Written so that k = 0, where the second estimate is not a number, takes
    // the series.
    if series_error > closed_error {
        edge_sum(polygon, origin, k)
    } else {
        edge_series(polygon, origin, k, kappa)
    }
}

/// `∫ exp((i k − damping)·(r − origin)) dA` over `polygon`: [`linear_phase`] with
/// the complex wave vector `k + i·damping`, by the same two forms.
fn damped_phase(polygon: &Poly2, origin: [f64; 2], k: [f64; 2], damping: [f64; 2]) -> Index {
    if damping == [0.0; 2] {
        return linear_phase(polygon, origin, k);
    }
    let q = [Index::new(k[0], damping[0]), Index::new(k[1], damping[1])];
    let phase = |r: [f64; 2]| q[0] * r[0] + q[1] * r[1];
    let turn = |r: [f64; 2]| q[0] * r[1] - q[1] * r[0];
    let square = q[0] * q[0] + q[1] * q[1];
    let (mut kappa, mut fan, mut flux, mut brightest) = (0.0_f64, 0.0, 0.0, 0.0_f64);
    for edge in edges(polygon, origin) {
        kappa = kappa.max(phase(edge.a).norm());
        fan += 0.5 * cross(edge.a, edge.b).abs();
        flux += turn(edge.delta).norm();
        brightest = brightest.max(-dot(damping, edge.a));
    }
    let i = Index::new(0.0, 1.0);
    if fan * kappa.exp() > flux * brightest.exp() / square.norm() {
        let mut sum = Index::new(0.0, 0.0);
        for edge in edges(polygon, origin) {
            let half = phase(edge.delta) * 0.5;
            let sinc = if half.norm() < 1e-4 {
                Index::new(1.0, 0.0) - half * half / 6.0
            } else {
                half.sin() / half
            };
            sum += (i * (phase(edge.a) + phase(edge.b)) * 0.5).exp() * turn(edge.delta) * sinc;
        }
        return -i * sum / square;
    }
    let mut terms = 1_u32;
    let mut size = 1.0;
    while size > 0.01 * f64::EPSILON {
        size *= kappa / f64::from(terms);
        terms += 1;
    }
    let mut total = Index::new(0.0, 0.0);
    for edge in edges(polygon, origin) {
        let (a, b) = (i * phase(edge.a), i * phase(edge.b));
        let (mut homogeneous, mut power) = (Index::new(1.0, 0.0), Index::new(1.0, 0.0));
        let (mut factorial, mut sum) = (0.5, Index::new(0.0, 0.0));
        for n in 0..terms {
            sum += homogeneous * factorial;
            power *= b;
            homogeneous = a * homogeneous + power;
            factorial /= f64::from(n + 3);
        }
        total += sum * cross(edge.a, edge.b);
    }
    total
}

/// `-i/|k|² Σ (k × Δ) exp(i k·m) sinc(k·Δ/2)` over the edges `Δ` with midpoints
/// `m`: the flux of `-i k/|k|² exp(i k·r)` through the boundary.
fn edge_sum(polygon: &Poly2, origin: [f64; 2], k: [f64; 2]) -> Index {
    let mut sum = Index::new(0.0, 0.0);
    for edge in edges(polygon, origin) {
        let (from, to) = (dot(k, edge.a), dot(k, edge.b));
        let half = 0.5 * dot(k, edge.delta);
        let sinc = if half == 0.0 { 1.0 } else { half.sin() / half };
        sum += Index::from_polar(1.0, 0.5 * (from + to)) * (cross(k, edge.delta) * sinc);
    }
    let scale = 1.0 / dot(k, k);
    Index::new(sum.im * scale, -sum.re * scale)
}

/// The power series of the same integral, summed over the triangles between the
/// origin and each edge.
///
/// A triangle with phases `0, a, b` at its corners contributes
/// `(r_a × r_b) Σ iⁿ hₙ(a, b) / (n + 2)!`, with `hₙ` the sum of all monomials
/// `aʲ bⁿ⁻ʲ`.
fn edge_series(polygon: &Poly2, origin: [f64; 2], k: [f64; 2], kappa: f64) -> Index {
    // |hₙ|/(n+2)! ≤ κⁿ/(2 n!), so the terms left out are below round-off.
    let mut terms = 1_u32;
    let mut size = 1.0;
    while size > 0.01 * f64::EPSILON {
        size *= kappa / f64::from(terms);
        terms += 1;
    }
    let mut parts = [0.0_f64; 4];
    for edge in edges(polygon, origin) {
        let (a, b) = (dot(k, edge.a), dot(k, edge.b));
        let mut homogeneous = 1.0;
        let mut power = 1.0;
        let mut factorial = 0.5;
        let mut sums = [0.0_f64; 4];
        for n in 0..terms {
            sums[(n % 4) as usize] += homogeneous * factorial;
            power *= b;
            homogeneous = a * homogeneous + power;
            factorial /= f64::from(n + 3);
        }
        let area = cross(edge.a, edge.b);
        for (part, sum) in parts.iter_mut().zip(sums) {
            *part += area * sum;
        }
    }
    // Powers of i: 1, i, -1, -i.
    Index::new(parts[0] - parts[2], parts[1] - parts[3])
}

/// `∫ weight(offset + g·s) exp(i 2π g·s/λ) dA` over `polygon`, `s = r − origin`,
/// for a Gaussian `weight` of coherence length `length`, times
/// `exp(−damping·s)`.
///
/// Lines of equal path cross the polygon along chords. The chord length is
/// linear between neighbouring vertices along the gradient, so each such piece
/// is a smooth integral in one dimension.
#[allow(clippy::too_many_arguments)]
fn gaussian_phase(
    polygon: &Poly2,
    origin: [f64; 2],
    gradient: [f64; 2],
    offset: f64,
    lambda_mm: f64,
    length: f64,
    damping: [f64; 2],
    weight: impl Fn(f64) -> f64,
) -> Index {
    let slope = gradient[0].hypot(gradient[1]);
    let along = gradient.map(|g| g / slope);
    let across = [-along[1], along[0]];
    let wave_number = TAU * slope / lambda_mm;
    let damped = damping != [0.0; 2];
    let (fall_along, fall_across) = (dot(along, damping), dot(across, damping));
    // The stretch where the weight matters.
    let window = [(-offset - WINDOW * length) / slope, (-offset + WINDOW * length) / slope];

    // Edges as (s, t) pairs with s increasing, signed by their direction. The
    // chord at s is the sum of the signed t of all edges crossing it.
    let mut sides: Vec<([f64; 2], [f64; 2], f64)> = Vec::new();
    let mut stops: Vec<f64> = Vec::new();
    for edge in edges(polygon, origin) {
        let a = [dot(along, edge.a), dot(across, edge.a)];
        let b = [dot(along, edge.b), dot(across, edge.b)];
        stops.push(a[0]);
        if a[0] < b[0] {
            sides.push((a, b, -1.0));
        } else if b[0] < a[0] {
            sides.push((b, a, 1.0));
        }
    }
    stops.sort_by(f64::total_cmp);
    stops.dedup();
    sides.sort_by(|p, q| p.0[0].total_cmp(&q.0[0]));

    let mut total = Index::new(0.0, 0.0);
    let mut active: Vec<([f64; 2], [f64; 2], f64)> = Vec::new();
    let mut waiting = sides.into_iter().peekable();
    for pair in stops.windows(2) {
        let (start, end) = (pair[0], pair[1]);
        active.retain(|(_, b, _)| b[0] > start);
        while let Some(side) = waiting.next_if(|(a, _, _)| a[0] <= start) {
            active.push(side);
        }
        let from = start.max(window[0]);
        let to = end.min(window[1]);
        if to <= from {
            continue;
        }
        let chord = |s: f64| -> f64 {
            active
                .iter()
                .map(|(a, b, sign)| sign * (a[1] + (b[1] - a[1]) * ((s - a[0]) / (b[0] - a[0]))))
                .sum()
        };
        // The same chord, weighted with the damping: ∫ exp(−fall·t) dt up to
        // each side in place of t.
        let damped_chord = |s: f64| -> f64 {
            let sum: f64 = active
                .iter()
                .map(|(a, b, sign)| {
                    let t = a[1] + (b[1] - a[1]) * ((s - a[0]) / (b[0] - a[0]));
                    let x = -fall_across * t;
                    sign * if x == 0.0 { t } else { t * x.exp_m1() / x }
                })
                .sum();
            sum * (-fall_along * s).exp()
        };
        let (chord_start, chord_end) = (chord(start), chord(end));
        let path = (to - from) * slope;
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let panels = (path / (PANEL * lambda_mm.min(length))).ceil().max(1.0) as usize;
        #[allow(clippy::cast_precision_loss)]
        let half = 0.5 * (to - from) / panels as f64;
        for panel in 0..panels {
            #[allow(clippy::cast_precision_loss)]
            let middle = from + (2 * panel + 1) as f64 * half;
            let mut sum = Index::new(0.0, 0.0);
            for (node, node_weight) in GAUSS_16 {
                for s in [middle - half * node, middle + half * node] {
                    let share = (s - start) / (end - start);
                    let height = if damped {
                        damped_chord(s)
                    } else {
                        chord_start + (chord_end - chord_start) * share
                    };
                    sum += Index::from_polar(node_weight * height * weight(offset + slope * s), wave_number * s);
                }
            }
            total += sum * half;
        }
    }
    total
}

/// A directed polygon edge relative to a local origin.
struct Edge {
    a: [f64; 2],
    b: [f64; 2],
    /// `b − a`, from the original coordinates.
    delta: [f64; 2],
}

/// All edges, the material on their left: outer ring CCW, holes CW.
fn edges(polygon: &Poly2, origin: [f64; 2]) -> impl Iterator<Item = Edge> {
    contours(polygon).flat_map(move |contour| {
        let previous = contour.iter().cycle().skip(contour.len().saturating_sub(1));
        contour.iter().zip(previous).map(move |(b, a)| Edge {
            a: [a[0] - origin[0], a[1] - origin[1]],
            b: [b[0] - origin[0], b[1] - origin[1]],
            delta: [b[0] - a[0], b[1] - a[1]],
        })
    })
}

/// The outer ring, then the holes.
fn contours(polygon: &Poly2) -> impl Iterator<Item = &Vec<[f64; 2]>> {
    core::iter::once(&polygon.outer).chain(&polygon.holes)
}

fn dot(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn cross(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

#[cfg(test)]
mod tests;
