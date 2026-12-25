//! The integrals against references that share no code with them: products of
//! sinc functions for rectangles, and high-order quadrature over triangles.

#![allow(clippy::unwrap_used)]

use super::*;

const LAMBDA_NM: f64 = 532.0;
const LAMBDA_MM: f64 = LAMBDA_NM * 1e-6;
/// Cell-sized polygons, away from the detector origin.
const CENTRE: [f64; 2] = [0.37, -0.21];
const SIDE: f64 = 0.1;

fn sinc(x: f64) -> f64 {
    if x == 0.0 { 1.0 } else { x.sin() / x }
}

/// Gauss-Legendre rule from Newton's iteration on the Legendre polynomial.
fn legendre_rule(n: u32) -> Vec<(f64, f64)> {
    (1..=n)
        .map(|i| {
            let mut x = (core::f64::consts::PI * (f64::from(i) - 0.25) / (f64::from(n) + 0.5)).cos();
            let mut slope = 1.0;
            for _ in 0..20 {
                let (mut p, mut previous) = (x, 1.0);
                for j in 2..=n {
                    let j = f64::from(j);
                    (p, previous) = (((2.0 * j - 1.0) * x * p - (j - 1.0) * previous) / j, p);
                }
                slope = f64::from(n) * (x * p - previous) / (x * x - 1.0);
                x -= p / slope;
            }
            (x, 2.0 / ((1.0 - x * x) * slope * slope))
        })
        .collect()
}

/// `∫₀¹ f` with `panels` 24-point panels.
fn quadrature(panels: u32, rule: &[(f64, f64)], mut f: impl FnMut(f64) -> Index) -> Index {
    let half = 0.5 / f64::from(panels);
    let mut sum = Index::new(0.0, 0.0);
    for panel in 0..panels {
        let middle = f64::from(2 * panel + 1) * half;
        for &(x, w) in rule {
            sum += f(middle + half * x) * (w * half);
        }
    }
    sum
}

/// Reference for any polygon: signed triangles from `origin` to each edge, the
/// inner integral exact and the outer one by quadrature.
fn by_triangles(polygon: &Poly2, origin: [f64; 2], k: [f64; 2]) -> Index {
    let rule = legendre_rule(24);
    let mut sum = Index::new(0.0, 0.0);
    for edge in edges(polygon, origin) {
        let (p, q) = (dot(k, edge.a), dot(k, edge.b));
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let panels = 1 + ((p.abs() + q.abs()) / 4.0) as u32;
        let inner = quadrature(panels, &rule, |x| {
            let rest = 1.0 - x;
            Index::from_polar(rest * sinc(0.5 * q * rest), p * x + 0.5 * q * rest)
        });
        sum += inner * cross(edge.a, edge.b);
    }
    sum
}

/// The same with a weight on the path, by quadrature in both directions.
fn weighted_by_triangles(polygon: &Poly2, origin: [f64; 2], path: &LinearPath, width_nm: f64, panels: u32) -> Index {
    damped_by_triangles(polygon, origin, path, Some(width_nm), [0.0; 2], panels)
}

/// The same with the factor `exp(−damping·s)` as well.
fn damped_by_triangles(
    polygon: &Poly2,
    origin: [f64; 2],
    path: &LinearPath,
    width_nm: Option<f64>,
    damping: [f64; 2],
    panels: u32,
) -> Index {
    let rule = legendre_rule(24);
    let mut sum = Index::new(0.0, 0.0);
    let offset = path.at(origin);
    for edge in edges(polygon, origin) {
        let (p, q) = (dot(path.gradient, edge.a), dot(path.gradient, edge.b));
        let (fall_p, fall_q) = (dot(damping, edge.a), dot(damping, edge.b));
        let inner = quadrature(panels, &rule, |x| {
            quadrature(panels, &rule, |y| {
                let s = p * x + q * (1.0 - x) * y;
                let weight = width_nm.map_or(1.0, |width| gaussian_coherence_weight(offset + s, LAMBDA_NM, width));
                let left = (-(fall_p * x + fall_q * (1.0 - x) * y)).exp();
                Index::from_polar((1.0 - x) * weight * left, TAU * s / LAMBDA_MM)
            })
        });
        sum += inner * cross(edge.a, edge.b);
    }
    sum
}

fn rotated(angle: f64, x: f64, y: f64) -> [f64; 2] {
    let (s, c) = angle.sin_cos();
    [CENTRE[0] + c * x - s * y, CENTRE[1] + s * x + c * y]
}

/// A rectangle `w × h` turned by `angle` about [`CENTRE`].
fn rectangle(angle: f64, w: f64, h: f64) -> Vec<[f64; 2]> {
    [(-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5)]
        .map(|(x, y)| rotated(angle, x * w, y * h))
        .into()
}

/// The exact integral over [`rectangle`], about its centre.
fn rectangle_integral(angle: f64, w: f64, h: f64, k: [f64; 2]) -> f64 {
    let (s, c) = angle.sin_cos();
    let (along, across) = (c * k[0] + s * k[1], c * k[1] - s * k[0]);
    w * h * sinc(0.5 * w * along) * sinc(0.5 * h * across)
}

fn wave_vector(fringes: f64, angle: f64) -> [f64; 2] {
    let k = TAU * fringes / SIDE;
    [k * angle.cos(), k * angle.sin()]
}

/// Fringes per cell from 1e-7 to 100: every decade, densely from 1e-5 to 1e-2
/// and densely again around the switch, which lies near 0.1.
fn sweep() -> Vec<f64> {
    let logarithmic = |from: f64, to: f64, n: i32| {
        (0..=n).map(move |i| 10.0_f64.powf(from + (to - from) * f64::from(i) / f64::from(n)))
    };
    logarithmic(-7.0, 2.0, 180)
        .chain(logarithmic(-5.0, -2.0, 1500))
        .chain(logarithmic(-1.7, 0.5, 1500))
        .collect()
}

#[test]
fn quadrature_constants_are_the_gauss_legendre_rule() {
    let mut rule = legendre_rule(16);
    rule.retain(|&(x, _)| x > 0.0);
    rule.sort_by(|a, b| a.0.total_cmp(&b.0));
    assert_eq!(rule.len(), 8);
    for ((x, w), (want_x, want_w)) in GAUSS_16.into_iter().zip(rule) {
        assert!((x - want_x).abs() < 1e-15 && (w - want_w).abs() < 1e-14, "{x} {w}");
    }
}

#[test]
fn rectangles_match_products_of_sinc_at_every_fringe_density() {
    // Edges along the axes and turned; gradients along x, along y, oblique, and
    // parallel and perpendicular to the turned edges.
    let turned = 0.4;
    let mut worst: Vec<(i32, f64, f64)> = Vec::new();
    for (shape_angle, w, h) in [(0.0, SIDE, SIDE), (turned, SIDE, 0.3 * SIDE)] {
        let polygon = Poly2::from_outer(rectangle(shape_angle, w, h)).unwrap();
        for direction in [
            0.0,
            0.5 * core::f64::consts::PI,
            0.7,
            turned,
            turned + 0.5 * core::f64::consts::PI,
        ] {
            for fringes in sweep() {
                let k = wave_vector(fringes, direction);
                let want = rectangle_integral(shape_angle, w, h, k);
                let error = |got: Index| (got - want).norm() / (w * h);
                #[allow(clippy::cast_possible_truncation)]
                let decade = fringes.log10().floor() as i32;
                let entry = match worst.iter_mut().find(|entry| entry.0 == decade) {
                    Some(entry) => entry,
                    None => {
                        worst.push((decade, 0.0, 0.0));
                        worst.last_mut().unwrap()
                    }
                };
                entry.1 = entry.1.max(error(linear_phase(&polygon, CENTRE, k)));
                entry.2 = entry.2.max(error(edge_sum(&polygon, CENTRE, k)));
            }
        }
    }
    worst.sort_by_key(|entry| entry.0);
    for (decade, error, edges_only) in &worst {
        println!("1e{decade} fringes per cell: error {error:.1e}, closed form alone {edges_only:.1e}");
        assert!(*error < 1e-14, "decade {decade}: {error:.3e}");
    }
    // The band the series is there for.
    assert!(worst.iter().any(|entry| entry.2 > 1e-12));
}

/// A triangle, an L, a turned square with a turned hole, and a thin sliver,
/// with a point near the middle of each.
fn shapes() -> Vec<(&'static str, Poly2, [f64; 2])> {
    let at = |points: &[(f64, f64)]| points.iter().map(|&(x, y)| rotated(0.3, x * SIDE, y * SIDE)).collect();
    vec![
        (
            "triangle",
            Poly2::from_outer(at(&[(-0.5, -0.4), (0.5, -0.3), (0.1, 0.5)])).unwrap(),
            rotated(0.3, 0.03 * SIDE, -0.07 * SIDE),
        ),
        (
            "concave",
            Poly2::from_outer(at(&[
                (-0.5, -0.5),
                (0.5, -0.5),
                (0.5, 0.0),
                (0.0, 0.0),
                (0.0, 0.5),
                (-0.5, 0.5),
            ]))
            .unwrap(),
            rotated(0.3, -0.08 * SIDE, -0.08 * SIDE),
        ),
        (
            "holed",
            Poly2::with_holes(rectangle(0.0, SIDE, SIDE), vec![rectangle(0.6, 0.5 * SIDE, 0.4 * SIDE)]).unwrap(),
            CENTRE,
        ),
        (
            "sliver",
            Poly2::from_outer(rectangle(0.8, SIDE, 1e-3 * SIDE)).unwrap(),
            CENTRE,
        ),
    ]
}

#[test]
fn general_polygons_match_independent_quadrature() {
    for (name, polygon, origin) in shapes() {
        let area = polygon.area();
        let mut worst = 0.0_f64;
        for direction in [0.0, 1.1, 2.0] {
            for fringes in sweep().into_iter().step_by(23) {
                let k = wave_vector(fringes, direction);
                let error = (linear_phase(&polygon, origin, k) - by_triangles(&polygon, origin, k)).norm() / area;
                worst = worst.max(error);
            }
        }
        println!("{name}: {worst:.1e}");
        assert!(worst < 2e-13, "{name}: {worst:.3e}");
    }
    // The holed shape also has a closed reference: one rectangle less another.
    let (_, polygon, _) = shapes().swap_remove(2);
    for fringes in sweep().into_iter().step_by(7) {
        let k = wave_vector(fringes, 0.9);
        let want = rectangle_integral(0.0, SIDE, SIDE, k) - rectangle_integral(0.6, 0.5 * SIDE, 0.4 * SIDE, k);
        let error = (linear_phase(&polygon, CENTRE, k) - want).norm() / polygon.area();
        assert!(error < 1e-14, "{fringes}: {error:.3e}");
    }
}

/// Largest error over gradients, line widths and offsets for one shape.
fn worst_partial_error(name: &str, polygon: &Poly2, origin: [f64; 2]) -> f64 {
    let mut worst = 0.0_f64;
    for direction in [0.0, 1.1] {
        for fringes in [1e-7, 1e-4, 0.03, 0.4, 3.0, 12.0] {
            for width_nm in [0.5, 20.0, 500.0] {
                for offset in [0.0, 0.3 * LAMBDA_MM, -7.25 * LAMBDA_MM] {
                    let gradient = wave_vector(fringes, direction).map(|k| k * LAMBDA_MM / TAU);
                    let path = LinearPath {
                        constant: offset - dot(gradient, origin),
                        gradient,
                    };
                    let got = path.mutual_coherence(polygon, origin, LAMBDA_NM, Some(width_nm), [0.0; 2]);
                    let carrier = Index::from_polar(1.0, TAU * offset / LAMBDA_MM);
                    let want = carrier * weighted_by_triangles(polygon, origin, &path, width_nm, 6);
                    let error = (got - want).norm() / polygon.area();
                    assert!(
                        error < 1e-12,
                        "{name}, {fringes} fringes, {width_nm} nm, offset {offset}: {error:.3e}"
                    );
                    worst = worst.max(error);
                }
            }
        }
    }
    worst
}

#[test]
fn partial_coherence_matches_independent_quadrature() {
    // Coherence lengths of 0.4 to 400 wavelengths, zero and non-zero offsets.
    std::thread::scope(|scope| {
        for (name, polygon, origin) in shapes() {
            scope.spawn(move || println!("{name}: {:.1e}", worst_partial_error(name, &polygon, origin)));
        }
    });
}

#[test]
fn damped_fields_match_independent_quadrature() {
    // From round-off up to a fall of e² across the shape, along the fringes,
    // across them and in between.
    std::thread::scope(|scope| {
        for (name, polygon, origin) in shapes() {
            scope.spawn(move || {
                let mut worst = 0.0_f64;
                for fall in [1e-12, 1e-6, 1e-3, 0.3, 2.0] {
                    for angle in [0.0, 1.1, 1.1 + 0.5 * core::f64::consts::PI, 4.0] {
                        let damping = [fall / SIDE * f64::cos(angle), fall / SIDE * f64::sin(angle)];
                        for fringes in [0.0, 1e-7, 1e-3, 0.1, 0.4, 3.0, 12.0] {
                            for width_nm in [None, Some(1e-12), Some(0.5), Some(20.0), Some(500.0)] {
                                let offset = 0.3 * LAMBDA_MM;
                                let gradient = wave_vector(fringes, 1.1).map(|k| k * LAMBDA_MM / TAU);
                                let path = LinearPath {
                                    constant: offset - dot(gradient, origin),
                                    gradient,
                                };
                                let got = path.mutual_coherence(&polygon, origin, LAMBDA_NM, width_nm, damping);
                                let carrier = Index::from_polar(1.0, TAU * offset / LAMBDA_MM);
                                let want = carrier * damped_by_triangles(&polygon, origin, &path, width_nm, damping, 6);
                                let error = (got - want).norm() / polygon.area();
                                assert!(
                                    error < 1e-12,
                                    "{name}, fall {fall} at {angle}, {fringes} fringes, {width_nm:?} nm: {error:.3e}"
                                );
                                worst = worst.max(error);
                            }
                        }
                    }
                }
                println!("{name}: {worst:.1e}");
            });
        }
    });
}

#[test]
fn partial_coherence_has_the_right_limits() {
    for (name, polygon, origin) in shapes() {
        let area = polygon.area();
        for fringes in [1e-7, 1e-3, 0.1, 5.0, 100.0] {
            let gradient = wave_vector(fringes, 0.7).map(|k| k * LAMBDA_MM / TAU);
            let path = LinearPath {
                constant: 0.4 - dot(gradient, origin),
                gradient,
            };
            let at = |width| path.mutual_coherence(&polygon, origin, LAMBDA_NM, width, [0.0; 2]);
            let coherent = at(None);
            // A line so narrow that the weight is constant takes the closed form;
            // the next one is still integrated numerically.
            for width in [1e-12, 1e-8] {
                let error = (at(Some(width)) - coherent).norm() / area;
                assert!(error < 2e-13, "{name}, {fringes}, {width} nm: {error:.3e}");
            }
            // The path difference stays near 0.4 mm, 0.05 mm at most from it.
            let wide = at(Some(100.0)).norm() / area;
            assert!(wide == 0.0, "{name}, {fringes}: {wide:.3e}");
            assert!(at(Some(f64::MAX)).norm() == 0.0);
        }
    }
}
