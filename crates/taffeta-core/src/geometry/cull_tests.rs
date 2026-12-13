//! The miss cull against the unculled solver, ray for ray: zero false
//! negatives.
//!
//! [`Geometry::intersect`] rejects a ray before the Newton solver when the
//! shape's sag slab proves the ray cannot reach it. That is only sound if the
//! answer is *identical* — the same hit, bit for bit, or the same `None` — so
//! these tests turn the test off for their own thread ([`bounds::set_enabled`])
//! and compare the two answers on the same ray. The rays are random (aimed at
//! the surface from every side, at every distance, with the jitter that makes a
//! graze) plus a dense near-edge grid and the corner cases: parallel to the
//! axis, tangent to the aperture, launched inside, launched behind.
//!
//! `#[ignore]`d costs: `the_cost_of_a_miss_and_of_the_cull` prices a Newton miss
//! against a hit and a culled miss against both. Run it in release:
//! `cargo test --release -p taffeta-core --lib cull -- --ignored --nocapture --test-threads=1`.

#![allow(clippy::expect_used)]

use std::hint::black_box;

use super::test_support::Rng;
use super::*;
use crate::aperture::Aperture;
use crate::types::{Hit, Ray, Vec3};

/// A fallible test outcome that can also carry a value.
type Attempt<T> = core::result::Result<T, Box<dyn std::error::Error>>;

/// One shape per domain situation the cull has to get right.
#[rustfmt::skip]
fn shapes() -> Attempt<Vec<(&'static str, Box<dyn Geometry>)>> {
    Ok(vec![
        // A bounded sheet: `r <= 1/(|c|√(1+k))`.
        ("asphere_sphere", Box::new(Asphere::from_radius(50.0, 0.0, vec![1e-5, -2e-8])?)),
        ("asphere_oblate", Box::new(Asphere::from_radius(-60.0, 0.6, vec![3e-6])?)),
        ("asphere_odd", Box::new(Asphere::from_radius(40.0, -0.5, vec![2e-6])?.with_odd_terms(vec![4e-6, -1e-9])?)),
        // A sheet unbounded in `r`, and therefore no slab: the solver must run.
        ("asphere_parabola", Box::new(Asphere::from_radius(90.0, -1.0, vec![1e-6])?)),
        ("asphere_hyperbola", Box::new(Asphere::from_radius(70.0, -2.5, vec![])?)),
        // A flat base: a plane plus a departure (no slab), or a bare plane (a
        // slab of one value over the whole plane).
        ("asphere_plane", Box::new(Asphere::from_radius(f64::INFINITY, 0.0, vec![])?)),
        ("xy_polynomial", Box::new(XyPolynomial::from_radius(
            80.0,
            -0.3,
            vec![XyTerm::new(2, 0, 1e-4), XyTerm::new(0, 2, -2e-5), XyTerm::new(2, 2, -3e-8)],
        )?)),
        ("xy_polynomial_flat", Box::new(XyPolynomial::from_curvature(0.0, 0.0, vec![XyTerm::new(4, 0, 1e-8)])?)),
        ("zernike", Box::new(Zernike::from_radius(70.0, -0.2, 12.0, vec![(4, 5e-4), (11, 8e-5), (22, 1e-7)])?)),
        ("forbes_qcon", Box::new(ForbesQcon::from_radius(60.0, -0.4, 20.0, vec![1e-3, -5e-4, 2e-4])?)),
        ("forbes_qbfs", Box::new(ForbesQbfs::from_radius(120.0, 25.0, vec![2e-4, 1e-4, -3e-5])?)),
        // No slab yet: a biconic and a toroid answer through the solver only.
        ("biconic", Box::new(Biconic::from_radii(60.0, 0.0, 40.0, 0.0)?)),
        ("toroidal", Box::new(Toroidal::from_radii(30.0, 80.0, 0.0)?)),
    ])
}

/// The apertures a surface can carry.
fn apertures() -> Vec<Option<Aperture>> {
    vec![
        None,
        Some(Aperture::circular(10.0)),
        Some(Aperture::rectangular(8.0, 5.0)),
        Some(Aperture::annular(3.0, 10.0)),
        Some(Aperture::circular(6.0).decentered(4.0, -2.0)),
        Some(Aperture::polygon(vec![
            (-8.0, -5.0),
            (9.0, -4.0),
            (7.0, 6.0),
            (-6.0, 3.0),
        ])),
    ]
}

fn ray(o: [f64; 3], d: [f64; 3]) -> Attempt<Ray> {
    Ok(Ray::new(Vec3::from(o), Vec3::from(d), 587.56, 1.0)?)
}

/// The same answer, bit for bit.
fn identical(name: &str, new: Option<Hit>, old: Option<Hit>) -> Attempt<bool> {
    match (new, old) {
        (None, None) => Ok(true),
        (Some(new), Some(old)) => {
            assert_eq!(
                (
                    new.t.to_bits(),
                    new.point.x.to_bits(),
                    new.point.y.to_bits(),
                    new.point.z.to_bits(),
                    new.normal.x.to_bits(),
                    new.normal.y.to_bits(),
                    new.normal.z.to_bits(),
                    new.front_face,
                ),
                (
                    old.t.to_bits(),
                    old.point.x.to_bits(),
                    old.point.y.to_bits(),
                    old.point.z.to_bits(),
                    old.normal.x.to_bits(),
                    old.normal.y.to_bits(),
                    old.normal.z.to_bits(),
                    old.front_face,
                ),
                "{name}: the trial runs changed the hit"
            );
            Ok(true)
        }
        (None, Some(hit)) => {
            // The one failure this whole file exists to catch.
            panic!("{name}: culled a ray that hits at t = {} ({:?})", hit.t, hit.point)
        }
        (Some(hit), None) => panic!("{name}: the trial runs invented a hit at t = {}", hit.t),
    }
}

/// Runs one ray through the culled and the unculled path and compares.
fn compare(name: &str, g: &dyn Geometry, r: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Attempt<bool> {
    bounds::set_enabled(false);
    let unculled = g.intersect(r, t_min, aperture);
    bounds::set_enabled(true);
    let culled = g.intersect(r, t_min, aperture);
    identical(name, culled, unculled)
}

/// A ray aimed at the surface from a random point outside it, with a degree of
/// jitter — which is what turns an aim into a graze or a near miss.
fn aimed(rng: &mut Rng) -> Attempt<Ray> {
    let target = Vec3::new(rng.range(-13.0, 13.0), rng.range(-13.0, 13.0), rng.range(-4.0, 4.0));
    let from = Vec3::new(
        rng.range(-150.0, 150.0),
        rng.range(-150.0, 150.0),
        rng.range(-200.0, -15.0),
    );
    let jitter = Vec3::new(rng.signed(), rng.signed(), rng.signed()) * 0.03;
    Ok(Ray::new(from, (target - from).normalize() + jitter, 587.56, 1.0)?)
}

/// The corner cases: parallel to the axis over the edge, tangent to the
/// aperture's cylinder, launched inside the surface, launched behind it heading
/// away, and heading along the vertex plane.
fn corners() -> Attempt<Vec<Ray>> {
    let mut rays = Vec::new();
    for radius in [0.0, 5.0, 9.999, 10.0, 10.001, 12.0, 30.0, 60.0] {
        for (x, y) in [(radius, 0.0), (0.0, -radius), (radius * 0.6, radius * 0.8)] {
            rays.push(ray([x, y, -60.0], [0.0, 0.0, 1.0])?);
            rays.push(ray([x, y, -0.5], [0.0, 0.0, 1.0])?);
            // Behind the surface, heading further away.
            rays.push(ray([x, y, 4.0], [0.0, 0.0, 1.0])?);
            rays.push(ray([x, y, -60.0], [0.0, 0.0, -1.0])?);
        }
    }
    // Tangent to the aperture's cylinder and to the domain's disc, along z and
    // across it.
    rays.push(ray([-100.0, 10.0, 0.0], [1.0, 0.0, 0.0])?);
    rays.push(ray([-100.0, 10.0, 0.05], [1.0, 0.0, 0.0])?);
    rays.push(ray([-100.0, 50.0, 1.0], [1.0, 0.0, 0.0])?);
    rays.push(ray([-100.0, 60.0, 0.0], [1.0, 0.0, 0.0])?);
    // A graze: nearly along the vertex plane, crossing it far out.
    rays.push(ray([-300.0, 0.0, -0.5], [1.0, 0.0, 0.002])?);
    rays.push(ray([-300.0, 49.9, -0.001], [1.0, 0.0, 1e-5])?);
    // Steeply inclined, from close in.
    rays.push(ray([0.0, 0.0, -2.0], [0.9, 0.0, 0.435])?);
    rays.push(ray([12.0, -12.0, -3.0], [-0.4, 0.4, 0.82])?);
    Ok(rays)
}

#[test]
fn the_cull_never_changes_an_answer() -> Attempt<()> {
    let mut rng = Rng::new(0x5ee_d5ee);
    let mut compared = 0_usize;
    let mut hits = 0_usize;
    let mut culled = 0_usize;
    for (name, geometry) in shapes()? {
        let g = geometry.as_ref();
        let mut rays = corners()?;
        for _ in 0..40 {
            rays.push(aimed(&mut rng)?);
        }
        for r in &rays {
            for aperture in apertures() {
                for t_min in [0.0, 1e-9, 2.0] {
                    compared += 1;
                    bounds::reset_culled();
                    compare(name, g, r, t_min, aperture.as_ref())?;
                    if bounds::culled() > 0 {
                        culled += 1;
                    }
                    bounds::set_enabled(false);
                    if g.intersect(r, t_min, aperture.as_ref()).is_some() {
                        hits += 1;
                    }
                    bounds::set_enabled(true);
                }
            }
        }
    }
    // The test must not be vacuous: it has to see hits, misses and culls.
    assert!(hits > 2_000, "only {hits} hits among {compared} trials");
    assert!(
        culled > 500,
        "the cull only fired {culled} times among {compared} trials"
    );
    println!("cull against the solver: {compared} trials, {hits} hits, {culled} culls, no difference");
    Ok(())
}

/// The aperture door against the unculled solver: the same answer, or `None`
/// where the solver's hit lies outside the aperture.
fn compare_in_aperture(
    name: &str,
    g: &dyn Geometry,
    r: &Ray,
    t_min: f64,
    aperture: Option<&Aperture>,
) -> Attempt<bool> {
    bounds::set_enabled(false);
    let unculled = g.intersect(r, t_min, aperture);
    bounds::set_enabled(true);
    let clipped = g.intersect_in_aperture(r, t_min, aperture);
    match (clipped, unculled) {
        (None, Some(hit)) => {
            let outside = aperture.is_some_and(|a| !a.contains(hit.point.x, hit.point.y));
            assert!(
                outside,
                "{name}: the aperture door dropped a hit inside the aperture at t = {}",
                hit.t
            );
            Ok(false)
        }
        (clipped, unculled) => identical(name, clipped, unculled),
    }
}

#[test]
fn the_aperture_cull_only_drops_vignetted_hits() -> Attempt<()> {
    let mut rng = Rng::new(0xa9e7);
    let (mut compared, mut dropped) = (0_usize, 0_usize);
    for (name, geometry) in shapes()? {
        let g = geometry.as_ref();
        let mut rays = corners()?;
        for _ in 0..40 {
            rays.push(aimed(&mut rng)?);
        }
        for r in &rays {
            for aperture in apertures() {
                for t_min in [0.0, 1e-9, 2.0] {
                    compared += 1;
                    if !compare_in_aperture(name, g, r, t_min, aperture.as_ref())? {
                        dropped += 1;
                    }
                }
            }
        }
        // The near-edge grid, along the axis, where a too-tight clip would
        // drop a hit just inside the edge.
        for aperture in [
            Aperture::circular(10.0).decentered(3.0, -4.0),
            Aperture::rectangular(8.0, 5.0),
        ] {
            for iy in 0..41 {
                for ix in 0..41 {
                    let x = -16.0 + 32.0 * f64::from(ix) / 40.0;
                    let y = -16.0 + 32.0 * f64::from(iy) / 40.0;
                    let r = Ray::new(Vec3::new(x, y, -0.5), Vec3::z(), 587.56, 1.0)?;
                    compared += 1;
                    if !compare_in_aperture(name, g, &r, 1e-9, Some(&aperture))? {
                        dropped += 1;
                    }
                }
            }
        }
    }
    // Not vacuous: the clip has to drop vignetted hits the domain cull keeps.
    assert!(
        dropped > 200,
        "the aperture door only dropped {dropped} of {compared} answers"
    );
    println!(
        "aperture door against the solver: {compared} trials, {dropped} vignetted hits dropped, no other difference"
    );
    Ok(())
}

#[test]
fn the_cull_holds_the_near_edge_grid() -> Attempt<()> {
    // A dense grid across the aperture's edge, along the axis: the case a
    // margin that is too small would get wrong, because a ray a micron outside
    // the aperture edge still meets the surface beside it.
    let mut rng = Rng::new(0x9e_3d);
    let mut compared = 0_usize;
    for (name, geometry) in shapes()? {
        let g = geometry.as_ref();
        for _ in 0..12 {
            let center = (rng.signed() * 12.0, rng.signed() * 12.0);
            let aperture = if rng.unit() < 0.5 {
                Aperture::circular(10.0).decentered(center.0, center.1)
            } else {
                Aperture::rectangular(8.0, 5.0)
            };
            let steps = if rng.unit() < 0.5 { 41 } else { 17 };
            for iy in 0..steps {
                for ix in 0..steps {
                    let x = -14.0 + 28.0 * f64::from(ix) / f64::from(steps - 1);
                    let y = -14.0 + 28.0 * f64::from(iy) / f64::from(steps - 1);
                    // From just outside the surface's plane, along the axis.
                    for z in [-0.02, -0.5, -20.0] {
                        let r = Ray::new(Vec3::new(x, y, z), Vec3::z(), 587.56, 1.0)?;
                        compared += 1;
                        compare(name, g, &r, 1e-9, Some(&aperture))?;
                    }
                }
            }
        }
    }
    assert!(compared > 100_000, "only {compared} trials");
    println!("near-edge grid: {compared} trials, no difference");
    Ok(())
}
/// Median of the measurements, in ns.
fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(f64::total_cmp);
    values[values.len() / 2]
}

/// The cost of a Newton miss, of a Newton hit, and of the cull.
///
/// Prints one grep-able line per row. `--test-threads=1`, release build.
#[test]
#[ignore = "cost measurement, run in release with --ignored --nocapture"]
fn the_cost_of_a_miss_and_of_the_cull() -> Attempt<()> {
    let runs = 21;
    let batch = 200;
    let radius = 50.0;
    let g = Asphere::from_radius(radius, -0.6, vec![1e-5, -2e-8, 3e-11])?;
    let aperture = Aperture::circular(10.0);
    // Hits: aimed at the vertex region. Misses: parallel to the axis, far
    // outside the domain's disc, where the cull fires.
    let mut rng = Rng::new(0x1234);
    let mut hitting = Vec::new();
    let mut missing = Vec::new();
    for _ in 0..batch {
        hitting.push(Ray::new(
            Vec3::new(rng.signed() * 9.0, rng.signed() * 9.0, -60.0),
            Vec3::z(),
            587.56,
            1.0,
        )?);
        let far = 60.0 + rng.unit() * 100.0;
        missing.push(Ray::new(Vec3::new(far, far, -60.0), Vec3::z(), 587.56, 1.0)?);
    }
    let mut hit_ns = Vec::new();
    let mut hit_unculled_ns = Vec::new();
    let mut miss_ns = Vec::new();
    let mut culled_ns = Vec::new();
    let mut hits = 0_usize;
    let mut culls = 0_usize;
    for _ in 0..runs {
        // Interleaved, all four rows in every run: the pairs are what is
        // compared, never two sessions.
        bounds::set_enabled(true);
        bounds::reset_culled();
        let start = std::time::Instant::now();
        for r in &hitting {
            black_box(g.intersect(r, 1e-9, Some(&aperture)));
        }
        hit_ns.push(start.elapsed().as_secs_f64() * 1e9 / batch as f64);
        hits += hitting
            .iter()
            .filter(|r| g.intersect(r, 1e-9, Some(&aperture)).is_some())
            .count();

        bounds::set_enabled(false);
        let start = std::time::Instant::now();
        for r in &hitting {
            black_box(g.intersect(r, 1e-9, Some(&aperture)));
        }
        hit_unculled_ns.push(start.elapsed().as_secs_f64() * 1e9 / batch as f64);

        let start = std::time::Instant::now();
        for r in &missing {
            black_box(g.intersect(r, 1e-9, Some(&aperture)));
        }
        miss_ns.push(start.elapsed().as_secs_f64() * 1e9 / batch as f64);

        bounds::set_enabled(true);
        bounds::reset_culled();
        let start = std::time::Instant::now();
        for r in &missing {
            black_box(g.intersect(r, 1e-9, Some(&aperture)));
        }
        culled_ns.push(start.elapsed().as_secs_f64() * 1e9 / batch as f64);
        culls += bounds::culled() as usize;
    }
    let (hit, hit_unculled, miss, culled) = (
        median(hit_ns),
        median(hit_unculled_ns),
        median(miss_ns),
        median(culled_ns),
    );
    println!("asphere miss cull, R = {radius} mm, {batch} rays per run, {runs} runs, ns/ray:");
    println!("  hit, culled        {hit:8.1}   ({hits} hits counted)");
    println!(
        "  hit, unculled      {hit_unculled:8.1}   (the bound's cost: {:+.1})",
        hit - hit_unculled
    );
    println!("  miss, unculled     {miss:8.1}");
    println!("  miss, culled       {culled:8.1}   ({culls} culls counted)");
    println!(
        "  miss saved         {:8.1}   ({:.0} % of the unculled miss)",
        miss - culled,
        100.0 * (miss - culled) / miss
    );
    assert!(culls > 0, "the far rays must be culled");
    // On these far rays the solver's own early exit is cheap: under a PGO or
    // x86-64-v3 build it drops to 19–22 ns, level with the cull (Phase I review,
    // I1). The claim is that the cull never costs more than the solve it skips;
    // 10 % covers the two medians landing on either side of each other.
    assert!(
        culled <= miss * 1.10,
        "the cull must cost no more than the solver it skips (10 % tolerance for timer noise \
         when the two are level): {culled} ns against {miss} ns"
    );
    Ok(())
}

/// What a Horner sag costs against the term-by-term form it replaced, and what
/// `mul_add` costs without FMA in the target.
///
/// Every variant does the same base-conic work, so the rows differ only in how
/// the polynomial series is summed.
#[test]
#[ignore = "cost measurement, run in release with --ignored --nocapture"]
fn the_cost_of_horner_and_of_mul_add() -> Attempt<()> {
    let runs = 21;
    let batch = 2_000;
    let mut rng = Rng::new(0xabcd);
    let mut points = Vec::new();
    for _ in 0..batch {
        points.push((rng.signed() * 40.0, rng.signed() * 40.0));
    }
    // A five-term even asphere, the shape the Cooke-scale designs use, and an
    // eleven-term one where the series dominates the base conic.
    let short = Asphere::from_radius(120.0, -0.6, vec![2e-5, 1e-8, -4e-12, 1e-15, 2e-19])?;
    let long = Asphere::from_radius(
        120.0,
        -0.6,
        vec![
            2e-5, 1e-8, -4e-12, 1e-15, 2e-19, -3e-23, 4e-27, 5e-31, -6e-35, 7e-39, 8e-43,
        ],
    )?;
    for (label, g) in [("five terms", &short), ("eleven terms", &long)] {
        // Every variant pays the same base-conic work — the construction and
        // finiteness checks `Asphere::base_conic` makes — so the rows differ
        // only in how the even series is summed.
        let base = |x: f64, y: f64| {
            Conic::from_curvature(g.curvature, g.conic_constant)
                .ok()
                .and_then(|conic| conic.sag(x, y))
                .unwrap_or(f64::NAN)
        };
        let term_by_term = |x: f64, y: f64| {
            let r2 = x * x + y * y;
            let mut even = 0.0;
            let mut power = r2;
            for &a in &g.even_coefficients {
                even += a * power;
                power *= r2;
            }
            base(x, y) + even
        };
        let plain_horner = |x: f64, y: f64| {
            let r2 = x * x + y * y;
            let mut acc: f64 = 0.0;
            for &a in g.even_coefficients.iter().rev() {
                acc = acc * r2 + a;
            }
            base(x, y) + r2 * acc
        };
        let mul_add_horner = |x: f64, y: f64| {
            let r2 = x * x + y * y;
            let mut acc: f64 = 0.0;
            for &a in g.even_coefficients.iter().rev() {
                acc = acc.mul_add(r2, a);
            }
            base(x, y) + r2 * acc
        };
        // The pre-Phase-I gradient, which walked the power chain once and spent
        // two multiplies per term on each axis.
        let term_by_term_gradient = |x: f64, y: f64| {
            let r2 = x * x + y * y;
            let (bx, by) = Conic::from_curvature(g.curvature, g.conic_constant)
                .ok()
                .and_then(|conic| conic.sag_gradient(x, y))
                .unwrap_or((f64::NAN, f64::NAN));
            let (mut zx, mut zy) = (bx, by);
            let mut power = 1.0;
            for (i, &a) in g.even_coefficients.iter().enumerate() {
                let n = 2.0 * (i + 1) as f64;
                zx += n * a * power * x;
                zy += n * a * power * y;
                power *= r2;
            }
            (zx, zy)
        };
        let horner_gradient = |x: f64, y: f64| {
            let r2 = x * x + y * y;
            let (bx, by) = Conic::from_curvature(g.curvature, g.conic_constant)
                .ok()
                .and_then(|conic| conic.sag_gradient(x, y))
                .unwrap_or((f64::NAN, f64::NAN));
            let mut acc: f64 = 0.0;
            for (i, &a) in g.even_coefficients.iter().enumerate().rev() {
                acc = acc * r2 + 2.0 * (i + 1) as f64 * a;
            }
            (bx + acc * x, by + acc * y)
        };
        let mut terms_ns = Vec::new();
        let mut plain_ns = Vec::new();
        let mut fma_ns = Vec::new();
        let mut gradient_terms_ns = Vec::new();
        let mut gradient_ns = Vec::new();
        for _ in 0..runs {
            let start = std::time::Instant::now();
            for &(x, y) in &points {
                black_box(term_by_term(x, y));
            }
            terms_ns.push(start.elapsed().as_secs_f64() * 1e9 / batch as f64);

            let start = std::time::Instant::now();
            for &(x, y) in &points {
                black_box(plain_horner(x, y));
            }
            plain_ns.push(start.elapsed().as_secs_f64() * 1e9 / batch as f64);

            let start = std::time::Instant::now();
            for &(x, y) in &points {
                black_box(mul_add_horner(x, y));
            }
            fma_ns.push(start.elapsed().as_secs_f64() * 1e9 / batch as f64);

            let start = std::time::Instant::now();
            for &(x, y) in &points {
                black_box(term_by_term_gradient(x, y));
            }
            gradient_terms_ns.push(start.elapsed().as_secs_f64() * 1e9 / batch as f64);

            let start = std::time::Instant::now();
            for &(x, y) in &points {
                black_box(horner_gradient(x, y));
            }
            gradient_ns.push(start.elapsed().as_secs_f64() * 1e9 / batch as f64);
        }
        let (terms, plain, fma) = (
            median(terms_ns.clone()),
            median(plain_ns.clone()),
            median(fma_ns.clone()),
        );
        println!("sag of a {label} even asphere, {batch} points per run, {runs} runs, ns/call:");
        println!(
            "  term by term       {terms:8.2}   ({:.2}–{:.2})",
            low(&terms_ns),
            high(&terms_ns)
        );
        println!(
            "  horner, a*b+c      {plain:8.2}   ({:.2}–{:.2})   ({:.2}× the term-by-term form)",
            low(&plain_ns),
            high(&plain_ns),
            plain / terms
        );
        println!(
            "  horner, mul_add    {fma:8.2}   ({:.2}–{:.2})   ({:.2}× the term-by-term form)",
            low(&fma_ns),
            high(&fma_ns),
            fma / terms
        );
        let (gradient_terms, gradient) = (median(gradient_terms_ns.clone()), median(gradient_ns.clone()));
        println!(
            "  gradient by terms  {gradient_terms:8.2}   ({:.2}–{:.2})",
            low(&gradient_terms_ns),
            high(&gradient_terms_ns)
        );
        println!(
            "  gradient, horner   {gradient:8.2}   ({:.2}–{:.2})   ({:.2}× the term-by-term form)",
            low(&gradient_ns),
            high(&gradient_ns),
            gradient / gradient_terms
        );
        println!(
            "  sag + gradient     by terms {:.2}, horner {:.2}",
            terms + gradient_terms,
            plain + gradient
        );
    }
    println!("  target has FMA     {}", cfg!(target_feature = "fma"));
    Ok(())
}

/// The lowest measurement of a set.
fn low(values: &[f64]) -> f64 {
    values.iter().copied().fold(f64::INFINITY, f64::min)
}

/// The highest measurement of a set.
fn high(values: &[f64]) -> f64 {
    values.iter().copied().fold(f64::NEG_INFINITY, f64::max)
}

/// The share of Newton calls the cull saves, on three ray sets: a lens bench
/// where every ray hits, a freeform scene where some do not, and a stray-light
/// case where most miss.
///
/// Counted per `Geometry::intersect` call, which is one Newton solve when it is
/// not culled. `#[ignore]`d like the other measurements.
#[test]
#[ignore = "cost measurement, run in release with --ignored --nocapture"]
fn the_share_of_newton_calls_the_cull_saves() -> Attempt<()> {
    let mut rng = Rng::new(0x1eaf);
    // The shapes a freeform scene is made of, each with a 10 mm aperture.
    let surfaces: Vec<(&'static str, Box<dyn Geometry>)> = vec![
        (
            "asphere",
            Box::new(Asphere::from_radius(50.0, -0.6, vec![1e-5, -2e-8])?),
        ),
        (
            "xy_polynomial",
            Box::new(XyPolynomial::from_radius(
                80.0,
                -0.3,
                vec![XyTerm::new(2, 0, 1e-4), XyTerm::new(2, 2, -3e-8)],
            )?),
        ),
        (
            "zernike",
            Box::new(Zernike::from_radius(70.0, -0.2, 12.0, vec![(4, 5e-4), (11, 8e-5)])?),
        ),
        (
            "forbes_qcon",
            Box::new(ForbesQcon::from_radius(60.0, -0.4, 15.0, vec![1e-3, -5e-4])?),
        ),
    ];
    let aperture = Aperture::circular(10.0);
    let mut rows = Vec::new();
    for (name, geometry) in &surfaces {
        let g = geometry.as_ref();
        // A lens bench: a converging fan that lands inside the aperture.
        let mut fan = Vec::new();
        for i in 0..721 {
            let radius = 10.0 * (i as f64 / 720.0) * rng.unit();
            let angle = rng.range(0.0, core::f64::consts::TAU);
            let d = Vec3::new(-radius * angle.cos(), -radius * angle.sin(), 20.0).normalize();
            fan.push(Ray::new(
                Vec3::new(radius * angle.cos(), radius * angle.sin(), -20.0),
                d,
                587.56,
                1.0,
            )?);
        }
        // A freeform scene: aimed from around the surface, half of them wide.
        let mut freeform = Vec::new();
        for i in 0..721 {
            let spread = if i < 360 { 12.0 } else { 90.0 };
            let x = rng.range(-spread, spread);
            let y = rng.range(-spread, spread);
            freeform.push(Ray::new(
                Vec3::new(x, y, rng.range(-80.0, -20.0)),
                Vec3::z(),
                587.56,
                1.0,
            )?);
        }
        // Stray light: from random directions, at random origins in a 200 mm box.
        let mut stray = Vec::new();
        for _ in 0..721 {
            let origin = Vec3::new(
                rng.range(-100.0, 100.0),
                rng.range(-100.0, 100.0),
                rng.range(-100.0, 100.0),
            );
            let direction = Vec3::new(rng.signed(), rng.signed(), rng.signed());
            stray.push(Ray::new(origin, direction, 587.56, 1.0)?);
        }
        for (label, rays) in [("lens fan", &fan), ("freeform", &freeform), ("stray", &stray)] {
            for (door, in_aperture) in [("domain", false), ("aperture", true)] {
                bounds::reset_culled();
                let mut hits = 0;
                for r in rays.iter() {
                    let hit = if in_aperture {
                        g.intersect_in_aperture(r, 1e-9, Some(&aperture))
                    } else {
                        g.intersect(r, 1e-9, Some(&aperture))
                    };
                    if hit.is_some() {
                        hits += 1;
                    }
                }
                let culled = bounds::culled();
                rows.push((*name, label, door, rays.len(), hits, culled));
            }
        }
    }
    println!("cull share, one Newton solve per unculled intersect, 721 rays each:");
    println!(
        "  {:14} {:10} {:9} {:>6} {:>6} {:>7} {:>7}",
        "shape", "ray set", "region", "rays", "hits", "culled", "share"
    );
    for (name, label, door, rays, hits, culled) in rows {
        println!(
            "  {name:14} {label:10} {door:9} {rays:6} {hits:6} {culled:7} {:6.1} %",
            100.0 * culled as f64 / rays as f64
        );
    }
    Ok(())
}
