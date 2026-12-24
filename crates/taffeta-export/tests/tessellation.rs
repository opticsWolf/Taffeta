//! The mesh stays within the requested distance of the surface, and the solids
//! are closed, wound outwards and of the right volume.

use std::f64::consts::PI;
use std::sync::Arc;

use taffeta_core::geometry::{
    AcylindricalRoof, Asphere, Axicon, Biconic, ForbesQbfs, ForbesQcon, Fresnel, SagDelta, Toroidal, XyPolynomial,
    XyTerm, Zernike,
};
use taffeta_core::interaction::Refractive;
use taffeta_core::{Aperture, Conic, Frame, Geometry, Surface, Vec2, Vec3};
use taffeta_export::mesh::Mesh;
use taffeta_export::refine::{lens_solid_within, tessellate_within};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn surface(geometry: impl Geometry + 'static, aperture: Aperture, frame: Frame) -> Surface {
    Surface::new(Arc::new(geometry), Arc::new(Refractive { branching: false }))
        .with_aperture(aperture)
        .with_frame(frame)
}

/// The distance from a local point to the surface, by walking to the foot of the
/// perpendicular.
fn to_surface(surface: &Surface, point: Vec3) -> Option<f64> {
    let on = |x: f64, y: f64| surface.geometry.sag(x, y).map(|z| Vec3::new(x, y, z));
    // The turn into the world and back moves a rim point by a rounding error.
    let mut near = on(point.x, point.y).or_else(|| on(point.x * (1.0 - 1e-13), point.y * (1.0 - 1e-13)))?;
    let mut best = (near - point).norm();
    for _ in 0..40 {
        let Some(n) = surface.geometry.normal(&near) else { break };
        let foot = point - n * (point - near).dot(&n);
        if (foot.xy() - near.xy()).norm() < 1e-13 {
            break;
        }
        // At the edge of the shape the full step may leave it.
        let step = foot.xy() - near.xy();
        let next = (0..30).find_map(|k| {
            let to = near.xy() + step * 0.5_f64.powi(k);
            on(to.x, to.y)
        });
        let Some(next) = next else { break };
        near = next;
        best = best.min((near - point).norm());
    }
    Some(best)
}

/// The distance from a point to a triangle (Ericson, Real-Time Collision
/// Detection, 5.1.5).
fn to_triangle(p: Vec3, [a, b, c]: [Vec3; 3]) -> f64 {
    let (ab, ac, ap) = (b - a, c - a, p - a);
    let (d1, d2) = (ab.dot(&ap), ac.dot(&ap));
    if d1 <= 0.0 && d2 <= 0.0 {
        return ap.norm();
    }
    let bp = p - b;
    let (d3, d4) = (ab.dot(&bp), ac.dot(&bp));
    if d3 >= 0.0 && d4 <= d3 {
        return bp.norm();
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        return (ap - ab * (d1 / (d1 - d3))).norm();
    }
    let cp = p - c;
    let (d5, d6) = (ab.dot(&cp), ac.dot(&cp));
    if d6 >= 0.0 && d5 <= d6 {
        return cp.norm();
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        return (ap - ac * (d2 / (d2 - d6))).norm();
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && d4 >= d3 && d5 >= d6 {
        return (bp - (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)))).norm();
    }
    let n = ab.cross(&ac).normalize();
    ap.dot(&n).abs()
}

/// The largest distances found by dense sampling: from the mesh to the surface
/// and from the surface to the mesh.
fn measured(surface: &Surface, mesh: &Mesh) -> Result<[f64; 2], Box<dyn std::error::Error>> {
    let local: Vec<Vec3> = mesh
        .vertices
        .iter()
        .map(|v| surface.frame.to_local_point(v.position))
        .collect();
    let corners: Vec<[Vec3; 3]> = mesh.triangles.iter().map(|t| t.map(|i| local[i as usize])).collect();
    let mut out = 0.0_f64;
    for [a, b, c] in &corners {
        const N: usize = 7;
        for i in 0..=N {
            for j in 0..=N - i {
                let [u, v] = [i, j].map(|n| n as f64 / N as f64);
                let point = a * u + b * v + c * (1.0 - u - v);
                out = out.max(to_surface(surface, point).ok_or("mesh outside the shape")?);
            }
        }
    }
    // Points of the aperture, the rim included, on a grid that shares nothing
    // with the mesh.
    let aperture = surface.aperture.as_ref().ok_or("aperture")?;
    let extent = local
        .iter()
        .fold([Vec2::repeat(f64::MAX), Vec2::repeat(f64::MIN)], |e, p| {
            [e[0].inf(&p.xy()), e[1].sup(&p.xy())]
        });
    let mut points = Vec::new();
    const M: usize = 41;
    for i in 0..M {
        for j in 0..M {
            let share = Vec2::new(i as f64 / (M - 1) as f64, j as f64 / (M - 1) as f64);
            points.push(extent[0] + (extent[1] - extent[0]).component_mul(&share));
        }
    }
    let center = Vec2::new(aperture.decenter_x_mm, aperture.decenter_y_mm);
    let reach = (extent[1] - extent[0]) * 0.5;
    points.extend((0..173).map(|i| {
        let (s, c) = (2.0 * PI * f64::from(i) / 173.0).sin_cos();
        center + reach.component_mul(&Vec2::new(c, s)) * (1.0 - 1e-12)
    }));
    let mut back = 0.0_f64;
    let boxes: Vec<[[f64; 3]; 2]> = corners
        .iter()
        .map(|[a, b, c]| [a.inf(b).inf(c).into(), a.sup(b).sup(c).into()])
        .collect();
    for point in points {
        if !aperture.contains(point.x, point.y) || (aperture.is_obscuration && (point - center).norm() > reach.x) {
            continue;
        }
        let Some(z) = surface.geometry.sag(point.x, point.y) else {
            continue;
        };
        let p = point.push(z);
        let mut nearest = f64::MAX;
        for (t, [low, high]) in corners.iter().zip(&boxes) {
            // Skip triangles whose bounding box is already farther away.
            let gap = |i: usize| (low[i] - p[i]).max(p[i] - high[i]).max(0.0);
            let (x, y, z) = (gap(0), gap(1), gap(2));
            if x * x + y * y + z * z < nearest * nearest {
                nearest = nearest.min(to_triangle(p, *t));
            }
        }
        back = back.max(nearest);
    }
    Ok([out, back])
}

fn check(name: &str, surface: &Surface, tolerances: &[f64]) -> TestResult {
    for &tolerance in tolerances {
        let mesh = tessellate_within(surface, tolerance)?;
        let [out, back] = measured(surface, &mesh)?;
        println!(
            "{name:<34} tol {tolerance:<7} mesh->surface {out:.2e}  surface->mesh {back:.2e}  {} triangles",
            mesh.triangles.len()
        );
        assert!(
            out <= tolerance,
            "{name}: mesh {out} mm from the surface, asked {tolerance}"
        );
        assert!(
            back <= tolerance,
            "{name}: surface {back} mm from the mesh, asked {tolerance}"
        );
        // The normals and the winding agree: both along local +z or -z.
        for t in &mesh.triangles {
            let [a, b, c] = t.map(|i| surface.frame.to_local_point(mesh.vertices[i as usize].position));
            assert!(
                (b - a).cross(&(c - a)).z > 0.0,
                "{name}: a triangle is turned over or empty: {a:?} {b:?} {c:?}"
            );
        }
    }
    Ok(())
}

fn tilted() -> Result<Frame, taffeta_core::Error> {
    Frame::from_tilts_deg(Vec3::new(12.0, -6.0, 700.0), 23.0, -12.0, 36.0)
}

/// Checks every case on its own thread; the sampling is slow in a debug build.
fn check_all(cases: Vec<(&str, Surface, &[f64])>) {
    std::thread::scope(|scope| {
        for (name, surface, tolerances) in &cases {
            scope.spawn(move || {
                if let Err(error) = check(name, surface, tolerances) {
                    panic!("{name}: {error}");
                }
            });
        }
    });
}

const STEEP: &[f64] = &[0.1, 0.03];
const COARSE: &[f64] = &[0.1, 0.01];
const FINE: &[f64] = &[0.1, 0.01, 0.002];

#[test]
fn spheres_and_conics() -> TestResult {
    let mut cases = Vec::new();
    for (name, radius, k, tolerances) in [
        ("plane", f64::INFINITY, 0.0, FINE),
        ("sphere R24", 24.0, 0.0, FINE),
        ("sphere R-7", -7.0, 0.0, COARSE),
        ("sphere, 99.8 % of a hemisphere", 5.01, 0.0, STEEP),
        ("hemisphere", 5.0, 0.0, STEEP),
        ("ellipsoid k -0.6", 9.0, -0.6, COARSE),
        ("oblate k 1.2", 9.0, 1.2, COARSE),
        ("paraboloid", 6.0, -1.0, COARSE),
        ("hyperboloid k -3", -6.0, -3.0, COARSE),
    ] {
        let conic = Conic::from_radius(radius, k)?;
        cases.push((name, surface(conic, Aperture::circular(5.0), tilted()?), tolerances));
    }
    check_all(cases);
    Ok(())
}

#[test]
fn aspheres() -> TestResult {
    let disc = Aperture::circular(5.0);
    let even = Asphere::from_radius(24.0, -0.5, vec![2e-5, -1e-6, 3e-8])?;
    let gull = Asphere::from_radius(20.0, 0.0, vec![0.0, -2.5e-3, 6e-5])?;
    let odd = Asphere::from_radius(30.0, 0.0, vec![])?.with_odd_terms(vec![0.0, 1e-3, -3e-5])?;
    let qcon = ForbesQcon::from_radius(18.0, -0.8, 5.2, vec![0.12, -0.05, 0.02])?;
    let qbfs = ForbesQbfs::from_radius(18.0, 5.2, vec![0.05, -0.02, 0.01])?;
    let fresnel = Fresnel::new(Asphere::from_radius(60.0, 0.0, vec![])?, even.clone());
    check_all(vec![
        ("even asphere", surface(even, disc.clone(), tilted()?), FINE),
        ("gull-wing asphere", surface(gull, disc.clone(), tilted()?), COARSE),
        ("odd asphere", surface(odd, disc.clone(), tilted()?), COARSE),
        ("Forbes Qcon", surface(qcon, disc.clone(), tilted()?), COARSE),
        ("Forbes Qbfs", surface(qbfs, disc.clone(), tilted()?), COARSE),
        ("Fresnel substrate", surface(fresnel, disc, tilted()?), COARSE),
    ]);
    Ok(())
}

#[test]
fn freeforms() -> TestResult {
    let disc = Aperture::circular(5.0);
    let biconic = Biconic::from_radii(20.0, -0.4, -35.0, 0.3)?;
    let cylinder = Biconic::from_radii(f64::INFINITY, 0.0, 8.0, 0.0)?;
    let toroid = Toroidal::from_radii(40.0, 12.0, -0.5)?;
    let term = |x_power, y_power, coefficient| XyTerm {
        x_power,
        y_power,
        coefficient,
    };
    let xy = XyPolynomial::from_radius(
        50.0,
        0.0,
        vec![term(1, 1, 4e-3), term(3, 0, 6e-4), term(2, 2, -1e-4), term(0, 5, 2e-5)],
    )?;
    let zernike = Zernike::from_radius(40.0, 0.0, 5.0, vec![(5, 0.05), (8, -0.03), (14, 0.02), (22, 0.01)])?;
    let delta = SagDelta::new(
        Arc::new(Conic::from_radius(24.0, 0.0)?),
        Zernike::delta(5.0, vec![(6, 0.02), (10, 0.015)])?,
    )
    .with_decenter([0.4, -0.3]);
    let axicon = Axicon::from_base_angle_deg(20.0)?;
    let beside = Aperture::circular(3.0).decentered(1.1, 0.7);
    let roof = AcylindricalRoof::from_curvature(1.2, -2.0, 0.6)?;
    check_all(vec![
        ("biconic saddle", surface(biconic, disc.clone(), tilted()?), COARSE),
        ("cylinder", surface(cylinder, disc.clone(), tilted()?), COARSE),
        ("toroid", surface(toroid, disc.clone(), tilted()?), COARSE),
        ("XY polynomial", surface(xy, disc.clone(), tilted()?), FINE),
        ("Zernike", surface(zernike, disc.clone(), tilted()?), COARSE),
        ("Zernike departure", surface(delta, disc.clone(), tilted()?), COARSE),
        ("axicon", surface(axicon, disc.clone(), tilted()?), COARSE),
        ("axicon beside its tip", surface(axicon, beside, tilted()?), COARSE),
        ("Powell roof", surface(roof, disc, tilted()?), COARSE),
    ]);
    Ok(())
}

#[test]
fn apertures_of_every_shape_and_off_axis() -> TestResult {
    let star = Aperture::polygon(vec![(-3.0, -1.0), (3.0, -2.0), (1.0, 0.0), (3.0, 3.0), (-3.0, 3.0)]);
    let mut cases = Vec::new();
    for (name, aperture) in [
        ("annulus", Aperture::annular(2.0, 5.0)),
        ("thin ring", Aperture::annular(4.95, 5.0)),
        ("rectangle", Aperture::rectangular(5.0, 3.0)),
        ("ellipse", Aperture::elliptical(5.0, 2.0)),
        ("polygon", star),
        ("obscuration", Aperture::circular(2.0).obscuration()),
        ("ring obscuration", Aperture::annular(2.0, 4.0).obscuration()),
    ] {
        let asphere = Asphere::from_radius(24.0, -0.5, vec![2e-5, -1e-6, 3e-8])?;
        cases.push((
            name,
            surface(asphere, aperture.decentered(1.0, -0.5), tilted()?),
            COARSE,
        ));
    }
    let disc = Aperture::circular(12.0).decentered(0.0, 40.0);
    let parabola = surface(Conic::from_radius(-50.0, -1.0)?, disc, tilted()?);
    cases.push(("off-axis parabola", parabola, COARSE));
    let window = Aperture::rectangular(4.0, 6.0).decentered(15.0, -10.0);
    let sphere = surface(Conic::from_radius(30.0, 0.0)?, window, tilted()?);
    cases.push(("off-axis part of a sphere", sphere, COARSE));
    check_all(cases);
    Ok(())
}

/// The volume of a lens of two spherical faces with one semi-diameter `h`.
fn lens_volume(r1: f64, r2: f64, thickness: f64, h: f64) -> f64 {
    let sag = |r: f64| r.signum() * (r.abs() - (r * r - h * h).sqrt());
    // A cap of height s holds PI s (3 h² + s²) / 6.
    let cap = |s: f64| PI * s * (3.0 * h * h + s * s) / 6.0;
    let (s1, s2) = (sag(r1), sag(r2));
    PI * h * h * (thickness - s1 + s2) + cap(s1) - cap(s2)
}

#[test]
fn a_spherical_lens_is_closed_outward_and_of_the_analytic_volume() -> TestResult {
    let (h, thickness) = (6.0, 4.0);
    let one = Aperture::circular(h);
    for (r1, r2) in [(20.0, -20.0), (-15.0, 15.0), (15.0, 22.0)] {
        let front = surface(Conic::from_radius(r1, 0.0)?, one.clone(), Frame::identity());
        let back = surface(
            Conic::from_radius(r2, 0.0)?,
            one.clone(),
            Frame::translation(Vec3::z() * thickness)?,
        );
        let exact = lens_volume(r1, r2, thickness, h);
        for (tolerance, limit) in [(0.01, 4e-3), (0.002, 6e-4)] {
            let solid = lens_solid_within(&front, &back, tolerance)?;
            assert!(solid.is_closed());
            let error = solid.signed_volume_mm3() / exact - 1.0;
            println!("R {r1}/{r2}: volume {exact:.4} mm3, tolerance {tolerance}, relative error {error:.2e}");
            assert!(error.abs() < limit, "volume off by {error}");
        }
    }
    Ok(())
}

#[test]
fn solids_close_for_every_rim_and_direction() -> TestResult {
    let polygon = || Aperture::polygon(vec![(-3.0, -2.0), (3.0, -2.0), (3.0, 2.0), (0.0, 4.0), (-3.0, 2.0)]);
    let pairs = [
        (Aperture::circular(5.0), Aperture::circular(3.5)),
        (Aperture::rectangular(5.0, 3.0), Aperture::rectangular(4.0, 3.0)),
        (Aperture::annular(2.0, 5.0), Aperture::annular(1.5, 4.5)),
        (Aperture::elliptical(5.0, 3.0), Aperture::elliptical(5.0, 3.0)),
        (polygon(), polygon()),
        (Aperture::rectangular(5.0, 3.0), Aperture::circular(4.0)),
    ];
    for (a, b) in pairs {
        for (gap, roll) in [(4.0, 0.0), (-4.0, 0.0), (4.0, 90.0)] {
            // An asphere against a plane, so the faces refine differently.
            let asphere = Asphere::from_radius(24.0, -0.5, vec![2e-5, -1e-6])?;
            let front = surface(asphere, a.clone(), tilted()?);
            let step = Frame::from_tilts_deg(Vec3::z() * gap, 0.0, 0.0, roll)?;
            let back = surface(Conic::plane(), b.clone(), tilted()?.then(&step));
            let solid = lens_solid_within(&front, &back, 0.01)?;
            assert!(solid.is_closed(), "{a:?} to {b:?}, gap {gap}, roll {roll}");
            assert!(
                solid.signed_volume_mm3() > 0.0,
                "{a:?} to {b:?}, gap {gap}: wound inwards"
            );
        }
    }
    Ok(())
}

/// The wall between a round and a rectangular rim does not twist, whichever
/// comes first. It once lost a third of the volume.
#[test]
fn unlike_rims_enclose_the_same_volume_from_both_ends() -> TestResult {
    let volume = |a: Aperture, b: Aperture| -> Result<f64, Box<dyn std::error::Error>> {
        let front = surface(Conic::plane(), a, Frame::identity());
        let back = surface(Conic::plane(), b, Frame::translation(Vec3::z() * 4.0)?);
        let coarse = taffeta_export::mesh::lens_solid(&front, &back)?.signed_volume_mm3();
        let fine = lens_solid_within(&front, &back, 0.002)?.signed_volume_mm3();
        assert!((coarse / fine - 1.0).abs() < 0.03, "{coarse} and {fine}");
        Ok(fine)
    };
    let (disc, plate) = (Aperture::circular(4.0), Aperture::rectangular(5.0, 3.0));
    let there = volume(disc.clone(), plate.clone())?;
    let back = volume(plate, disc)?;
    println!("{there:.3} and {back:.3} mm3");
    assert!((there / back - 1.0).abs() < 0.01);
    // More than the smaller face over the whole height, where both overlap.
    assert!(there > 4.0 * 45.0 && there < 4.0 * 60.0);
    Ok(())
}

#[test]
fn unusable_tolerances_are_refused() -> TestResult {
    let sphere = surface(
        Conic::from_radius(20.0, 0.0)?,
        Aperture::circular(5.0),
        Frame::identity(),
    );
    for tolerance in [0.0, -1.0, f64::NAN, f64::INFINITY, 1e-12] {
        assert!(tessellate_within(&sphere, tolerance).is_err(), "{tolerance}");
    }
    Ok(())
}
