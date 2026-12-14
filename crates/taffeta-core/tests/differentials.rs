//! Validation suite for ray differentials (L4):
//! 1. Analytic `Geometry::shape_operator` vs central finite-difference fallback.
//! 2. Generalized Coddington wavefront-curvature transport (Zhao & Burge IODC 2010;
//!    Kneisly 1964) on tilted, off-axis conic, asphere, and biconic surfaces.
//! 3. Central finite-difference O(h²) convergence table across whole traced
//!    neighbour rays (including curved refraction, reflection, and gratings).
//! 4. Cubic fold `x -> x - x^3/48` (fold at 2.67 mm) per-ray flagging.
//! 5. Discrete energy conservation for Gaussian and Epanechnikov footprint kernels.
//! 6. Reduced (6-f64) vs full (12-f64) representation micro-benchmark (`#[ignore]`).

#![allow(clippy::expect_used, clippy::unwrap_used)]

use std::sync::Arc;
use std::time::Instant;

use nalgebra::{Matrix2, Matrix3};
use taffeta_core::differential::{DifferentialKind, Footprint2D, RayDifferential, ReducedDifferential};
use taffeta_core::frame::Frame;
use taffeta_core::geometry::{
    Asphere, Biconic, Conic, ForbesQbfs, ForbesQcon, Geometry, Toroidal, XyPolynomial, XyTerm, shape_operator_fd,
};
use taffeta_core::interaction::{
    Branch, BranchKind, Context, Diffractive, Interaction, InteractionKind, Reflective, Refractive, ThinLens,
};
use taffeta_core::irradiance::{DifferentialEstimator, DifferentialHit, MapGrid};
use taffeta_core::phase::{LinearGrating, RadialPhase};
use taffeta_core::snell::Side;
use taffeta_core::surface::Surface;
use taffeta_core::types::{Ray, Vec2, Vec3, lines};
use taffeta_core::{fresnel::Index, snell};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

// ---------------------------------------------------------------------------
// 1. Shape operator: analytic vs finite-difference fallback
// ---------------------------------------------------------------------------

fn assert_shape_operator_matches_fd(name: &str, geom: &dyn Geometry, x: f64, y: f64, tol: f64) {
    let z = geom
        .sag(x, y)
        .unwrap_or_else(|| panic!("{name}: sag undefined at ({x}, {y})"));
    let p = Vec3::new(x, y, z);
    let n = geom.normal(&p).unwrap_or_else(|| panic!("{name}: normal undefined"));
    let s_analytic = geom
        .shape_operator(&p)
        .unwrap_or_else(|| panic!("{name}: analytic shape_operator undefined"));
    let s_fd = shape_operator_fd(geom, &p).unwrap_or_else(|| panic!("{name}: fd shape_operator undefined"));

    // Symmetry: S == S^T
    let asym = (s_analytic - s_analytic.transpose()).norm();
    assert!(asym < 1e-13, "{name}: shape operator not symmetric (asym = {asym:.3e})");

    // Nullspace: S * n == 0
    let null_err = (s_analytic * n).norm();
    assert!(null_err < 1e-13, "{name}: S*n != 0 (err = {null_err:.3e})");

    // Agreement with central finite differences of the normal.
    let diff = (s_analytic - s_fd).norm();
    let scale = s_analytic.norm().max(1.0);
    assert!(
        diff / scale < tol,
        "{name}: analytic vs FD mismatch: diff={diff:.3e}, rel={:.3e} (tol={tol:.3e})\nanalytic={s_analytic:?}\nfd={s_fd:?}",
        diff / scale
    );
}

#[test]
fn shape_operator_analytic_matches_finite_difference_all_geometries() -> TestResult {
    let plane = Conic::plane();
    assert_eq!(plane.shape_operator(&Vec3::new(3.0, -2.0, 0.0)), Some(Matrix3::zeros()));

    let sphere = Conic::sphere(40.0)?;
    assert_shape_operator_matches_fd("sphere", &sphere, 5.0, -7.0, 1e-8);
    // Exact check for sphere: S = c (I - n n^T)
    let ps = Vec3::new(5.0, -7.0, sphere.sag(5.0, -7.0).unwrap());
    let ns = sphere.normal(&ps).unwrap();
    let expected = (Matrix3::identity() - ns * ns.transpose()) * (1.0 / 40.0);
    assert!((sphere.shape_operator(&ps).unwrap() - expected).norm() < 1e-14);

    let paraboloid = Conic::from_radius(50.0, -1.0)?;
    assert_shape_operator_matches_fd("paraboloid", &paraboloid, 6.0, 4.0, 1e-8);

    let hyperboloid = Conic::from_radius(-35.0, -2.5)?;
    assert_shape_operator_matches_fd("hyperboloid", &hyperboloid, -4.5, 5.5, 1e-8);

    let oblate = Conic::from_radius(60.0, 0.75)?;
    assert_shape_operator_matches_fd("oblate", &oblate, 4.0, -6.0, 1e-8);

    let even_asphere = Asphere::from_radius(45.0, -0.6, vec![1.2e-4, -3.5e-7, 8.0e-10])?;
    assert_shape_operator_matches_fd("even_asphere", &even_asphere, 5.5, -3.2, 1e-8);

    let odd_asphere = Asphere::from_radius(55.0, -0.3, vec![5e-5, -2e-7])?.with_odd_terms(vec![1e-3, -4e-6])?;
    assert_shape_operator_matches_fd("odd_asphere", &odd_asphere, 4.2, 3.7, 1e-7);

    let biconic = Biconic::from_radii(42.0, -0.5, 65.0, 0.4)?;
    assert_shape_operator_matches_fd("biconic", &biconic, 4.5, -5.2, 1e-8);

    let toroid = Toroidal::from_radii(48.0, 72.0, -0.4)?;
    assert_shape_operator_matches_fd("toroidal", &toroid, 3.8, -4.4, 1e-8);

    let qcon = ForbesQcon::from_radius(50.0, -0.8, 12.0, vec![0.02, -0.005, 0.001])?;
    assert_shape_operator_matches_fd("forbes_qcon", &qcon, 4.5, -3.5, 1e-7);

    let qbfs = ForbesQbfs::from_radius(45.0, 12.0, vec![0.015, 0.004, -0.002])?;
    assert_shape_operator_matches_fd("forbes_qbfs", &qbfs, -3.2, 5.1, 1e-7);

    let xy_poly = XyPolynomial::from_radius(
        50.0,
        -0.4,
        vec![
            XyTerm::new(2, 0, 2e-4),
            XyTerm::new(1, 1, -1.5e-4),
            XyTerm::new(0, 2, 3e-4),
            XyTerm::new(3, 0, 5e-6),
            XyTerm::new(2, 1, -4e-6),
            XyTerm::new(0, 4, 1e-7),
        ],
    )?;
    assert_shape_operator_matches_fd("xy_polynomial", &xy_poly, 3.5, -4.2, 1e-8);

    Ok(())
}

// ---------------------------------------------------------------------------
// 2. Generalized Coddington (Zhao & Burge IODC 2010; Kneisly 1964)
// ---------------------------------------------------------------------------

/// Independent 2×2 wavefront curvature matrix state in transverse basis `(e1, e2)`
/// with `e1 × e2 = d`.
#[derive(Debug, Clone, Copy)]
struct CoddingtonWavefront {
    /// Orthonormal transverse basis vectors perpendicular to ray direction `d`.
    e1: Vec3,
    e2: Vec3,
    /// Symmetric 2×2 wavefront curvature matrix `Q` in 1/mm (`δd = Q δp`).
    q: Matrix2<f64>,
    /// Cumulative per-ray transverse intensity ratio `I / I_0`.
    intensity_ratio: f64,
}

impl CoddingtonWavefront {
    fn collimated(d: &Vec3) -> Self {
        let (e1, e2) = taffeta_core::differential::transverse_basis(d);
        Self {
            e1,
            e2,
            q: Matrix2::zeros(),
            intensity_ratio: 1.0,
        }
    }

    fn point_source(d: &Vec3, initial_distance_mm: f64) -> Self {
        let (e1, e2) = taffeta_core::differential::transverse_basis(d);
        let k = 1.0 / initial_distance_mm;
        Self {
            e1,
            e2,
            q: Matrix2::new(k, 0.0, 0.0, k),
            intensity_ratio: 1.0 / (initial_distance_mm * initial_distance_mm),
        }
    }

    /// Free-space transfer by distance `t`: `Q' = Q (I + t Q)^{-1}`,
    /// `I' / I = 1 / |det(I + t Q)|`.
    fn transfer(&mut self, t: f64) {
        let m = Matrix2::identity() + self.q * t;
        let det = m.determinant();
        self.q *= m.try_inverse().expect("singular wavefront transfer (focus)");
        self.intensity_ratio /= det.abs();
    }

    /// Rotates `Q` into a new orthonormal transverse basis `(u1, u2)` perpendicular to `d`.
    fn rotate_basis(&mut self, u1: Vec3, u2: Vec3) {
        let r = Matrix2::new(self.e1.dot(&u1), self.e1.dot(&u2), self.e2.dot(&u1), self.e2.dot(&u2));
        self.q = r.transpose() * self.q * r;
        self.e1 = u1;
        self.e2 = u2;
    }

    /// Generalized Coddington refraction or reflection at a surface with
    /// against-ray unit normal `n` (`d_in · n < 0`) and world shape operator
    /// `s_world` (`dn = s_world · dp`).
    fn interact(&mut self, d_in: &Vec3, d_out: &Vec3, n: &Vec3, s_world: &Matrix3<f64>, n1: f64, n2: f64) {
        // Plane-of-incidence basis: s_hat ⊥ (d_in, n).
        let cross = d_in.cross(n);
        let s_hat = if cross.norm() > 1e-12 {
            cross.normalize()
        } else {
            self.e1
        };
        let p_in = d_in.cross(&s_hat).normalize();
        let p_out = d_out.cross(&s_hat).normalize();
        let t_s = s_hat;
        let t_p = n.cross(&s_hat).normalize();

        // Express incoming Q in (s_hat, p_in).
        self.rotate_basis(s_hat, p_in);

        let cos_i = -d_in.dot(n);
        let d_out_dot_n = d_out.dot(n);
        let cos_o = d_out_dot_n.abs();

        // Surface curvature matrix in (t_s, t_p).
        let c_ss = t_s.dot(&(s_world * t_s));
        let c_sp = t_s.dot(&(s_world * t_p));
        let c_pp = t_p.dot(&(s_world * t_p));
        let c_surf = Matrix2::new(c_ss, c_sp, c_sp, c_pp);

        // Projection matrices P_in = diag(1, -cos_i), P_out = diag(1, d_out · n).
        let p_in_mat = Matrix2::new(1.0, 0.0, 0.0, -cos_i);
        let p_out_inv = Matrix2::new(1.0, 0.0, 0.0, 1.0 / d_out_dot_n);

        // γ = n2 (d_out · n) - n1 (d_in · n).
        let gamma = n2 * d_out_dot_n - n1 * (-cos_i);

        let rhs = p_in_mat.transpose() * self.q * p_in_mat * n1 + c_surf * gamma;
        self.q = (p_out_inv * rhs * p_out_inv) / n2;
        self.e1 = s_hat;
        self.e2 = p_out;
        self.intensity_ratio *= cos_i / cos_o;
    }
}

fn verify_coddington_chain(
    label: &str,
    surfaces: &[Surface],
    media_n: &[f64],
    ray0: Ray,
    point_source_launch: bool,
) -> TestResult {
    let mut ray = ray0;
    let mut diff = if point_source_launch {
        RayDifferential::point_source_isotropic(&ray.direction, 1.0)
    } else {
        RayDifferential::collimated_isotropic(&ray.direction, 1.0)
    };
    let mut codd = if point_source_launch {
        CoddingtonWavefront::point_source(&ray.direction, 1.0)
    } else {
        CoddingtonWavefront::collimated(&ray.direction)
    };
    let mut first_transfer = true;
    let mut outgoing = Vec::new();

    for (idx, surf) in surfaces.iter().enumerate() {
        let n1 = media_n[idx];
        let n2 = media_n[idx + 1];
        outgoing.clear();
        let hit = surf
            .trace(&ray, 1e-9, Index::new(n1, 0.0), Index::new(n2, 0.0), &mut outgoing)?
            .ok_or_else(|| format!("{label}: missed surface {idx}"))?;
        let t = hit.global.t;
        diff.transfer(t, &ray.direction, &hit.global.normal);

        if point_source_launch && first_transfer {
            // Point source starts at t = 0 with R = t at first surface.
            codd = CoddingtonWavefront::point_source(&ray.direction, t);
            first_transfer = false;
        } else {
            codd.transfer(t);
        }

        // Check intensity law just BEFORE interaction (on the surface or transverse).
        let i_diff_before = 1.0 / diff.transverse_area(&ray.direction);
        let rel_before = (i_diff_before - codd.intensity_ratio).abs() / codd.intensity_ratio;
        assert!(
            rel_before < 1e-10,
            "{label} surface {idx} (before interact): diff={i_diff_before:.15e}, codd={:.15e}, rel={rel_before:.3e}",
            codd.intensity_ratio
        );

        let primary = outgoing.first().copied().ok_or("no primary branch")?;
        let (dn_du, dn_dv) = diff.normal_differentials(surf, &hit);
        diff.apply_branch(
            surf,
            &hit,
            &ray.direction,
            &primary.ray.direction,
            primary.kind,
            n1,
            n2,
            ray.wavelength_nm,
            &dn_du,
            &dn_dv,
        );

        // World shape operator matching hit.global.normal: S_world = R * S_local * R^T * sign.
        let s_local = surf.geometry.shape_operator(&hit.local.point).unwrap();
        let sign = if hit.local.front_face { 1.0 } else { -1.0 };
        let col = |v: Vec3| {
            surf.frame
                .to_global_direction(s_local * surf.frame.to_local_direction(v))
                * sign
        };
        let s_world = Matrix3::from_columns(&[col(Vec3::x()), col(Vec3::y()), col(Vec3::z())]);
        let n_out = if primary.kind.crosses() { n2 } else { n1 };
        codd.interact(
            &ray.direction,
            &primary.ray.direction,
            &hit.global.normal,
            &s_world,
            n1,
            n_out,
        );

        // Check intensity law immediately AFTER interaction.
        let i_diff_after = 1.0 / diff.transverse_area(&primary.ray.direction);
        let rel_after = (i_diff_after - codd.intensity_ratio).abs() / codd.intensity_ratio;
        assert!(
            rel_after < 1e-10,
            "{label} surface {idx} (after interact): diff={i_diff_after:.15e}, codd={:.15e}, rel={rel_after:.3e}",
            codd.intensity_ratio
        );

        ray = primary.ray;
    }

    // Final propagation to a tilted detector plane 25 mm downstream.
    let det_frame = Frame::from_tilts_rad(Vec3::new(0.0, 0.0, 25.0) + ray.origin, 0.12, -0.08, 0.0)?;
    let det = Surface::new(
        Arc::new(Conic::plane()),
        Arc::new(taffeta_core::interaction::PassThrough),
    )
    .with_frame(det_frame);
    outgoing.clear();
    let hit = det
        .trace(&ray, 1e-9, Index::new(1.0, 0.0), Index::new(1.0, 0.0), &mut outgoing)?
        .ok_or("missed detector")?;
    diff.transfer(hit.global.t, &ray.direction, &hit.global.normal);
    codd.transfer(hit.global.t);

    let fp = diff.project_to_detector(&det.frame, &ray.direction);
    let i_det_diff = 1.0 / fp.area();
    let cos_det = ray.direction.dot(&hit.global.normal).abs();
    let i_det_codd = codd.intensity_ratio * cos_det;
    let rel_det = (i_det_diff - i_det_codd).abs() / i_det_codd;
    assert!(
        rel_det < 1e-10,
        "{label} detector: diff={i_det_diff:.15e}, codd={i_det_codd:.15e}, rel={rel_det:.3e}"
    );
    Ok(())
}

#[test]
fn generalized_coddington_tilted_off_axis_conic_asphere_biconic() -> TestResult {
    // 1. Tilted off-axis Conic refractive doublet (sphere + hyperboloid).
    let conic_surfs = vec![
        Surface::new(
            Arc::new(Conic::from_radius(38.0, -0.4)?),
            Arc::new(Refractive::default()),
        )
        .with_frame(Frame::from_tilts_rad(Vec3::new(0.0, 0.0, 15.0), 0.15, -0.10, 0.0)?),
        Surface::new(
            Arc::new(Conic::from_radius(-52.0, -1.6)?),
            Arc::new(Refractive::default()),
        )
        .with_frame(Frame::from_tilts_rad(Vec3::new(0.0, 0.0, 24.0), -0.08, 0.12, 0.0)?),
    ];
    let ray_oblique = Ray::new(Vec3::new(4.2, -3.1, 0.0), Vec3::new(0.08, -0.06, 1.0), lines::D, 1.0)?;
    verify_coddington_chain("conic_collimated", &conic_surfs, &[1.0, 1.52, 1.0], ray_oblique, false)?;
    verify_coddington_chain("conic_point_source", &conic_surfs, &[1.0, 1.52, 1.0], ray_oblique, true)?;

    // 2. Tilted off-axis Asphere (refractive + reflective mirror).
    let asphere_surfs = vec![
        Surface::new(
            Arc::new(Asphere::from_radius(45.0, -0.7, vec![1.5e-4, -4.0e-7])?),
            Arc::new(Refractive::default()),
        )
        .with_frame(Frame::from_tilts_rad(Vec3::new(0.0, 0.0, 18.0), -0.11, 0.09, 0.0)?),
        Surface::new(
            Arc::new(Asphere::from_radius(-80.0, -1.0, vec![-8.0e-5, 2.0e-7])?),
            Arc::new(Reflective::default()),
        )
        .with_frame(Frame::from_tilts_rad(Vec3::new(0.0, 0.0, 32.0), 0.20, 0.05, 0.0)?),
    ];
    verify_coddington_chain(
        "asphere_collimated",
        &asphere_surfs,
        &[1.0, 1.62, 1.62],
        ray_oblique,
        false,
    )?;
    verify_coddington_chain(
        "asphere_point_source",
        &asphere_surfs,
        &[1.0, 1.62, 1.62],
        ray_oblique,
        true,
    )?;

    // 3. Tilted off-axis Biconic (astigmatic, non-axisymmetric!).
    let biconic_surfs = vec![
        Surface::new(
            Arc::new(Biconic::from_radii(36.0, -0.5, 58.0, 0.3)?),
            Arc::new(Refractive::default()),
        )
        .with_frame(Frame::from_tilts_rad(Vec3::new(0.0, 0.0, 16.0), 0.14, 0.11, 0.25)?),
        Surface::new(
            Arc::new(Biconic::from_radii(-64.0, 0.2, -44.0, -0.8)?),
            Arc::new(Refractive::default()),
        )
        .with_frame(Frame::from_tilts_rad(Vec3::new(0.0, 0.0, 26.0), -0.09, -0.07, -0.18)?),
    ];
    verify_coddington_chain(
        "biconic_collimated",
        &biconic_surfs,
        &[1.0, 1.58, 1.0],
        ray_oblique,
        false,
    )?;
    verify_coddington_chain(
        "biconic_point_source",
        &biconic_surfs,
        &[1.0, 1.58, 1.0],
        ray_oblique,
        true,
    )?;

    Ok(())
}

// ---------------------------------------------------------------------------
// 3. Finite-difference O(h^2) convergence table
// ---------------------------------------------------------------------------

fn trace_chain_single(surfaces: &[Surface], media_n: &[f64], mut ray: Ray) -> (Vec3, Vec3) {
    let mut outgoing = Vec::new();
    for (idx, surf) in surfaces.iter().enumerate() {
        outgoing.clear();
        let hit = surf
            .trace(
                &ray,
                1e-9,
                Index::new(media_n[idx], 0.0),
                Index::new(media_n[idx + 1], 0.0),
                &mut outgoing,
            )
            .unwrap()
            .unwrap();
        let primary = outgoing[0];
        ray = primary.ray;
        let _ = hit;
    }
    (ray.origin, ray.direction)
}

#[test]
fn finite_difference_o_h2_convergence_table() -> TestResult {
    // Chain combining tilted biconic refraction + tilted linear grating diffraction + curved mirror.
    let grating = Diffractive::ideal(
        Arc::new(LinearGrating {
            period_mm: 0.002, // 2 µm pitch
            angle_rad: 0.35,
        }),
        Side::Transmit,
        1,
    );
    let radial_diff = Diffractive::ideal(Arc::new(RadialPhase::lens(120.0, lines::D)), Side::Transmit, 1);
    let surfaces = vec![
        Surface::new(
            Arc::new(Biconic::from_radii(45.0, -0.5, 65.0, 0.2)?),
            Arc::new(Refractive::default()),
        )
        .with_frame(Frame::from_tilts_rad(Vec3::new(0.0, 0.0, 15.0), 0.12, -0.08, 0.15)?),
        Surface::new(Arc::new(Conic::plane()), Arc::new(grating)).with_frame(Frame::from_tilts_rad(
            Vec3::new(0.0, 0.0, 26.0),
            -0.05,
            0.07,
            0.0,
        )?),
        Surface::new(
            Arc::new(Asphere::from_radius(90.0, -0.3, vec![8e-5])?),
            Arc::new(radial_diff),
        )
        .with_frame(Frame::from_tilts_rad(Vec3::new(0.0, 0.0, 40.0), 0.06, 0.04, 0.0)?),
        Surface::new(
            Arc::new(Conic::plane()),
            Arc::new(taffeta_core::interaction::PassThrough),
        )
        .with_frame(Frame::from_tilts_rad(Vec3::new(0.0, 0.0, 65.0), -0.10, 0.05, 0.0)?),
    ];
    let media_n = [1.0, 1.52, 1.0, 1.0, 1.0];

    let p0 = Vec3::new(2.5, -1.8, 0.0);
    let d0 = Vec3::new(0.05, -0.04, 1.0).normalize();
    let (eu, ev) = taffeta_core::differential::transverse_basis(&d0);
    let ray0 = Ray::new(p0, d0, lines::D, 1.0)?;

    // Analytic differential trace.
    let mut diff = RayDifferential::collimated(eu, ev, &d0);
    let mut ray = ray0;
    let mut outgoing = Vec::new();
    for (idx, surf) in surfaces.iter().enumerate() {
        outgoing.clear();
        let hit = surf
            .trace(
                &ray,
                1e-9,
                Index::new(media_n[idx], 0.0),
                Index::new(media_n[idx + 1], 0.0),
                &mut outgoing,
            )?
            .unwrap();
        diff.transfer(hit.global.t, &ray.direction, &hit.global.normal);
        let primary = outgoing[0];
        let (dn_du, dn_dv) = diff.normal_differentials(surf, &hit);
        diff.apply_branch(
            surf,
            &hit,
            &ray.direction,
            &primary.ray.direction,
            primary.kind,
            media_n[idx],
            media_n[idx + 1],
            ray.wavelength_nm,
            &dn_du,
            &dn_dv,
        );
        ray = primary.ray;
    }

    let hs = [1.0_f64, 1e-1, 1e-2, 1e-3];
    let mut dp_errs = Vec::new();
    let mut dd_errs = Vec::new();
    println!("h\t\tdp_err\t\tdd_err");
    for &h in &hs {
        let r_up = Ray::new(p0 + eu * h, d0, lines::D, 1.0)?;
        let r_um = Ray::new(p0 - eu * h, d0, lines::D, 1.0)?;
        let r_vp = Ray::new(p0 + ev * h, d0, lines::D, 1.0)?;
        let r_vm = Ray::new(p0 - ev * h, d0, lines::D, 1.0)?;

        let (p_up, d_up) = trace_chain_single(&surfaces, &media_n, r_up);
        let (p_um, d_um) = trace_chain_single(&surfaces, &media_n, r_um);
        let (p_vp, d_vp) = trace_chain_single(&surfaces, &media_n, r_vp);
        let (p_vm, d_vm) = trace_chain_single(&surfaces, &media_n, r_vm);

        let fd_dp_u = (p_up - p_um) / (2.0 * h);
        let fd_dp_v = (p_vp - p_vm) / (2.0 * h);
        let fd_dd_u = (d_up - d_um) / (2.0 * h);
        let fd_dd_v = (d_vp - d_vm) / (2.0 * h);

        let dp_err = (diff.dp_du - fd_dp_u).norm().max((diff.dp_dv - fd_dp_v).norm());
        let dd_err = (diff.dd_du - fd_dd_u).norm().max((diff.dd_dv - fd_dd_v).norm());
        println!("{h:.0e}\t\t{dp_err:.3e}\t{dd_err:.3e}");
        dp_errs.push(dp_err);
        dd_errs.push(dd_err);
    }

    // Check O(h^2) slope across h = 1.0 -> 1e-1 -> 1e-2 (expect ~100x drop per decade).
    let ratio_dp_1 = dp_errs[0] / dp_errs[1];
    let ratio_dp_2 = dp_errs[1] / dp_errs[2];
    let ratio_dd_1 = dd_errs[0] / dd_errs[1];
    let ratio_dd_2 = dd_errs[1] / dd_errs[2];

    assert!(
        ratio_dp_1 > 80.0 && ratio_dp_1 < 125.0,
        "dp O(h^2) ratio1 = {ratio_dp_1}"
    );
    assert!(
        ratio_dp_2 > 80.0 && ratio_dp_2 < 125.0,
        "dp O(h^2) ratio2 = {ratio_dp_2}"
    );
    assert!(
        ratio_dd_1 > 80.0 && ratio_dd_1 < 125.0,
        "dd O(h^2) ratio1 = {ratio_dd_1}"
    );
    assert!(
        ratio_dd_2 > 80.0 && ratio_dd_2 < 125.0,
        "dd O(h^2) ratio2 = {ratio_dd_2}"
    );
    assert!(dp_errs[3] < 1e-10, "dp_err at h=1e-3 was {:.3e}", dp_errs[3]);
    assert!(dd_errs[3] < 1e-11, "dd_err at h=1e-3 was {:.3e}", dd_errs[3]);
    Ok(())
}

// ---------------------------------------------------------------------------
// 4. Cubic fold x -> x - x^3/48 (fold at x' = 8/3 ≈ 2.67 mm)
// ---------------------------------------------------------------------------

#[test]
fn cubic_fold_flags_each_folded_ray() -> TestResult {
    // Source grid on [-5.5, 5.5] x [-2.0, 2.0] mm; mapping x' = x - x^3/48, y' = y.
    // Derivative dx'/dx = 1 - x^2/16 flips sign at |x| = 4.0 (x' = ±8/3 ≈ ±2.6667 mm).
    let nx = 44_usize;
    let ny = 16_usize;
    let dx = 11.0 / nx as f64;
    let dy = 4.0 / ny as f64;
    let dir = Vec3::z();

    let mut hits = Vec::with_capacity(nx * ny);
    let mut expected_folded = 0_usize;
    let mut expected_unfolded = 0_usize;

    for iy in 0..ny {
        let y = -2.0 + (iy as f64 + 0.5) * dy;
        for ix in 0..nx {
            let x = -5.5 + (ix as f64 + 0.5) * dx;
            let x_det = x - x * x * x / 48.0;
            let dxdx = 1.0 - x * x / 16.0;

            let mut diff = RayDifferential::collimated(Vec3::new(dx, 0.0, 0.0), Vec3::new(0.0, dy, 0.0), &dir);
            // Apply Jacobian of the cubic fold map to positional differentials.
            diff.dp_du = Vec3::new(dxdx * dx, 0.0, 0.0);
            diff.dp_dv = Vec3::new(0.0, dy, 0.0);

            let fp = diff.project_to_detector(&Frame::identity(), &dir);
            let should_fold = x.abs() > 4.0;
            assert_eq!(
                fp.folded, should_fold,
                "at x={x:.3} (x_det={x_det:.3}, dxdx={dxdx:.3}), expected folded={should_fold}"
            );
            if should_fold {
                expected_folded += 1;
            } else {
                expected_unfolded += 1;
            }

            hits.push(DifferentialHit {
                hit: Vec2::new(x_det, y),
                energy: dx * dy,
                footprint: fp,
            });
        }
    }

    assert!(expected_folded > 0 && expected_unfolded > 0);

    let grid = MapGrid::new((-4.0, 4.0), (-3.0, 3.0), 80, 40)?;
    let est = DifferentialEstimator::new();
    let map = est.estimate_hits(&grid, &hits)?;

    assert!(map.folds.warn, "cubic fold must trigger fold warning");
    assert_eq!(map.folds.flipped_tubes, expected_folded);
    assert!(!map.warnings.is_empty());
    assert!(map.values.iter().all(|v| v.is_finite() && *v >= 0.0));

    // Peak irradiance sits right at the fold caustic |x'| ≈ 2.67 mm.
    let (peak_idx, _) = map.values.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)).unwrap();
    let peak_x = grid.cell_center(peak_idx % grid.nx, peak_idx / grid.nx).x.abs();
    assert!(
        (peak_x - 8.0 / 3.0).abs() < 0.35,
        "caustic peak expected near 2.67 mm, got {peak_x:.3} mm"
    );

    // Energy conservation even across the caustic!
    let total = map.energy() + map.energy_report.outside_energy;
    let rel_err = (total - map.energy_report.hit_energy).abs() / map.energy_report.hit_energy;
    assert!(rel_err < 1e-12, "cubic fold energy imbalance: rel={rel_err:.3e}");

    Ok(())
}

// ---------------------------------------------------------------------------
// 5. Energy conservation across kernels and edge cases
// ---------------------------------------------------------------------------

#[test]
fn energy_conservation_gaussian_and_epanechnikov_all_regimes() -> TestResult {
    let grid = MapGrid::new((-5.0, 5.0), (-5.0, 5.0), 50, 50)?;
    let hits = vec![
        // Interior normal footprint
        DifferentialHit {
            hit: Vec2::new(0.2, -0.3),
            energy: 1.25,
            footprint: Footprint2D {
                du: Vec2::new(0.4, 0.1),
                dv: Vec2::new(-0.05, 0.35),
                folded: false,
                valid: true,
            },
        },
        // Boundary-straddling footprint
        DifferentialHit {
            hit: Vec2::new(4.85, 4.9),
            energy: 0.8,
            footprint: Footprint2D {
                du: Vec2::new(0.6, 0.2),
                dv: Vec2::new(-0.1, 0.5),
                folded: false,
                valid: true,
            },
        },
        // Completely outside grid
        DifferentialHit {
            hit: Vec2::new(12.0, -8.0),
            energy: 0.4,
            footprint: Footprint2D {
                du: Vec2::new(0.3, 0.0),
                dv: Vec2::new(0.0, 0.3),
                folded: false,
                valid: true,
            },
        },
        // Sub-cell / focus footprint
        DifferentialHit {
            hit: Vec2::new(-1.23, 2.34),
            energy: 2.1,
            footprint: Footprint2D {
                du: Vec2::new(1e-5, 0.0),
                dv: Vec2::new(0.0, 1e-5),
                folded: false,
                valid: true,
            },
        },
        // Degenerate 1-D caustic (det == 0)
        DifferentialHit {
            hit: Vec2::new(-2.0, -1.5),
            energy: 1.7,
            footprint: Footprint2D {
                du: Vec2::new(0.5, 0.3),
                dv: Vec2::new(0.0, 0.0),
                folded: true,
                valid: true,
            },
        },
        // Huge grazing footprint (> MAX_EXPLICIT_OUTSIDE_CELLS)
        DifferentialHit {
            hit: Vec2::new(4.9, 0.0),
            energy: 0.9,
            footprint: Footprint2D {
                du: Vec2::new(20.0, 0.0),
                dv: Vec2::new(0.0, 20.0),
                folded: false,
                valid: true,
            },
        },
    ];

    for est in [DifferentialEstimator::new(), DifferentialEstimator::epanechnikov(1.5)] {
        let map = est.estimate_hits(&grid, &hits)?;
        let raster_energy: f64 = map.values.iter().sum::<f64>() * grid.cell_area();
        assert!(
            (raster_energy - map.energy()).abs() < 1e-12,
            "raster energy {raster_energy} != map.energy() {}",
            map.energy()
        );
        let accounted = map.energy() + map.energy_report.outside_energy;
        let rel = (accounted - map.energy_report.hit_energy).abs() / map.energy_report.hit_energy;
        assert!(
            rel < 1e-12,
            "kernel {:?}: energy conservation failed (rel={rel:.3e})",
            est.kernel
        );
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// 5b. ThinLens exact transport & refuse-rather-than-guess on unknown Transmitted
// ---------------------------------------------------------------------------

#[test]
fn thin_lens_matches_finite_differences_and_focuses_at_f() -> TestResult {
    // 1. Closed-form check: collimated beam through f = 50 mm at z = 0.
    let f = 50.0;
    let lens = Surface::new(Arc::new(Conic::plane()), Arc::new(ThinLens { focal_length_mm: f }));
    let mut outgoing = Vec::new();

    // On-axis ray: dp_u(z) = (1 - z/f, 0, 0), dp_v(z) = (0, 1 - z/f, 0).
    let ray_axis = Ray::new(Vec3::new(0.0, 0.0, -10.0), Vec3::z(), lines::D, 1.0)?;
    let hit = lens
        .trace(
            &ray_axis,
            1e-9,
            Index::new(1.0, 0.0),
            Index::new(1.0, 0.0),
            &mut outgoing,
        )?
        .unwrap();
    let mut diff_axis = RayDifferential::collimated(Vec3::x(), Vec3::y(), &ray_axis.direction);
    diff_axis.transfer(hit.global.t, &ray_axis.direction, &hit.global.normal);
    let (dn_u, dn_v) = diff_axis.normal_differentials(&lens, &hit);
    diff_axis.apply_branch(
        &lens,
        &hit,
        &ray_axis.direction,
        &outgoing[0].ray.direction,
        outgoing[0].kind,
        1.0,
        1.0,
        lines::D,
        &dn_u,
        &dn_v,
    );
    assert!(diff_axis.is_valid());
    assert!((diff_axis.dd_du - Vec3::new(-1.0 / f, 0.0, 0.0)).norm() < 1e-14);
    assert!((diff_axis.dd_dv - Vec3::new(0.0, -1.0 / f, 0.0)).norm() < 1e-14);

    let mut at_focus = diff_axis;
    at_focus.transfer_free(f);
    assert!(
        at_focus.dp_du.norm() < 1e-14,
        "on-axis beam must focus at z = f = 50 mm"
    );
    assert!(at_focus.dp_dv.norm() < 1e-14);

    // Off-axis collimated ray through an ideal ThinLens at x = 5 mm:
    // Both axes focus stigmatically on the focal plane z = f = 50 mm:
    // du.x(z) = 1 - z/f and dv.y(z) = 1 - z/f both flip sign across z = 50 mm.
    let ray_off = Ray::new(Vec3::new(5.0, 0.0, -10.0), Vec3::z(), lines::D, 1.0)?;
    outgoing.clear();
    let hit_off = lens
        .trace(
            &ray_off,
            1e-9,
            Index::new(1.0, 0.0),
            Index::new(1.0, 0.0),
            &mut outgoing,
        )?
        .unwrap();
    let d_out = outgoing[0].ray.direction;
    let mut diff_off = RayDifferential::collimated(Vec3::x(), Vec3::y(), &ray_off.direction);
    diff_off.transfer(hit_off.global.t, &ray_off.direction, &hit_off.global.normal);
    let (dn_u, dn_v) = diff_off.normal_differentials(&lens, &hit_off);
    diff_off.apply_branch(
        &lens,
        &hit_off,
        &ray_off.direction,
        &d_out,
        outgoing[0].kind,
        1.0,
        1.0,
        lines::D,
        &dn_u,
        &dn_v,
    );
    let fp_at_z = |z: f64| -> Footprint2D {
        let det = Surface::new(
            Arc::new(Conic::plane()),
            Arc::new(taffeta_core::interaction::PassThrough),
        )
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z)).unwrap());
        let mut out = Vec::new();
        let h = det
            .trace(
                &outgoing[0].ray,
                1e-9,
                Index::new(1.0, 0.0),
                Index::new(1.0, 0.0),
                &mut out,
            )
            .unwrap()
            .unwrap();
        let mut d_copy = diff_off;
        d_copy.transfer(h.global.t, &d_out, &h.global.normal);
        d_copy.project_to_detector(&det.frame, &d_out)
    };
    let fp_before = fp_at_z(49.0);
    let fp_exact = fp_at_z(50.0);
    let fp_after = fp_at_z(51.0);
    assert!((fp_before.du.x - 0.02).abs() < 1e-13 && (fp_before.dv.y - 0.02).abs() < 1e-13);
    assert!(fp_exact.du.norm() < 1e-13 && fp_exact.dv.norm() < 1e-13);
    assert!(fp_exact.signed_area().abs() < 1e-26);
    assert!((fp_after.du.x + 0.02).abs() < 1e-13 && (fp_after.dv.y + 0.02).abs() < 1e-13);

    // Tilted ThinLens (15 deg): astigmatic separation splits the two foci around
    // z = 50 mm, so the footprint determinant strictly changes sign across focus.
    let tilted_lens = Surface::new(Arc::new(Conic::plane()), Arc::new(ThinLens { focal_length_mm: f }))
        .with_frame(Frame::from_tilts_deg(Vec3::zeros(), 0.0, 15.0, 0.0)?);
    outgoing.clear();
    let hit_t = tilted_lens
        .trace(
            &ray_axis,
            1e-9,
            Index::new(1.0, 0.0),
            Index::new(1.0, 0.0),
            &mut outgoing,
        )?
        .unwrap();
    let d_t = outgoing[0].ray.direction;
    let mut diff_t = RayDifferential::collimated(Vec3::x(), Vec3::y(), &ray_axis.direction);
    diff_t.transfer(hit_t.global.t, &ray_axis.direction, &hit_t.global.normal);
    let (dn_u, dn_v) = diff_t.normal_differentials(&tilted_lens, &hit_t);
    diff_t.apply_branch(
        &tilted_lens,
        &hit_t,
        &ray_axis.direction,
        &d_t,
        outgoing[0].kind,
        1.0,
        1.0,
        lines::D,
        &dn_u,
        &dn_v,
    );
    // Tilted ThinLens (15 deg): foci sit at distance f / cos(15 deg) along the
    // ray (local plane z_local = f = 50 mm), where both differentials vanish and
    // reverse sign.
    let f_tilted = f / 15.0_f64.to_radians().cos();
    let mut d_at_f = diff_t;
    d_at_f.transfer_free(f_tilted);
    let mut d_post = diff_t;
    d_post.transfer_free(f_tilted + 1.0);
    // Project onto transverse plane perpendicular to d_t.
    let perp = |v: Vec3| v - d_t * v.dot(&d_t);
    assert!(perp(d_at_f.dp_du).norm() < 1e-13 && perp(d_at_f.dp_dv).norm() < 1e-13);
    assert!(perp(d_post.dp_du).dot(&perp(diff_t.dp_du)) < 0.0);
    assert!(perp(d_post.dp_dv).dot(&perp(diff_t.dp_dv)) < 0.0);

    // 2. Whole-ray central finite-difference O(h^2) check on tilted oblique ThinLens pair.
    let surfaces = vec![
        Surface::new(Arc::new(Conic::plane()), Arc::new(ThinLens { focal_length_mm: 50.0 }))
            .with_frame(Frame::from_tilts_rad(Vec3::new(0.0, 0.0, 12.0), 0.14, -0.09, 0.05)?),
        Surface::new(Arc::new(Conic::plane()), Arc::new(ThinLens { focal_length_mm: -75.0 }))
            .with_frame(Frame::from_tilts_rad(Vec3::new(0.0, 0.0, 28.0), -0.06, 0.11, -0.04)?),
        Surface::new(
            Arc::new(Conic::plane()),
            Arc::new(taffeta_core::interaction::PassThrough),
        )
        .with_frame(Frame::from_tilts_rad(Vec3::new(0.0, 0.0, 48.0), 0.05, 0.03, 0.0)?),
    ];
    let media_n = [1.0, 1.0, 1.0, 1.0];
    let p0 = Vec3::new(3.2, -2.4, 0.0);
    let d0 = Vec3::new(0.11, -0.07, 1.0).normalize();
    let (eu, ev) = taffeta_core::differential::transverse_basis(&d0);
    let ray0 = Ray::new(p0, d0, lines::D, 1.0)?;

    let mut diff = RayDifferential::collimated(eu, ev, &d0);
    let mut ray = ray0;
    for (idx, surf) in surfaces.iter().enumerate() {
        outgoing.clear();
        let h = surf
            .trace(
                &ray,
                1e-9,
                Index::new(media_n[idx], 0.0),
                Index::new(media_n[idx + 1], 0.0),
                &mut outgoing,
            )?
            .unwrap();
        diff.transfer(h.global.t, &ray.direction, &h.global.normal);
        let (dn_u, dn_v) = diff.normal_differentials(surf, &h);
        diff.apply_branch(
            surf,
            &h,
            &ray.direction,
            &outgoing[0].ray.direction,
            outgoing[0].kind,
            1.0,
            1.0,
            lines::D,
            &dn_u,
            &dn_v,
        );
        ray = outgoing[0].ray;
    }
    assert!(diff.is_valid());

    let mut dp_errs = Vec::new();
    let mut dd_errs = Vec::new();
    for h in [1e-1_f64, 1e-2, 1e-3] {
        let (p_up, d_up) = trace_chain_single(&surfaces, &media_n, Ray::new(p0 + eu * h, d0, lines::D, 1.0)?);
        let (p_um, d_um) = trace_chain_single(&surfaces, &media_n, Ray::new(p0 - eu * h, d0, lines::D, 1.0)?);
        let (p_vp, d_vp) = trace_chain_single(&surfaces, &media_n, Ray::new(p0 + ev * h, d0, lines::D, 1.0)?);
        let (p_vm, d_vm) = trace_chain_single(&surfaces, &media_n, Ray::new(p0 - ev * h, d0, lines::D, 1.0)?);
        dp_errs.push(
            (diff.dp_du - (p_up - p_um) / (2.0 * h))
                .norm()
                .max((diff.dp_dv - (p_vp - p_vm) / (2.0 * h)).norm()),
        );
        dd_errs.push(
            (diff.dd_du - (d_up - d_um) / (2.0 * h))
                .norm()
                .max((diff.dd_dv - (d_vp - d_vm) / (2.0 * h)).norm()),
        );
    }
    assert!(dp_errs[0] / dp_errs[1] > 80.0 && dp_errs[1] / dp_errs[2] > 80.0);
    assert!(dd_errs[0] / dd_errs[1] > 80.0 && dd_errs[1] / dd_errs[2] > 80.0);
    assert!(dp_errs[2] < 1e-9 && dd_errs[2] < 1e-10);
    Ok(())
}

/// Custom unknown interaction that emits `BranchKind::Transmitted` with a
/// deflected direction (not a `ThinLens`). Differential transport must refuse
/// and mark the differential invalid rather than silently passing it through.
#[derive(Debug)]
struct UnknownDeflector;

impl Interaction for UnknownDeflector {
    fn interact(&self, ctx: &Context<'_>, out: &mut Vec<Branch>) {
        let deflected = (ctx.direction + Vec3::new(0.1, 0.0, 0.0)).normalize();
        out.push(Branch::new(deflected, 1.0, BranchKind::Transmitted));
    }

    fn paraxial_power(&self, _c: f64, _n1: f64, _n2: f64, _w: f64) -> f64 {
        0.0
    }

    fn kind(&self) -> InteractionKind {
        InteractionKind::PassThrough
    }
}

#[test]
fn unknown_direction_changing_transmitted_branch_marks_differential_invalid() -> TestResult {
    let surf = Surface::new(Arc::new(Conic::plane()), Arc::new(UnknownDeflector));
    let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), lines::D, 1.0)?;
    let mut outgoing = Vec::new();
    let hit = surf
        .trace(&ray, 1e-9, Index::new(1.0, 0.0), Index::new(1.0, 0.0), &mut outgoing)?
        .unwrap();

    let mut diff = RayDifferential::collimated(Vec3::x(), Vec3::y(), &ray.direction);
    diff.transfer(hit.global.t, &ray.direction, &hit.global.normal);
    let (dn_u, dn_v) = diff.normal_differentials(&surf, &hit);
    diff.apply_branch(
        &surf,
        &hit,
        &ray.direction,
        &outgoing[0].ray.direction,
        outgoing[0].kind,
        1.0,
        1.0,
        lines::D,
        &dn_u,
        &dn_v,
    );
    assert!(
        !diff.is_valid(),
        "unknown direction-changing Transmitted branch must invalidate differential"
    );

    let fp = diff.project_to_detector(&Frame::identity(), &outgoing[0].ray.direction);
    assert!(!fp.valid);

    let grid = MapGrid::new((-2.0, 2.0), (-2.0, 2.0), 16, 16)?;
    let hits = vec![
        DifferentialHit {
            hit: Vec2::new(0.0, 0.0),
            energy: 0.75,
            footprint: fp,
        },
        DifferentialHit {
            hit: Vec2::new(0.5, 0.5),
            energy: 0.25,
            footprint: Footprint2D {
                du: Vec2::new(0.3, 0.0),
                dv: Vec2::new(0.0, 0.3),
                folded: false,
                valid: true,
            },
        },
    ];
    let map = DifferentialEstimator::new().estimate_hits(&grid, &hits)?;
    assert_eq!(map.energy_report.invalid_rays, 1);
    assert!((map.energy_report.invalid_energy - 0.75).abs() < 1e-12);
    assert!((map.energy() - 0.25).abs() < 1e-12);
    assert!(
        (map.energy() + map.energy_report.outside_energy + map.energy_report.invalid_energy
            - map.energy_report.hit_energy)
            .abs()
            < 1e-12
    );
    assert!(!map.warnings.is_empty());
    Ok(())
}

// ---------------------------------------------------------------------------
// 6. Reduced (6-f64) vs Full (12-f64) representation benchmark
// ---------------------------------------------------------------------------

#[test]
#[ignore = "release benchmark for reduced vs full differential representation"]
fn bench_reduced_vs_full_representation() {
    let n_rays = 200_000_usize;
    let bounces = 20_usize;
    let d = Vec3::new(0.5, 0.1, 0.86).normalize();
    let n_plane = Vec3::new(0.0, 0.0, -1.0);
    let zero = Vec3::zeros();

    let mut reduced_ms = Vec::new();
    let mut full_ms = Vec::new();

    for _run in 0..10 {
        // Interleaved A: Reduced collimated on planar waveguide bounces (stays Collimated).
        let t0 = Instant::now();
        let mut acc_r = 0.0_f64;
        for i in 0..n_rays {
            let launch = ReducedDifferential::Collimated {
                dp_du: Vec3::new(0.1 + (i & 7) as f64 * 1e-4, 0.0, 0.0),
                dp_dv: Vec3::new(0.0, 0.1, 0.0),
            };
            let mut diff = launch.into_differential(&d);
            let mut dir = d;
            for _ in 0..bounces {
                diff.transfer(2.5, &dir, &n_plane);
                diff.reflect(&dir, &n_plane, &zero, &zero);
                dir = snell::reflect(&dir, &n_plane);
            }
            debug_assert_eq!(diff.kind(), DifferentialKind::Collimated);
            acc_r += diff.dp_du.x;
        }
        let dt_r = t0.elapsed().as_secs_f64() * 1e3;
        std::hint::black_box(acc_r);
        reduced_ms.push(dt_r);

        // Interleaved B: Unbranched always-full 12-f64 on the same bounces.
        let t1 = Instant::now();
        let mut acc_f = 0.0_f64;
        for i in 0..n_rays {
            let mut diff = RayDifferential::full(
                Vec3::new(0.1 + (i & 7) as f64 * 1e-4, 0.0, 0.0),
                Vec3::new(0.0, 0.1, 0.0),
                Vec3::zeros(),
                Vec3::zeros(),
                &d,
            );
            let mut dir = d;
            for _ in 0..bounces {
                diff.transfer_full_unbranched(2.5, &dir, &n_plane);
                diff.reflect(&dir, &n_plane, &zero, &zero);
                dir = snell::reflect(&dir, &n_plane);
            }
            acc_f += diff.dp_du.x;
        }
        let dt_f = t1.elapsed().as_secs_f64() * 1e3;
        std::hint::black_box(acc_f);
        full_ms.push(dt_f);
    }

    reduced_ms.sort_by(f64::total_cmp);
    full_ms.sort_by(f64::total_cmp);
    let med_r = 0.5 * (reduced_ms[4] + reduced_ms[5]);
    let med_f = 0.5 * (full_ms[4] + full_ms[5]);
    println!(
        "L4_REPR_BENCH planar_20bounces n={n_rays}: reduced_median={med_r:.2}ms [{:.2}..{:.2}] full_median={med_f:.2}ms [{:.2}..{:.2}] speedup={:.2}x",
        reduced_ms[0],
        reduced_ms[9],
        full_ms[0],
        full_ms[9],
        med_f / med_r
    );
}
