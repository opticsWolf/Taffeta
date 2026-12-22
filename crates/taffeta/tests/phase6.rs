//! Phase 6: roof‑prism erectors, prism optics, illumination and auxiliary
//! generators — each verified by traced rays, not by construction alone.

use std::sync::Arc;

use taffeta::catalogue::{Built, Erector, build};
use taffeta::roof_systems::{abbe_koenig, schmidt_pechan};
use taffeta_core::interaction::Absorbing;
use taffeta_core::material::Vacuum;
use taffeta_core::{Aperture, Conic, Frame, Ray, Surface, Vec3};
use taffeta_materials::presets::presets;
use taffeta_waveguide::{Scene, SceneSurface, TraceConfig, Tracer};

fn catalogue() -> taffeta_core::material::MaterialLibrary {
    presets()
}

/// Traces one ray through a scene into a detector placed downstream and returns
/// the highest‑energy (primary) hit's point and direction. `facing` is the
/// direction the beam leaves in, for orienting the detector.
fn traced_hit(scene: &mut Scene, origin: Vec3, direction: Vec3, detector_point: Vec3, facing: Vec3) -> (Vec3, Vec3) {
    scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::looking_along(detector_point, -facing).unwrap_or_else(|e| panic!("{e}")))
                .with_aperture(Aperture::circular(40.0)),
            Arc::new(Vacuum),
            Arc::new(Vacuum),
        )
        .detector()
        .named("detector"),
    );
    let mut config = TraceConfig::deterministic();
    config.max_paths = 64;
    config.energy_cutoff = 1e-12;
    config.max_depth = 16;
    let ray = Ray::new(origin, direction, 587.5618, 1.0).unwrap_or_else(|e| panic!("{e}"));
    let traced = Tracer::new(scene, &config)
        .trace_one(&ray, 1)
        .unwrap_or_else(|e| panic!("{e}"));
    let hit = traced
        .detector_hits
        .iter()
        .max_by(|a, b| a.energy.partial_cmp(&b.energy).unwrap_or(core::cmp::Ordering::Equal))
        .unwrap_or_else(|| panic!("no detector hit in {} paths", traced.paths.len()));
    (hit.point, hit.direction)
}

/// Four rays through a straight‑through erector (beam in along +y): the exit
/// direction must be +y again, and both transverse offsets must invert — the
/// signature of an erecting system (a plain Keplerian train would keep the
/// objective's inversion; a mirror would flip only one axis).
fn assert_erects(scene: &mut Scene, detector_point: Vec3, x_pair: (f64, f64), z_pair: (f64, f64), what: &str) {
    let up = Vec3::new(0.0, 1.0, 0.0);
    let mut hit = |x: f64, z: f64| {
        let (point, dir) = traced_hit(scene, Vec3::new(x, -10.0, z), up, detector_point, up);
        assert!(
            dir.y > 0.999,
            "{what}: exit direction {dir:?} for input ({x}, {z}), expected +y (straight through)"
        );
        point
    };
    let dx_in = x_pair.1 - x_pair.0;
    let dx_out = hit(x_pair.1, z_pair.0).x - hit(x_pair.0, z_pair.0).x;
    assert!(
        (dx_out + dx_in).abs() < 0.35,
        "{what}: in-plane offset {dx_out} for input offset {dx_in}, expected inverted"
    );
    let dz_in = z_pair.1 - z_pair.0;
    let dz_out = hit(0.5 * (x_pair.0 + x_pair.1), z_pair.1).z - hit(0.5 * (x_pair.0 + x_pair.1), z_pair.0).z;
    assert!(
        (dz_out + dz_in).abs() < 0.35,
        "{what}: out-of-plane offset {dz_out} for input offset {dz_in}, expected inverted (the roof)"
    );
}

#[test]
fn schmidt_pechan_erects_both_axes_and_stays_straight() {
    let cat = catalogue();
    let (mut assembly, glass_path) = schmidt_pechan(&cat, 30.0).unwrap_or_else(|e| panic!("{e}"));
    assert!(glass_path > 60.0 && glass_path < 110.0, "glass path {glass_path} mm");
    // Pechan entrance (width 30) usable x ≈ 14.5..18 around the 15 mm centre.
    assert_erects(
        &mut assembly.scene,
        Vec3::new(-21.0, 100.0, 0.0),
        (15.0, 16.0),
        (-2.0, 2.0),
        "Schmidt-Pechan",
    );
}

#[test]
fn abbe_koenig_erects_both_axes_and_stays_straight() {
    let cat = catalogue();
    let (mut assembly, _path) = abbe_koenig(&cat, 30.0).unwrap_or_else(|e| panic!("{e}"));
    assert_erects(
        &mut assembly.scene,
        Vec3::new(-17.0, 90.0, 0.0),
        (12.0, 18.0),
        (-2.0, 2.0),
        "Abbe-König",
    );
}

#[test]
fn instruments_report_the_erector_focus_shift_and_apply_it() {
    let cat = catalogue();
    let Built::Instrument(roof) = build("binocular.roof-8x42", &cat).unwrap_or_else(|e| panic!("{e}")) else {
        panic!("the roof binocular must build an instrument");
    };
    assert!(matches!(roof.erector, Erector::SchmidtPechan { .. }));
    let n = cat.get("N-BK7").unwrap_or_else(|| panic!("N-BK7 missing")).n(587.5618);
    let expected = roof.erector.glass_path_mm() * (1.0 - 1.0 / n);
    assert!(
        (roof.focus_shift_mm - expected).abs() < 1e-9,
        "focus shift {} mm, expected t(1-1/n) = {expected} mm from glass path {} mm",
        roof.focus_shift_mm,
        roof.erector.glass_path_mm()
    );
    assert!(
        roof.focus_shift_mm > 10.0,
        "a Schmidt-Pechan path must pull the focus measurably: {} mm",
        roof.focus_shift_mm
    );
    // The Porro barrel's shift is the two-leg glass path, also applied.
    let Built::Instrument(porro) = build("binocular.porro-8x42", &cat).unwrap_or_else(|e| panic!("{e}")) else {
        panic!("the Porro binocular must build an instrument");
    };
    let expected_porro = 2.0 * 0.6 * 42.0 * (1.0 - 1.0 / n);
    assert!(
        (porro.focus_shift_mm - expected_porro).abs() < 1e-9,
        "Porro focus shift {} mm, expected {expected_porro} mm",
        porro.focus_shift_mm
    );
}

/// Traces a ray and returns the primary detector hit grouped by detector
/// surface id: (surface, point, direction, energy) with the highest energy
/// per detector. Detectors are pushed in order by the caller first.
fn traced_hits_by_detector(raw: &taffeta_waveguide::TraceResult) -> Vec<(usize, f64)> {
    let mut best: Vec<(usize, f64)> = Vec::new();
    for hit in &raw.detector_hits {
        match best.iter_mut().find(|(id, _)| *id == hit.surface) {
            Some((_, energy)) if *energy >= hit.energy => {}
            Some((_, energy)) => *energy = hit.energy,
            None => best.push((hit.surface, hit.energy)),
        }
    }
    best
}

fn trace_config_dense() -> TraceConfig {
    let mut config = TraceConfig::deterministic();
    config.max_paths = 64;
    config.energy_cutoff = 1e-12;
    config.max_depth = 16;
    config
}

fn push_detector(scene: &mut Scene, point: Vec3, facing: Vec3, radius: f64) -> usize {
    scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::looking_along(point, -facing).unwrap_or_else(|e| panic!("{e}")))
                .with_aperture(Aperture::circular(radius)),
            Arc::new(Vacuum),
            Arc::new(Vacuum),
        )
        .detector()
        .named("detector"),
    )
}

#[test]
fn pechan_deviates_45_degrees_by_two_reflections() {
    let cat = catalogue();
    let Built::Prism(mut prism) = build("prism.pechan.n-bk7-30", &cat).unwrap_or_else(|e| panic!("{e}")) else {
        panic!("the Pechan entry must build a prism");
    };
    // Central ray: in along +y at x = 15 (width 30), out at 45° toward −x.
    let out_dir = Vec3::new(-std::f64::consts::FRAC_1_SQRT_2, std::f64::consts::FRAC_1_SQRT_2, 0.0);
    let q0 = Vec3::new(3.94, 34.18, 0.0);
    let (_point, dir) = traced_hit(
        &mut prism.scene,
        Vec3::new(15.0, -10.0, 1.5),
        Vec3::new(0.0, 1.0, 0.0),
        q0 + out_dir * 40.0,
        out_dir,
    );
    assert!(
        dir.dot(&out_dir) > 0.999,
        "Pechan exit direction {dir:?}, expected 45° toward −x"
    );
}

#[test]
fn bauernfeind_deviation_is_constant_at_45_degrees() {
    let cat = catalogue();
    let Built::Prism(mut prism) = build("prism.bauernfeind.n-bk7-25", &cat).unwrap_or_else(|e| panic!("{e}")) else {
        panic!("the Bauernfeind entry must build a prism");
    };
    for theta_deg in [-2.0_f64, 0.0, 2.0] {
        let theta = theta_deg.to_radians();
        let dir_in = Vec3::new(theta.sin(), theta.cos(), 0.0);
        // Rotating dir_in by −45° in the bend plane.
        let expected = Vec3::new(
            dir_in.x * std::f64::consts::FRAC_1_SQRT_2 - dir_in.y * std::f64::consts::FRAC_1_SQRT_2,
            dir_in.x * std::f64::consts::FRAC_1_SQRT_2 + dir_in.y * std::f64::consts::FRAC_1_SQRT_2,
            0.0,
        );
        // Launch so every ray enters the bottom face at x = 13 (within the
        // prism's acceptance on both reflecting faces).
        let origin = Vec3::new(13.0 - 8.0 * theta.tan(), -8.0, 0.0);
        let (_point, dir) = traced_hit(
            &mut prism.scene,
            origin,
            dir_in,
            Vec3::new(12.5, 17.0, 0.0) + expected * 30.0,
            expected,
        );
        assert!(
            dir.dot(&expected) > 0.999,
            "θ={theta_deg}°: Bauernfeind exit {dir:?}, expected constant 45° deviation {expected:?}"
        );
    }
}

#[test]
fn rhomboid_displaces_the_beam_without_deviating_it() {
    let cat = catalogue();
    let Built::Prism(mut prism) = build("prism.rhomboid.n-bk7-30x14", &cat).unwrap_or_else(|e| panic!("{e}")) else {
        panic!("the rhomboid entry must build a prism");
    };
    let mut displacements = Vec::new();
    for y0 in [5.0, 9.0] {
        let (point, dir) = traced_hit(
            &mut prism.scene,
            Vec3::new(-10.0, y0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(70.0, y0 + 19.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        assert!(dir.x > 0.999, "rhomboid exit direction {dir:?}, expected +x");
        displacements.push(point.y - y0);
    }
    assert!(
        (displacements[0] - displacements[1]).abs() < 0.05 && displacements[0] > 15.0,
        "rhomboid displacements {displacements:?} mm must be equal and substantial"
    );
}

#[test]
fn corner_cube_retro_reflects_axial_and_oblique_rays() {
    let cat = catalogue();
    let mut cube = taffeta::prism_optics::corner_cube(&cat, 25.0).unwrap_or_else(|e| panic!("{e}"));
    let centroid = Vec3::new(25.0 / 3.0, 25.0 / 3.0, 25.0 / 3.0);
    let u = Vec3::new(1.0, -1.0, 0.0) / std::f64::consts::SQRT_2;
    let v = Vec3::new(1.0, 1.0, -2.0) / 6.0_f64.sqrt();
    let axial = Vec3::new(-1.0, -1.0, -1.0) / 3.0_f64.sqrt();
    let rotate = |dir: Vec3, axis: Vec3, angle: f64| -> Vec3 {
        let (s, c) = angle.sin_cos();
        dir * c + axis.cross(&dir) * s + axis * axis.dot(&dir) * (1.0 - c)
    };
    for (label, dir) in [
        ("axial", axial),
        ("oblique 10°", rotate(axial, u, 10.0_f64.to_radians())),
        ("oblique −8°", rotate(axial, v, -8.0_f64.to_radians())),
    ] {
        let entry_point = centroid + u * 1.5 - v * 1.0;
        let origin = entry_point - dir * 8.0;
        let (point, out_dir) = traced_hit(&mut cube.scene, origin, dir, centroid - dir * 35.0, -dir);
        let _ = point;
        assert!(
            out_dir.dot(&dir) < -0.999,
            "{label}: corner-cube exit {out_dir:?}, expected antiparallel to entrance {dir:?}"
        );
    }
}

fn cube_with_detectors(id: &str, cat: &taffeta_core::material::MaterialLibrary) -> (Scene, usize, usize) {
    let Built::PrismAssembly(mut assembly) = build(id, cat).unwrap_or_else(|e| panic!("{e}")) else {
        panic!("{id} must build a prism assembly");
    };
    // Through detector above the second prism's top face (y = 25), reflected
    // detector beyond the first prism's side face (x = 0).
    let through = push_detector(
        &mut assembly.scene,
        Vec3::new(12.5, 55.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        14.0,
    );
    let reflected = push_detector(
        &mut assembly.scene,
        Vec3::new(-30.0, 12.5, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        14.0,
    );
    (assembly.scene, through, reflected)
}

#[test]
fn beamsplitter_cube_splits_about_half_and_half() {
    let cat = catalogue();
    let (scene, through_id, reflected_id) = cube_with_detectors("optics.beamsplitter-cube.n-bk7-25", &cat);
    let ray = Ray::new(Vec3::new(12.5, -10.0, 0.0), Vec3::new(0.0, 1.0, 0.0), 587.5618, 1.0)
        .unwrap_or_else(|e| panic!("{e}"));
    let traced = Tracer::new(&scene, &trace_config_dense())
        .trace_one(&ray, 1)
        .unwrap_or_else(|e| panic!("{e}"));
    let hits = traced_hits_by_detector(&traced);
    let energy = |id: usize| hits.iter().find(|(surface, _)| *surface == id).map_or(0.0, |(_, e)| *e);
    let (t, r) = (energy(through_id), energy(reflected_id));
    let fraction = r / (r + t);
    assert!(
        (0.35..0.65).contains(&fraction),
        "beamsplitter reflected fraction {fraction} (R={r}, T={t}), expected near 1/2"
    );
}

#[test]
fn pbs_cube_extinguishes_p_in_reflection_and_s_in_transmission() {
    let cat = catalogue();
    let (mut scene, through_id, reflected_id) = cube_with_detectors("optics.pbs-cube.n-bk7-25", &cat);
    let ray = Ray::new(Vec3::new(12.5, -10.0, 0.0), Vec3::new(0.0, 1.0, 0.0), 587.5618, 1.0)
        .unwrap_or_else(|e| panic!("{e}"));
    let config = trace_config_dense();
    let tracer = Tracer::new(&scene, &config);
    // Beam along +y, incidence plane xy at the cement: s is z, p is x.
    let s_in = taffeta_core::polarization::as_complex(&Vec3::z());
    let p_in = taffeta_core::polarization::as_complex(&Vec3::x());
    let fraction = |input: &taffeta_core::polarization::ComplexField| -> f64 {
        let result = tracer
            .trace_one_polarized_field(&ray, input, 0)
            .unwrap_or_else(|e| panic!("{e}"));
        let hits = traced_hits_by_detector(&result.trace);
        let energy = |id: usize| hits.iter().find(|(surface, _)| *surface == id).map_or(0.0, |(_, e)| *e);
        let (t, r) = (energy(through_id), energy(reflected_id));
        r / (r + t)
    };
    let r_s = fraction(&s_in);
    let r_p = fraction(&p_in);
    assert!(
        r_s > 0.75,
        "PBS s-polarization reflected fraction {r_s}, expected ≳0.8 (Ts small)"
    );
    assert!(
        r_p < 0.35,
        "PBS p-polarization reflected fraction {r_p}, expected ≲0.2 (Tp large)"
    );
    assert!(r_s - r_p > 0.5, "PBS extinction gap {} too small", r_s - r_p);
    let _ = &mut scene;
}
