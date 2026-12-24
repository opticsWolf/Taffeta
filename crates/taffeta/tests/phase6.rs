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
    // The stack is lossless and the cement is one interface, so the two primary
    // beams carry everything the entrance and exit faces let through.
    assert!(traced.closes(1e-12), "ledger open by {}", traced.imbalance());
    let n = cat.get("N-BK7").unwrap_or_else(|| panic!("N-BK7 missing")).n(587.5618);
    let face = 1.0 - ((n - 1.0) / (n + 1.0)).powi(2);
    assert!(
        (r + t - face * face).abs() < 1e-9,
        "R + T = {}, expected {}",
        r + t,
        face * face
    );
}

#[test]
fn cemented_cubes_share_one_interface() {
    let cat = catalogue();
    for (id, name, glass) in [
        ("optics.beamsplitter-cube.n-bk7-25", "beamsplitter", "N-BK7"),
        ("optics.pbs-cube.n-sf11-25", "polarizing-beamsplitter", "N-SF11"),
    ] {
        let Built::PrismAssembly(assembly) = build(id, &cat).unwrap_or_else(|e| panic!("{e}")) else {
            panic!("{id} must build a prism assembly");
        };
        assert_eq!(assembly.scene.len(), 9, "{id}");
        let label = format!("{name}.cement");
        let cement: Vec<usize> = (0..assembly.scene.len())
            .filter(|&i| assembly.scene.surfaces()[i].name.as_deref() == Some(label.as_str()))
            .collect();
        assert_eq!(cement, [1], "{id}");
        let surface = &assembly.scene.surfaces()[1];
        assert_eq!((surface.front.name(), surface.back.name()), (glass, glass));
        let ids: Vec<_> = assembly.parts.iter().map(|p| (p.faces.clone(), p.ends)).collect();
        assert_eq!(ids, [(vec![0, 1, 2], [3, 4]), (vec![5, 6], [7, 8])], "{id}");
    }
}

#[test]
fn pbs_cube_extinguishes_p_in_reflection_and_s_in_transmission() {
    let cat = catalogue();
    let (mut scene, through_id, reflected_id) = cube_with_detectors("optics.pbs-cube.n-sf11-25", &cat);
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
    // MacNeille spec at the design wavelength: Rs > 0.98 (s reflected fraction
    // of the delivered energy) and Tp > 0.95 (p transmitted fraction).
    assert!(
        r_s > 0.98,
        "PBS s-polarization reflected fraction {r_s}, expected > 0.98 (Rs spec)"
    );
    assert!(
        r_p < 0.05,
        "PBS p-polarization reflected fraction {r_p}, expected < 0.05 (Tp > 0.95 spec)"
    );
    assert!(r_s - r_p > 0.9, "PBS extinction gap {} too small", r_s - r_p);
    let _ = &mut scene;
}

/// Throws a deterministic cone of rays from `origin` (half‑angle `max_deg`) and
/// returns (total delivered energy, exit polar angles in degrees, hit points,
/// rays launched, input RMS polar angle in degrees).
fn throw_cone(
    scene: &mut Scene,
    origin: Vec3,
    max_deg: f64,
    detector_point: Vec3,
) -> (f64, Vec<f64>, Vec<Vec3>, Vec<f64>, usize, f64) {
    push_detector(scene, detector_point, Vec3::new(0.0, 0.0, 1.0), 30.0);
    let config = trace_config_dense();
    let tracer = Tracer::new(scene, &config);
    let mut energy = 0.0;
    let mut angles = Vec::new();
    let mut points = Vec::new();
    let mut energies = Vec::new();
    let mut dirs: Vec<(f64, f64)> = vec![(0.0, 0.0)];
    for ring in [0.15, 0.3, 0.45, 0.6, 0.75, 0.9, 1.0] {
        for k in 0..16 {
            let az = f64::from(k) * std::f64::consts::FRAC_PI_8 + ring;
            dirs.push((ring * max_deg.to_radians(), az));
        }
    }
    let launched = dirs.len();
    let rms_in = (dirs.iter().map(|(polar, _)| polar.to_degrees().powi(2)).sum::<f64>() / launched as f64).sqrt();
    for (polar, az) in dirs {
        let dir = Vec3::new(polar.sin() * az.cos(), polar.sin() * az.sin(), polar.cos());
        let ray = Ray::new(origin, dir, 587.5618, 1.0).unwrap_or_else(|e| panic!("{e}"));
        let traced = tracer.trace_one(&ray, 1).unwrap_or_else(|e| panic!("{e}"));
        for hit in &traced.detector_hits {
            energy += hit.energy;
            let polar_out = hit.direction.z.clamp(-1.0, 1.0).acos().to_degrees();
            angles.push(polar_out);
            points.push(hit.point);
            energies.push(hit.energy);
        }
    }
    (energy, angles, points, energies, launched, rms_in)
}

/// Exit-face coverage: the least-illuminated of a `bins`×`bins` grid over
/// `[−half, half]²` (energy-weighted, so ghost branches cannot fill a dark
/// bin) relative to the mean — 1 is perfectly uniform, 0 has a dark bin.
fn bin_coverage(points: &[Vec3], energies: &[f64], half: f64, bins: usize) -> f64 {
    let mut sums = vec![0.0_f64; bins * bins];
    for (point, energy) in points.iter().zip(energies) {
        let ix = ((point.x + half) / (2.0 * half) * bins as f64) as i32;
        let iy = ((point.y + half) / (2.0 * half) * bins as f64) as i32;
        if (0..bins as i32).contains(&ix) && (0..bins as i32).contains(&iy) {
            sums[iy as usize * bins + ix as usize] += energy;
        }
    }
    let mean = sums.iter().sum::<f64>() / sums.len() as f64;
    if mean <= 0.0 {
        return 0.0;
    }
    sums.iter().copied().fold(f64::INFINITY, f64::min) / mean
}

#[test]
fn homogenizer_rod_uniformity_improves_with_length_at_preserved_etendue() {
    let cat = catalogue();
    let square = taffeta::illumination::RodSection::Square { side_mm: 10.0 };
    // Uniformity: an off-axis point source with a 12° cone. In the short rod
    // no ray reaches a wall (direct disc radius ~4 mm at the exit), so the
    // corners are dark; the long rod's bounces fill the face. Coverage is the
    // least bin over the mean.
    let mut coverages = Vec::new();
    for length in [15.0_f64, 120.0] {
        let mut rod = taffeta::illumination::homogenizing_rod(&cat, square, length).unwrap_or_else(|e| panic!("{e}"));
        let origin = Vec3::new(1.5, -1.0, -length / 2.0 - 3.0);
        let (_e, _a, points, energies, _n, _rms) =
            throw_cone(&mut rod.scene, origin, 12.0, Vec3::new(0.0, 0.0, length / 2.0 + 2.0));
        coverages.push(bin_coverage(&points, &energies, 5.0, 4));
    }
    assert!(
        coverages[1] > 0.3 && coverages[1] > 2.5 * coverages[0],
        "exit-face coverage short {:.2} vs long {:.2} (long rod must fill the corners)",
        coverages[0],
        coverages[1]
    );
    // Étendue and loss: a 38° cone into the long rod exits with its angles
    // preserved (straight-rod TIR flips signs, not magnitudes) and ~no loss.
    let mut rod = taffeta::illumination::homogenizing_rod(&cat, square, 120.0).unwrap_or_else(|e| panic!("{e}"));
    let (energy, angles, _points, _energies, launched, _rms_in) = throw_cone(
        &mut rod.scene,
        Vec3::new(0.0, 0.0, -63.0),
        38.0,
        Vec3::new(0.0, 0.0, 62.0),
    );
    let max_angle = angles.iter().copied().fold(0.0_f64, f64::max);
    assert!(
        max_angle > 30.0 && max_angle < 42.0,
        "long rod max exit angle {max_angle}°, expected preserved near the 38° input cone"
    );
    assert!(
        energy > 0.8 * launched as f64,
        "rod throughput energy {energy:.1} of {launched} rays (TIR walls should be near-lossless)"
    );
}

#[test]
fn tapered_pipe_obeys_the_etendue_law() {
    let cat = catalogue();
    let mut pipe = taffeta::illumination::tapered_light_pipe(&cat, 10.0, 20.0, 100.0).unwrap_or_else(|e| panic!("{e}"));
    let (energy, angles, _points, _energies, launched, rms_in) = throw_cone(
        &mut pipe.scene,
        Vec3::new(0.0, 0.0, -3.0),
        25.0,
        Vec3::new(0.0, 0.0, 105.0),
    );
    let rms_out = (angles.iter().map(|a| a * a).sum::<f64>() / angles.len() as f64).sqrt();
    // A_in sin²θ_in = A_out sin²θ_out with area ratio 4: RMS angles halve.
    assert!(
        rms_out < 0.7 * rms_in,
        "taper RMS exit angle {rms_out:.1}° vs input {rms_in:.1}° (expected ≈ half at 4× area)"
    );
    assert!(
        energy > 0.8 * launched as f64,
        "taper throughput energy {energy:.1} of {launched} rays (TIR walls)"
    );
}

#[test]
fn mirror_tunnel_preserves_direction_losslessly() {
    let cat = catalogue();
    let _ = &cat;
    let mut tunnel = taffeta::illumination::hollow_mirror_tunnel(20.0, 60.0).unwrap_or_else(|e| panic!("{e}"));
    push_detector(
        &mut tunnel.scene,
        Vec3::new(0.0, 0.0, 70.0),
        Vec3::new(0.0, 0.0, 1.0),
        25.0,
    );
    let config = trace_config_dense();
    let tracer = Tracer::new(&tunnel.scene, &config);
    let mut delivered = 0.0;
    for (x0, theta_deg) in [(0.0_f64, 20.0_f64), (5.0, -15.0), (-6.0, 25.0)] {
        let theta = theta_deg.to_radians();
        let dir = Vec3::new(theta.sin(), 0.0, theta.cos());
        let ray = Ray::new(Vec3::new(x0, 0.0, -5.0), dir, 587.5618, 1.0).unwrap_or_else(|e| panic!("{e}"));
        let traced = tracer.trace_one(&ray, 1).unwrap_or_else(|e| panic!("{e}"));
        let hit = traced
            .detector_hits
            .iter()
            .max_by(|a, b| a.energy.partial_cmp(&b.energy).unwrap_or(core::cmp::Ordering::Equal))
            .unwrap_or_else(|| panic!("tunnel ray ({x0}, {theta_deg}°) never reached the exit"));
        // Each wall bounce flips the x-component's sign; the angle's magnitude
        // (and the lossless throughput) is what a parallel-wall guide preserves.
        assert!(
            (hit.direction.x.abs() - dir.x.abs()).abs() < 0.01
                && (hit.direction.z - dir.z).abs() < 0.01
                && hit.direction.y.abs() < 0.01,
            "tunnel ray ({x0}, {theta_deg}°): exit {} must preserve |angle| of {dir}",
            hit.direction
        );
        delivered += hit.energy;
    }
    assert!(
        delivered > 2.9,
        "mirror tunnel delivered energy {delivered:.3} of 3 (mirror walls R=1)"
    );
}

#[test]
fn fly_eye_lenslets_focus_collimated_rays_to_their_focal_spots() {
    let cat = catalogue();
    let mut fly = taffeta::illumination::fly_eye_homogenizer(&cat, 3, 6.0).unwrap_or_else(|e| panic!("{e}"));
    // Detector at the lenslets' back focal plane: thickness + BFL (f − t/n).
    let n = cat.get("N-BK7").unwrap_or_else(|| panic!("N-BK7 missing")).n(587.5618);
    let focal_z = fly.lenslet_thickness_mm + fly.lenslet_focal_mm - fly.lenslet_thickness_mm / n;
    push_detector(
        &mut fly.scene,
        Vec3::new(0.0, 0.0, focal_z),
        Vec3::new(0.0, 0.0, 1.0),
        30.0,
    );
    let config = trace_config_dense();
    let tracer = Tracer::new(&fly.scene, &config);
    let mut worst = 0.0_f64;
    let mut delivered = 0.0;
    for (cx, cy) in [(0.0_f64, 0.0_f64), (6.0, -6.0), (-6.0, 6.0)] {
        for (ox, oy) in [(0.4_f64, 0.3_f64), (2.0, 0.0), (-1.5, 1.5)] {
            let ray = Ray::new(
                Vec3::new(cx + ox, cy + oy, -5.0),
                Vec3::new(0.0, 0.0, 1.0),
                587.5618,
                1.0,
            )
            .unwrap_or_else(|e| panic!("{e}"));
            let traced = tracer.trace_one(&ray, 1).unwrap_or_else(|e| panic!("{e}"));
            let hit = traced
                .detector_hits
                .iter()
                .max_by(|a, b| a.energy.partial_cmp(&b.energy).unwrap_or(core::cmp::Ordering::Equal))
                .unwrap_or_else(|| panic!("lenslet ray never reached the focal plane"));
            delivered += hit.energy;
            worst = worst.max((hit.point.x - cx).hypot(hit.point.y - cy));
        }
    }
    assert!(
        worst < 1.75,
        "worst focal-spot offset {worst:.2} mm from lenslet axis (pitch 6 mm), expected tight spots"
    );
    assert!(delivered > 7.0, "fly's-eye delivered energy {delivered:.2} of 9 rays");
}

#[test]
fn condensers_and_koehler_build_with_positive_power_and_plug_into_microscopes() {
    let cat = catalogue();
    for id in [
        "illumination.condenser.abbe-15x5",
        "illumination.condenser.aspheric-15x5",
        "illumination.koehler",
    ] {
        let Built::Sequential(system) = build(id, &cat).unwrap_or_else(|e| panic!("{e}")) else {
            panic!("{id} must build a sequential system");
        };
        let resolved = system.resolve().unwrap_or_else(|e| panic!("{e}"));
        let efl = taffeta_seq::paraxial::ParaxialSystem::new(&resolved, 587.5618)
            .unwrap_or_else(|e| panic!("{e}"))
            .efl()
            .unwrap_or_else(|| panic!("{id} has no EFL"));
        assert!(efl > 0.0 && efl.is_finite(), "{id} EFL {efl} mm must be positive");
    }
    for id in ["microscope.finite-160", "microscope.infinity-200"] {
        let Built::Microscope(microscope) = build(id, &cat).unwrap_or_else(|e| panic!("{e}")) else {
            panic!("{id} must build a microscope");
        };
        assert!(
            microscope.condenser.is_some(),
            "{id} must carry its plugged-in Abbe condenser"
        );
    }
}

#[test]
fn ball_and_half_ball_lenses_match_their_exact_paraxial_efl() {
    let cat = catalogue();
    let n = cat
        .get("N-BK7")
        .unwrap_or_else(|| panic!("N-BK7 preset missing"))
        .n(587.5618);
    let diameter = 10.0;
    let cases = [
        ("lens.ball.n-bk7-10", n * diameter / (4.0 * (n - 1.0))),
        ("lens.half-ball.n-bk7-10", (diameter / 2.0) / (n - 1.0)),
    ];
    for (id, expected) in cases {
        let Built::Sequential(system) = build(id, &cat).unwrap_or_else(|e| panic!("{e}")) else {
            panic!("{id} must build a sequential system");
        };
        let resolved = system.resolve().unwrap_or_else(|e| panic!("{e}"));
        let efl = taffeta_seq::paraxial::ParaxialSystem::new(&resolved, 587.5618)
            .unwrap_or_else(|e| panic!("{e}"))
            .efl()
            .unwrap_or_else(|| panic!("{id} has no EFL"));
        assert!(
            (efl - expected).abs() < 0.02 * expected,
            "{id} EFL {efl:.3} mm, expected {expected:.3} mm (exact paraxial form)"
        );
    }
}

#[test]
fn galilean_expanders_are_afocal_at_their_named_magnification() {
    let cat = catalogue();
    for (id, magnification) in [
        ("expander.galilean-2x", 2.0_f64),
        ("expander.galilean-5x", 5.0),
        ("expander.galilean-10x", 10.0),
    ] {
        let Built::Sequential(system) = build(id, &cat).unwrap_or_else(|e| panic!("{e}")) else {
            panic!("{id} must build a sequential system");
        };
        let resolved = system.resolve().unwrap_or_else(|e| panic!("{e}"));
        let paraxial =
            taffeta_seq::paraxial::ParaxialSystem::new(&resolved, 587.5618).unwrap_or_else(|e| panic!("{e}"));
        let m = paraxial.abcd().unwrap_or_else(|e| panic!("{e}"));
        // Afocal: power element C = 0. Beam expansion: A = magnification for a
        // Galilean pair (negative group first).
        assert!(
            m[(1, 0)].abs() < 1e-3,
            "{id}: ABCD power element {} must vanish (afocal)",
            m[(1, 0)]
        );
        assert!(
            (m[(0, 0)] - magnification).abs() < 0.05 * magnification,
            "{id}: ABCD A {} must equal the magnification {magnification}",
            m[(0, 0)]
        );
        let _ = &paraxial;
    }
}
