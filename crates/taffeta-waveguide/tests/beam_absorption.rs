//! Media that absorb along the path, in the beam tracer and in what builds on
//! it: merging, the coherent detector, the re-weighting tables and the control
//! variates.
//!
//! The references are closed forms and the ray tracer. A ray follows one line
//! through the glass, so its loss tells the density of the beam at its hit
//! point, and the beam tracer has to give that density at every such point.

#![allow(clippy::expect_used, clippy::unwrap_used)]

mod support;

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use support::{IN_X, LAMBDA_NM, air, n_glass, table};
use taffeta_color::Observer;
use taffeta_core::coating::{FresnelCoating, IdealCoating};
use taffeta_core::fresnel::Index;
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, BranchKind, InteractionKind, Refractive};
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Aperture, Coating, Frame, Material, Ray, Surface, Vec3};
use taffeta_waveguide::beam::eyebox::{cell_map, pupil_power};

use taffeta_waveguide::{
    BeamConfig, BeamLaunch, BeamResult, BeamTracer, CascadeBuilder, CoatingDesign, CoherenceDetector, CoherenceMode,
    ColourReportConfig, ControlMap, CvCoefficient, DetectorBeam, EdgeWalls, Eyebox, FieldDomain, MergePolicy,
    MirrorSpec, PhasedBeamResult, PupilDomain, PupilGrid, ScalarDesign, Scene, SceneSurface, SourceGrid,
    SourcePolarization, StochasticSource, TargetError, TraceConfig, Tracer, WavelengthDomain,
};

/// Extinction that costs a tenth of the light per mm at [`LAMBDA_NM`].
const K: f64 = 0.1 * LAMBDA_NM * 1e-6 / (4.0 * PI);
const EXTENT: (f64, f64) = (-30.0, 30.0);

/// A medium with the index of another one and a bulk that absorbs.
#[derive(Debug)]
struct Dark {
    inner: Arc<dyn Material>,
    k: f64,
}

impl Material for Dark {
    fn nk(&self, wavelength_nm: f64) -> Index {
        self.inner.nk(wavelength_nm)
    }
    fn bulk_extinction(&self, _: f64) -> f64 {
        self.k
    }
    fn name(&self) -> &str {
        "dark"
    }
}

/// The scene with every glass, and nothing else, turned into one that absorbs.
fn darkened(scene: &Scene, k: f64) -> Scene {
    let mut seen: Vec<(Arc<dyn Material>, Arc<dyn Material>)> = Vec::new();
    let mut dark = |medium: &Arc<dyn Material>| -> Arc<dyn Material> {
        if medium.nk(LAMBDA_NM).re < 1.1 {
            return medium.clone();
        }
        if let Some((_, made)) = seen.iter().find(|(from, _)| Arc::ptr_eq(from, medium)) {
            return made.clone();
        }
        let made: Arc<dyn Material> = Arc::new(Dark {
            inner: medium.clone(),
            k,
        });
        seen.push((medium.clone(), made.clone()));
        made
    };
    let mut out = Scene::new();
    for surface in scene.surfaces() {
        let mut surface = surface.clone();
        surface.front = dark(&surface.front);
        surface.back = dark(&surface.back);
        out.push(surface);
    }
    out
}

fn plane(z: f64, tilt_y_deg: f64, coating: &Arc<dyn Coating>) -> Surface {
    Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
        .with_frame(Frame::from_tilts_deg(Vec3::new(0.0, 0.0, z), 0.0, tilt_y_deg, 0.0).unwrap())
        .with_aperture(Aperture::rectangular(30.0, 30.0))
        .with_coating(coating.clone())
}

fn screen(frame: Frame, half: f64) -> SceneSurface {
    let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(frame)
        .with_aperture(Aperture::rectangular(half, half));
    SceneSurface::new(surface, air(), air()).detector()
}

/// A block 4 mm thick on the axis, with an exit face tilted by `wedge` degrees.
fn block(wedge: f64, coating: &Arc<dyn Coating>) -> (Scene, usize) {
    let mut scene = Scene::new();
    let glass = n_glass(1.5);
    scene.push(SceneSurface::new(plane(0.0, 0.0, coating), air(), glass.clone()));
    scene.push(SceneSurface::new(plane(4.0, wedge, coating), glass, air()));
    let detector = scene.push(screen(Frame::translation(Vec3::new(0.0, 0.0, 40.0)).unwrap(), EXTENT.1));
    (scene, detector)
}

fn splitter(reflectance: f64) -> Arc<dyn Coating> {
    Arc::new(IdealCoating::splitter(reflectance))
}

/// Mirrors in a block, off 45° so that the path in the glass differs across the
/// beam, and narrower than it.
fn mirrors() -> (Scene, usize) {
    let mut builder = CascadeBuilder::new(n_glass(1.5), air(), 20.0)
        .unwrap()
        .size(20.0, 20.0)
        .unwrap()
        .coat_faces(splitter(0.1));
    for (z, tilt, r) in [(3.0, 40.0, 0.3), (8.0, 47.0, 0.5), (14.0, 43.0, 0.6)] {
        let spec = MirrorSpec::new(Vec3::new(0.0, 0.0, z), 2.0, 8.0, (0.0, tilt, 0.0), splitter(r)).unwrap();
        builder = builder.mirror(spec);
    }
    let mut cascade = builder.build().unwrap();
    let frame = Frame::from_tilts_deg(Vec3::new(-40.0, 0.0, 0.0), 0.0, 90.0, 0.0).unwrap();
    let detector = cascade.scene.push(screen(frame, 60.0));
    (cascade.scene, detector)
}

/// A pentagon in the plane `z = −1`, and the direction of the light.
fn launch() -> BeamLaunch {
    let polygon = [(-1.6, -1.0), (1.2, -1.4), (1.7, 0.4), (0.3, 1.5), (-1.5, 0.9)]
        .map(|(x, y)| Vec3::new(x, y, -1.0))
        .to_vec();
    BeamLaunch::new(polygon, Vec3::new(0.05, 0.02, 1.0).normalize(), LAMBDA_NM, 1.0).unwrap()
}

/// Points spread over the launch polygon.
fn launch_points(launch: &BeamLaunch, n: u32) -> Vec<Vec3> {
    let corners = &launch.polygon;
    (0..n)
        .map(|i| {
            // Weights of the corners from additive recurrences.
            let weights: Vec<f64> = (0_u32..)
                .zip(corners)
                .map(|(c, _)| 0.02 + (f64::from(i + 1) * (0.618_033_988_7 + 0.137_1 * f64::from(c))).fract())
                .collect();
            let sum: f64 = weights.iter().sum();
            corners
                .iter()
                .zip(&weights)
                .fold(Vec3::zeros(), |at, (corner, w)| at + corner * (w / sum))
        })
        .collect()
}

fn unmerged() -> BeamConfig {
    BeamConfig::default()
        .with_merge(MergePolicy::None)
        .with_piece_cutoff(false)
        .with_energy_cutoff(1e-30)
        .with_max_depth(9)
}

fn trace(scene: &Scene, config: &BeamConfig, launch: &BeamLaunch) -> BeamResult {
    let result = BeamTracer::new(scene, config).unwrap().trace_field(launch).unwrap();
    assert!(result.closes(1e-12), "ledger: {}", result.imbalance());
    result
}

/// Whether the outline holds the point, with a margin.
fn holds(outline: &[[f64; 2]], [x, y]: [f64; 2]) -> Option<bool> {
    let mut inside = false;
    for (a, b) in outline.iter().zip(outline.iter().cycle().skip(1)) {
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let length = dx.hypot(dy);
        if length > 1e-12 {
            let t = (((x - a[0]) * dx + (y - a[1]) * dy) / (length * length)).clamp(0.0, 1.0);
            if (a[0] + t * dx - x).hypot(a[1] + t * dy - y) < 1e-7 {
                return None;
            }
        }
        if (a[1] > y) != (b[1] > y) && x < a[0] + dx * (y - a[1]) / dy {
            inside = !inside;
        }
    }
    Some(inside)
}

/// Eight Gauss points on `[0, 1]`.
fn gauss() -> [(f64, f64); 8] {
    let half = [
        (0.183_434_642_495_649_8, 0.362_683_783_378_362),
        (0.525_532_409_916_329, 0.313_706_645_877_887_3),
        (0.796_666_477_413_626_7, 0.222_381_034_453_374_48),
        (0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
    ];
    let mut rule = [(0.0, 0.0); 8];
    for (i, (x, w)) in half.into_iter().enumerate() {
        rule[2 * i] = (0.5 + 0.5 * x, 0.5 * w);
        rule[2 * i + 1] = (0.5 - 0.5 * x, 0.5 * w);
    }
    rule
}

/// `∫ f dA` over a footprint, by quadrature on a fan of triangles.
fn integral(beam: &DetectorBeam, f: impl Fn([f64; 2]) -> f64) -> f64 {
    let rule = gauss();
    let ring = |ring: &[[f64; 2]]| -> f64 {
        let o = ring[0];
        ring[1..]
            .windows(2)
            .map(|pair| {
                let (u, v) = (
                    [pair[0][0] - o[0], pair[0][1] - o[1]],
                    [pair[1][0] - o[0], pair[1][1] - o[1]],
                );
                let mut sum = 0.0;
                for (s, ws) in rule {
                    for (t, wt) in rule {
                        let (a, b) = (s * (1.0 - t), s * t);
                        sum += ws * wt * s * f([o[0] + a * u[0] + b * v[0], o[1] + a * u[1] + b * v[1]]);
                    }
                }
                sum * (u[0] * v[1] - u[1] * v[0])
            })
            .sum()
    };
    // The contours are oriented against each other, the outer one either way.
    let outer = ring(&beam.polygon);
    let holes: f64 = beam.holes.iter().map(|hole| ring(hole).abs()).sum();
    outer.abs() - holes
}

/// Power per mm² of a footprint at a point, from its public fields.
fn density(beam: &DetectorBeam, [x, y]: [f64; 2]) -> f64 {
    let whole = integral(beam, |r| {
        (beam.slope[0] * (x - r[0]) + beam.slope[1] * (y - r[1])).exp()
    });
    beam.power / whole
}

/// Traces rays through both scenes and checks the density of a beam at every hit
/// point: with absorption it is the clear one times what the ray has left.
fn every_ray_finds_its_beam(clear: &Scene, detector: usize, launch: &BeamLaunch, config: &BeamConfig, what: &str) {
    let dark = darkened(clear, K);
    let on = config.clone().with_bulk_absorption();
    let (bright_beams, dark_beams) = (trace(clear, config, launch), trace(&dark, &on, launch));
    let (bright_beams, dark_beams) = (bright_beams.detector_beams, dark_beams.detector_beams);
    assert_eq!(bright_beams.len(), dark_beams.len(), "{what}");
    for (a, b) in bright_beams.iter().zip(&dark_beams) {
        assert_eq!((&a.polygon, &a.holes, a.surface), (&b.polygon, &b.holes, b.surface));
        assert_eq!(a.slope, [0.0; 2]);
    }

    let rays_config = TraceConfig::deterministic()
        .with_energy_cutoff(1e-30)
        .with_max_depth(config.max_depth);
    let rays_on = rays_config.clone().with_bulk_absorption();
    let frame = &clear.surfaces()[detector].surface.frame;
    let state = JonesVector::linear_at(0.4);
    let (mut hits, mut worst) = (0, 0.0_f64);
    for start in launch_points(launch, 60) {
        let ray = Ray::new(start, launch.direction, launch.wavelength_nm, 1.0).unwrap();
        let through = |scene: &Scene, config: &TraceConfig| {
            let tracer = Tracer::new(scene, config);
            if on.polarized {
                tracer.trace_one_polarized(&ray, &state, 1).unwrap().trace
            } else {
                tracer.trace_one(&ray, 1).unwrap()
            }
        };
        let (bright, dim) = (through(clear, &rays_config), through(&dark, &rays_on));
        assert_eq!(bright.detector_hits.len(), dim.detector_hits.len());
        for (a, b) in bright.detector_hits.iter().zip(&dim.detector_hits) {
            assert_eq!(a.path_key, b.path_key);
            let local = frame.to_local_point(a.point);
            let at = [local.x, local.y];
            let left = b.energy / a.energy;
            let mut best = f64::INFINITY;
            let mut edge = false;
            for (bright, dim) in bright_beams.iter().zip(&dark_beams) {
                if bright.surface != a.surface || bright.depth != a.depth {
                    continue;
                }
                let outline = holds(&bright.polygon, at);
                let holes: Vec<_> = bright.holes.iter().map(|hole| holds(hole, at)).collect();
                edge |= outline.is_none() || holes.contains(&None);
                if outline == Some(true) && holes.iter().all(|hole| *hole == Some(false)) {
                    let ratio = density(dim, at) / density(bright, at);
                    best = best.min((ratio / left - 1.0).abs());
                }
            }
            if !edge {
                hits += 1;
                worst = worst.max(best);
                assert!(
                    best < 1e-10,
                    "{what}: hit {at:?} at depth {} left {left}, off by {best:.2e}",
                    a.depth
                );
            }
        }
    }
    println!("{what}: {hits} hits, worst {worst:.1e}");
    assert!(hits > 50, "{what}: {hits}");
}

#[test]
fn rays_and_beams_lose_the_same_light_at_every_point() {
    let launch = launch();
    let polarized = launch.clone().with_jones(JonesVector::linear_at(0.4));
    let fresnel: Arc<dyn Coating> = Arc::new(FresnelCoating);
    for (what, (scene, detector), curved) in [
        ("plate", block(0.0, &splitter(0.3)), false),
        ("wedge", block(7.0, &splitter(0.3)), true),
        ("fresnel wedge", block(-11.0, &fresnel), true),
        ("mirrors", mirrors(), true),
    ] {
        every_ray_finds_its_beam(&scene, detector, &launch, &unmerged(), what);
        every_ray_finds_its_beam(
            &scene,
            detector,
            &polarized,
            &unmerged().with_polarized(true),
            &format!("{what}, polarized"),
        );
        let on = unmerged().with_bulk_absorption();
        let beams = trace(&darkened(&scene, K), &on, &launch).detector_beams;
        assert_eq!(beams.iter().any(|b| b.slope != [0.0; 2]), curved, "{what}");
    }
}

#[test]
fn a_plate_follows_the_bounce_series() {
    // Faces of reflectance r and a factor g per crossing.
    let r = 0.4;
    for k in [1e-3 * K, K, 5.0 * K] {
        let scene = darkened(&block(0.0, &splitter(r)).0, k);
        let polygon = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
            .map(|(x, y)| Vec3::new(x, y, -1.0))
            .to_vec();
        let sine = 0.15_f64;
        let direction = Vec3::new(0.0, sine, (1.0 - sine * sine).sqrt());
        let launch = BeamLaunch::new(polygon, direction, LAMBDA_NM, 1.0).unwrap();
        let g = (-0.1 * k / K * 4.0 / (1.0 - (sine / 1.5).powi(2)).sqrt()).exp();
        let bounces = 1.0 - (r * g).powi(2);
        let through = (1.0 - r).powi(2) * g / bounces;
        let back = r + (1.0 - r).powi(2) * r * g * g / bounces;
        for merge in [MergePolicy::None, MergePolicy::auto_geometry()] {
            let config = BeamConfig::default()
                .with_merge(merge)
                .with_energy_cutoff(1e-16)
                .with_bulk_absorption();
            let got = trace(&scene, &config, &launch);
            for (name, got, want) in [
                ("transmitted", got.delivered, through),
                ("reflected", got.escaped, back),
                ("absorbed", got.absorbed, 1.0 - through - back),
            ] {
                assert!((got - want).abs() < 1e-12, "{name}, k = {k:e}: {got} for {want}");
            }
        }
    }
}

#[test]
fn a_wedge_has_its_closed_form() {
    // No reflections: a beam along the axis crosses 4 mm + x·tan(wedge).
    let (wedge, half) = (9.0_f64, 1.5);
    let (scene, detector) = block(wedge, &splitter(0.0));
    let polygon = [(-half, -1.0), (half, -1.0), (half, 1.0), (-half, 1.0)]
        .map(|(x, y)| Vec3::new(x, y, -1.0))
        .to_vec();
    let launch = BeamLaunch::new(polygon, Vec3::z(), LAMBDA_NM, 1.0).unwrap();
    for k in [1e-9 * K, 1e-4 * K, K, 30.0 * K] {
        let result = trace(&darkened(&scene, k), &unmerged().with_bulk_absorption(), &launch);
        let s = 0.1 * k / K;
        let x = s * wedge.to_radians().tan() * half;
        let want = (-4.0 * s).exp() * x.sinh() / x;
        assert!(
            (result.delivered / want - 1.0).abs() < 1e-12,
            "{k:e}: {} for {want}",
            result.delivered
        );
        assert!((result.absorbed - (1.0 - want)).abs() < 1e-12);
        let [beam] = result.detector_beams.as_slice() else {
            panic!("one footprint");
        };
        assert_eq!(beam.surface, detector);
        // The footprint is as dense at both ends as the glass there lets through.
        let ends = [beam.polygon.iter().copied(), beam.polygon.iter().copied()];
        let [low, high] = ends;
        let low = low.min_by(|a, b| a[0].total_cmp(&b[0])).unwrap();
        let high = high.max_by(|a, b| a[0].total_cmp(&b[0])).unwrap();
        let ratio = (density(beam, high) / density(beam, low)).ln().abs();
        assert!((ratio - 2.0 * x.abs()).abs() < 1e-10 * x.abs().max(1e-4), "{ratio} {x}");
    }
}

/// Every map and every bucket of two results agrees.
fn agree(a: &BeamResult, b: &BeamResult, tolerance: f64, what: &str) {
    for (name, a, b) in [
        ("delivered", a.delivered, b.delivered),
        ("absorbed", a.absorbed, b.absorbed),
        ("escaped", a.escaped, b.escaped),
        ("edge", a.edge, b.edge),
    ] {
        assert!((a - b).abs() < tolerance, "{what}, {name}: {a} and {b}");
    }
    let map = |r: &BeamResult| cell_map(&r.detector_beams, EXTENT, EXTENT, 24, 24);
    for (a, b) in map(a).iter().zip(map(b)) {
        assert!((a - b).abs() < tolerance, "{what}, cell: {a} and {b}");
    }
    for centre in [(0.0, 0.0), (1.0, -0.5), (-6.0, 1.0)] {
        let pupil = |r: &BeamResult| pupil_power(&r.detector_beams, centre, 1.0);
        let (a, b) = (pupil(a), pupil(b));
        assert!((a - b).abs() < tolerance, "{what}, pupil: {a} and {b}");
    }
}

#[test]
fn merging_changes_no_power_and_no_map() {
    let (plate, _) = support::expansion_plate_with_rim(table(vec![(-1, 0.3)]), EdgeWalls::open()).unwrap();
    let source = SourceGrid::new(Vec3::new(IN_X, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])
        .unwrap()
        .with_pupil(PupilGrid::square(0.6, 1.0, 4, 4).unwrap())
        .unwrap();
    let grating = BeamLaunch::from_source_grid(&source, 0, 0).unwrap();
    let tilted = launch();
    for (what, scene, launch) in [
        ("expander", plate.scene, grating),
        ("wedge", block(7.0, &splitter(0.3)).0, tilted.clone()),
        ("mirrors", mirrors().0, tilted),
    ] {
        let scene = darkened(&scene, K);
        for polarized in [false, true] {
            let launch = if polarized {
                launch.clone().with_jones(JonesVector::linear_at(0.4))
            } else {
                launch.clone()
            };
            let config = BeamConfig::default()
                .with_energy_cutoff(1e-13)
                .with_polarized(polarized)
                .with_bulk_absorption();
            let single = trace(&scene, &config.clone().with_merge(MergePolicy::None), &launch);
            assert!(single.absorbed > 0.01, "{what}: {}", single.absorbed);
            for merge in [
                MergePolicy::Signature,
                MergePolicy::Geometry,
                MergePolicy::auto_signature(),
                MergePolicy::auto_geometry(),
            ] {
                let merged = trace(&scene, &config.clone().with_merge(merge), &launch);
                agree(&single, &merged, 1e-9, &format!("{what}, {merge:?}"));
            }
        }
    }
}

#[test]
fn the_slab_fast_path_agrees_with_the_general_one() {
    let (plate, _) = support::expansion_plate_with_rim(table(vec![(-1, 0.3)]), EdgeWalls::open()).unwrap();
    let scene = darkened(&plate.scene, K);
    let source = SourceGrid::new(Vec3::new(IN_X, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])
        .unwrap()
        .with_pupil(PupilGrid::square(0.6, 1.0, 4, 4).unwrap())
        .unwrap();
    let launch = BeamLaunch::from_source_grid(&source, 0, 0).unwrap();
    for merge in [MergePolicy::None, MergePolicy::auto_geometry()] {
        let config = BeamConfig::default()
            .with_energy_cutoff(1e-13)
            .with_merge(merge)
            .with_bulk_absorption();
        assert!(BeamTracer::new(&scene, &config).unwrap().uses_slab_fast_path());
        let fast = trace(&scene, &config, &launch);
        let general = trace(&scene, &config.clone().with_slab_fast_path(false), &launch);
        agree(&fast, &general, 1e-11, &format!("{merge:?}"));
        // Guided light between parallel faces stays uniform.
        assert!(fast.detector_beams.iter().all(|b| b.slope == [0.0; 2]));
    }
}

#[test]
fn off_and_clear_media_change_no_bit() {
    let launch = launch();
    for (scene, _) in [block(7.0, &splitter(0.3)), mirrors()] {
        for merge in [MergePolicy::None, MergePolicy::auto_geometry()] {
            // The timers of a result differ between runs.
            let beams = |scene: &Scene, config: &BeamConfig| {
                let r = trace(scene, config, &launch);
                let buckets = [r.delivered, r.absorbed, r.escaped, r.edge, r.cutoff].map(f64::to_bits);
                (buckets, format!("{:?}", r.detector_beams))
            };
            let off = BeamConfig::default().with_merge(merge);
            let on = off.clone().with_bulk_absorption();
            let want = beams(&scene, &off);
            assert_eq!(want, beams(&darkened(&scene, K), &off));
            assert_eq!(want, beams(&darkened(&scene, 0.0), &on));
        }
    }
}

#[test]
fn a_medium_without_a_finite_loss_is_refused() {
    let scene = darkened(&block(0.0, &splitter(0.3)).0, f64::NAN);
    let on = BeamConfig::default().with_bulk_absorption();
    assert!(BeamTracer::new(&scene, &on).unwrap().trace_field(&launch()).is_err());
}

/// `|Σ E|²` at a point of the detector, from the public fields of the beams. All
/// fields lie along y, across the plane of incidence.
fn interference(traced: &[PhasedBeamResult], at: [f64; 2]) -> f64 {
    let mut sum = Index::new(0.0, 0.0);
    for (beam, phase) in traced.iter().flat_map(PhasedBeamResult::detector_beams) {
        if holds(&beam.polygon, at) == Some(true) {
            let field = beam.field.unwrap().y;
            let amplitude = density(beam, at).sqrt() / field.norm();
            let turns = phase.optical_path_mm(at) / (LAMBDA_NM * 1e-6);
            sum += field * amplitude * Index::from_polar(1.0, TAU * turns.fract());
        }
    }
    sum.norm_sqr()
}

#[test]
fn the_coherent_detector_follows_the_falling_fields() {
    let polygon = [(-8.0, -1.0), (8.0, -1.0), (8.0, 1.0), (-8.0, 1.0)]
        .map(|(x, y)| Vec3::new(x, y, -1.0))
        .to_vec();
    // A wedge of a hundredth of a degree, whose own reflections give fringes of
    // about 1 mm; and two crossing waves behind a steep and dark one, where the
    // fields fall by a third per millimetre.
    for (wedge, reflectance, k, sines) in [
        (0.01, 0.5, K, [0.0].as_slice()),
        (10.0, 0.0, 20.0 * K, [0.0, 2e-3].as_slice()),
    ] {
        let (scene, detector) = block(wedge, &splitter(reflectance));
        let scene = darkened(&scene, k);
        let config = unmerged().with_polarized(true).with_bulk_absorption();
        let tracer = BeamTracer::new(&scene, &config).unwrap();
        let traced: Vec<PhasedBeamResult> = sines
            .iter()
            .map(|sine| {
                let direction = Vec3::new(*sine, 0.0, 1.0).normalize();
                let launch = BeamLaunch::new(polygon.clone(), direction, LAMBDA_NM, 1.0)
                    .unwrap()
                    .with_field(taffeta_core::polarization::as_complex(&Vec3::y()));
                tracer.trace_field_with_phase(&launch).unwrap()
            })
            .collect();
        let beams: Vec<DetectorBeam> = traced
            .iter()
            .flat_map(|t| t.result().detector_beams.iter().cloned())
            .collect();
        assert!(beams.len() > 1 && beams.iter().all(|beam| beam.slope != [0.0; 2]));
        let (nx, ny, half) = (12, 4, 0.9);
        let map = |mode| {
            let mut out = CoherenceDetector::new(detector, nx, ny, (-half, half), (-half, half), mode).unwrap();
            out.accumulate_complete_group(&scene, &traced, 0, 0).unwrap();
            out.energy_map().to_vec()
        };
        let powers = cell_map(&beams, (-half, half), (-half, half), nx, ny);
        let scale = powers.iter().copied().fold(0.0, f64::max);
        for (a, b) in map(CoherenceMode::Incoherent).iter().zip(&powers) {
            assert!((a - b).abs() < 1e-13 * scale, "incoherent: {a} and {b}");
        }
        let coherent = map(CoherenceMode::Coherent);
        let (dx, dy) = (2.0 * half / nx as f64, 2.0 * half / ny as f64);
        for (i, got) in coherent.iter().enumerate() {
            let corner = [-half + dx * (i % nx) as f64, -half + dy * (i / nx) as f64];
            let mut want = 0.0;
            for (s, ws) in gauss() {
                for (t, wt) in gauss() {
                    want += ws * wt * dx * dy * interference(&traced, [corner[0] + s * dx, corner[1] + t * dy]);
                }
            }
            assert!((got - want).abs() < 1e-8 * scale, "cell {i}: {got} for {want}");
        }
        let contrast = coherent.iter().zip(&powers).map(|(c, p)| (c / p - 1.0).abs());
        assert!(contrast.fold(0.0, f64::max) > 0.05);
        // The limits of partial coherence. The crossing waves have hardly any
        // path difference, so a wide line does not separate them.
        let narrow = map(CoherenceMode::partially_coherent(1e-9).unwrap());
        let wide = map(CoherenceMode::partially_coherent(200.0).unwrap());
        for i in 0..nx * ny {
            assert!((narrow[i] - coherent[i]).abs() < 1e-9 * scale);
            assert!(sines.len() > 1 || (wide[i] - powers[i]).abs() < 1e-9 * scale);
        }
    }
}

#[test]
fn a_table_gives_the_maps_of_a_new_trace() {
    let launch = launch();
    let (nx, ny) = (24, 24);
    for (what, (clear, _), k) in [
        ("wedge", block(3.0, &splitter(0.3)), K),
        ("mirrors", mirrors(), K),
        ("clear mirrors", mirrors(), 0.0),
    ] {
        let scene = darkened(&clear, k);
        // Another design: the faces of the wedge, or the mirrors, with another
        // coating. The faces of the block with the mirrors stay, because light
        // is totally reflected there and a table refuses to change that.
        let kind = |id: usize| scene.surfaces()[id].surface.interaction.kind();
        let varied = |id: usize| match kind(id) {
            InteractionKind::Reflect => true,
            InteractionKind::Refract => what == "wedge",
            _ => false,
        };
        let mut changed = Scene::new();
        for (id, surface) in scene.surfaces().iter().enumerate() {
            let mut surface = surface.clone();
            if varied(id) {
                surface.surface.coating = Some(splitter(0.45));
            }
            changed.push(surface);
        }
        let config = BeamConfig::default()
            .with_merge(MergePolicy::Signature)
            .with_energy_cutoff(1e-14)
            .with_max_depth(8)
            .with_bulk_absorption();
        let same = |got: &[f64], scene: &Scene, config: &BeamConfig, launch: &BeamLaunch, name: &str| {
            let want = cell_map(&trace(scene, config, launch).detector_beams, EXTENT, EXTENT, nx, ny);
            assert!(want.iter().sum::<f64>() > 0.0);
            for (a, b) in got.iter().zip(want) {
                assert!((a - b).abs() < 1e-10, "{what}, {name}: {a} and {b}");
            }
        };
        let tracer = BeamTracer::new(&scene, &config).unwrap();
        let table = tracer.trace_scalar_reweight(&launch, EXTENT, EXTENT, nx, ny).unwrap();
        let mut design = ScalarDesign::new();
        same(
            &table.evaluate(&design).unwrap().cell_map,
            &scene,
            &config,
            &launch,
            "scalar",
        );
        for event in table.events().iter().filter(|event| varied(event.surface)) {
            match event.kind {
                BranchKind::Reflected => design = design.with_weight(*event, 0.45),
                BranchKind::Refracted => design = design.with_weight(*event, 0.55),
                // Total reflection stays total.
                _ => {}
            }
        }
        same(
            &table.evaluate(&design).unwrap().cell_map,
            &changed,
            &config,
            &launch,
            "scalar design",
        );

        let state = JonesVector::linear_at(0.4);
        let source = SourcePolarization::Jones(state);
        let polarized = config.clone().with_merge(MergePolicy::None).with_polarized(true);
        let lit = launch.clone().with_jones(state);
        let table = tracer
            .trace_polarized_reweight(&launch, EXTENT, EXTENT, nx, ny)
            .unwrap();
        let map = |design: &CoatingDesign| table.evaluate(design, source, LAMBDA_NM).unwrap().power_map;
        same(&map(&CoatingDesign::new()), &scene, &polarized, &lit, "polarized");
        let design = (0..scene.len())
            .filter(|id| varied(*id))
            .fold(CoatingDesign::new(), |d, id| d.with_coating(id, None, splitter(0.45)));
        same(&map(&design), &changed, &polarized, &lit, "polarized design");

        // The loss belongs to the wavelength of the table.
        assert_eq!(table.is_dispersive(), k > 0.0);
        let samples = [(LAMBDA_NM, 1.0), (640.0, 1.0)];
        let spectral = tracer
            .trace_polarized_reweight_spectral(&launch, &samples, EXTENT, EXTENT, nx, ny)
            .unwrap();
        let spectral = spectral
            .evaluate(
                &CoatingDesign::new(),
                source,
                Observer::Cie1931_2deg,
                &ColourReportConfig::default(),
            )
            .unwrap();
        assert_eq!(spectral.traced_per_wavelength, k > 0.0, "{what}");
        let mut red = lit.clone();
        red.wavelength_nm = 640.0;
        let delivered = [&lit, &red].map(|l| trace(&scene, &polarized, l).delivered);
        assert_eq!((delivered[0] - delivered[1]).abs() > 1e-4, k > 0.0);
        let want = delivered[0] + delivered[1];
        assert!(
            (spectral.delivered - want).abs() < 1e-10,
            "{what}: {} for {want}",
            spectral.delivered
        );
    }
}

#[test]
fn control_variates_stay_exact_with_absorption() {
    // Ideal splitters treat both polarizations alike, so target and control are
    // the same and the corrected map is the beam trace without any noise.
    let (clear, detector) = block(7.0, &splitter(0.3));
    let scene = darkened(&clear, K);
    let half = 1.0;
    let source = StochasticSource::with_axes(Vec3::new(0.0, 0.0, -1.0), Vec3::z(), Vec3::x(), LAMBDA_NM)
        .unwrap()
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: half,
            half_y_mm: half,
        })
        .unwrap()
        .with_field(FieldDomain::Cone { half_angle_rad: 0.0 })
        .unwrap()
        .with_wavelength(WavelengthDomain::Fixed(LAMBDA_NM))
        .unwrap();
    let polygon = [(-half, -half), (half, -half), (half, half), (-half, half)]
        .map(|(x, y)| Vec3::new(x, y, -1.0))
        .to_vec();
    let launch = BeamLaunch::new(polygon, Vec3::z(), LAMBDA_NM, 1.0).unwrap();
    let eyebox = Eyebox::new(detector, 6, 1, (-30.0, 30.0), (-30.0, 30.0), 1, 1).unwrap();
    let state = JonesVector::linear_at(0.4);
    let on = BeamConfig::default().with_energy_cutoff(1e-14).with_bulk_absorption();
    let beams = trace(&scene, &on, &launch);
    let control = ControlMap::from_beam_result(&beams, &eyebox).unwrap();
    let config = TraceConfig::roulette(5)
        .with_eyebox(detector)
        .with_energy_cutoff(1e-4)
        .with_bulk_absorption();
    let target = TargetError::sampled(1e-9)
        .with_batch_rays(256)
        .with_min_batches(16)
        .with_max_rays(256 * 16);
    let got = Tracer::new(&scene, &config)
        .trace_to_target_sampled_cv(&source, &eyebox, &state, &target, &control, CvCoefficient::Unit)
        .unwrap();
    assert!(
        (got.efficiency - beams.delivered).abs() < 1e-9,
        "{} for {}",
        got.efficiency,
        beams.delivered
    );
    // The sampled control must have the mean that the beam trace states, which
    // fails when only one of them absorbs.
    assert!(got.plain_efficiency_se > 0.0);
    assert!((got.plain_efficiency - beams.delivered).abs() < 5.0 * got.plain_efficiency_se);
    let without = trace(&clear, &BeamConfig::default(), &launch).delivered;
    assert!((got.plain_efficiency - without).abs() > 50.0 * got.plain_efficiency_se);
}

#[test]
fn the_control_variate_loop_books_what_the_polarized_trace_books() {
    let fresnel: Arc<dyn Coating> = Arc::new(FresnelCoating);
    for (scene, detector) in [block(-11.0, &fresnel), block(7.0, &splitter(0.3)), mirrors()] {
        let scene = darkened(&scene, K);
        let config = TraceConfig::roulette(3)
            .with_eyebox(detector)
            .with_energy_cutoff(1e-3)
            .with_bulk_absorption();
        let tracer = Tracer::new(&scene, &config);
        let state = JonesVector::linear_at(0.4);
        let launch = launch();
        for (seed, start) in (0..).zip(launch_points(&launch, 200)) {
            let ray = Ray::new(start, launch.direction, LAMBDA_NM, 1.0).unwrap();
            let want = tracer.trace_one_polarized(&ray, &state, seed).unwrap().trace;
            let got = tracer.trace_one_cv(&ray, &state, seed).unwrap();
            for (got, want) in [
                (got.target_delivered, want.delivered),
                (got.target_absorbed, want.absorbed),
                (got.target_escaped, want.escaped),
                (got.target_edge, want.edge),
                (got.target_roulette_adjustment, want.roulette_adjustment),
            ] {
                assert_eq!(got.to_bits(), want.to_bits(), "{got} for {want}");
            }
            assert!((got.target_accounted() - 1.0).abs() < 1e-12);
        }
    }
}

#[ignore = "release timing on a quiet machine"]
#[test]
fn absorption_release_cost() {
    let (plate, _) = support::expansion_plate_with_rim(table(vec![(-1, 0.3)]), EdgeWalls::open()).unwrap();
    let source = SourceGrid::new(Vec3::new(IN_X, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])
        .unwrap()
        .with_pupil(PupilGrid::square(0.6, 1.0, 4, 4).unwrap())
        .unwrap();
    let grating = BeamLaunch::from_source_grid(&source, 0, 0).unwrap();
    for (what, clear, launch) in [
        ("expander, parallel faces", plate.scene, grating),
        ("tilted mirrors", mirrors().0, launch()),
    ] {
        let dark = darkened(&clear, K);
        for merge in [MergePolicy::None, MergePolicy::auto_geometry()] {
            // A depth limit in place of the cutoff, so that both do equal work.
            let off = BeamConfig::default()
                .with_merge(merge)
                .with_energy_cutoff(1e-30)
                .with_max_depth(12);
            let on = off.clone().with_bulk_absorption();
            let cases = [(&clear, &off), (&dark, &on)].map(|(scene, config)| BeamTracer::new(scene, config).unwrap());
            let mut best = [f64::INFINITY; 2];
            for round in 0..60 {
                let case = (round + round / 2) % 2;
                let start = std::time::Instant::now();
                std::hint::black_box(cases[case].trace_field(&launch).unwrap());
                best[case] = best[case].min(start.elapsed().as_secs_f64() * 1e6);
            }
            println!(
                "{what}, {merge:?}: {:.1} µs clear, {:.1} µs absorbing, {:.3}x",
                best[0],
                best[1],
                best[1] / best[0]
            );
        }
    }
}
