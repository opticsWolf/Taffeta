//! Independent plane-ray, joint-energy and diffraction oracles for P3.
#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::f64::consts::{FRAC_1_SQRT_2, TAU};
use std::sync::Arc;

use taffeta::catalogue::PrismAssembly;
use taffeta::prism_pupil::{PrismPupilSpec, trace_prism_pupil};
use taffeta::roof_systems::{abbe_koenig, schmidt_pechan};
use taffeta::seq::Field;
use taffeta::seq::analysis::{mtf::Mtf, psf::DiffractionPsf};
use taffeta_core::fresnel::Index;
use taffeta_core::interaction::{Absorbing, BranchKind, Refractive};
use taffeta_core::material::{Constant, Material, Vacuum};
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Aperture, Conic, Frame, Ray, Surface, Vec2, Vec3};
use taffeta_materials::presets::presets;
use taffeta_waveguide::{Scene, SceneSurface, TraceConfig, Tracer};

const NM: f64 = 587.5618;
const WIDTH: f64 = 30.0;
const DETECTOR_Y: f64 = 100.0;
const LENGTH_TOL: f64 = 1e-10;
const OPTICAL_TOL: f64 = 1e-12;

#[derive(Clone, Copy, Debug)]
enum Erector {
    SchmidtPechan,
    AbbeKoenig,
}

const ERECTORS: [Erector; 2] = [Erector::SchmidtPechan, Erector::AbbeKoenig];

#[derive(Clone, Copy)]
enum FaceAction {
    Enter,
    Exit,
    Mirror,
    Tir,
    Detect,
}

#[derive(Clone, Copy)]
struct Plane {
    point: Vec3,
    normal: Vec3,
    action: FaceAction,
}

impl Plane {
    fn new(point: Vec3, normal: Vec3, action: FaceAction) -> Self {
        Self { point, normal, action }
    }
}

fn xy(x: f64, y: f64) -> Vec3 {
    Vec3::new(x, y, 0.0)
}

fn unit_at(deg: f64) -> Vec3 {
    let (sin, cos) = deg.to_radians().sin_cos();
    xy(cos, sin)
}

impl Erector {
    fn build(self) -> (PrismAssembly, f64, f64) {
        let materials = presets();
        let n = materials.get("N-BK7").unwrap().n(NM);
        let (assembly, glass_mm) = match self {
            Self::SchmidtPechan => schmidt_pechan(&materials, WIDTH),
            Self::AbbeKoenig => abbe_koenig(&materials, WIDTH),
        }
        .unwrap();
        (assembly, glass_mm, n)
    }

    fn routes(self, assembly: &PrismAssembly) -> [[usize; 8]; 2] {
        let first = &assembly.parts[0].faces;
        let roof = &assembly.parts[1].faces;
        let first = match self {
            Self::SchmidtPechan => [first[0], first[1], first[2], first[3]],
            Self::AbbeKoenig => [first[0], first[3], first[1], first[4]],
        };
        [[roof[3], roof[2]], [roof[2], roof[3]]]
            .map(|[a, b]| [first[0], first[1], first[2], first[3], roof[0], a, b, roof[1]])
    }

    // Nominal section prescription at the design size. Plane equations use
    // drawing dimensions and analytical face angles. No engine face positions,
    // transforms, intersections, Snell or Fresnel routines enter the oracle.
    fn prescription(self, upper: bool) -> [Plane; 9] {
        use FaceAction::{Detect, Enter, Exit, Mirror, Tir};
        let w = WIDTH;
        let half_depth = 0.4 * w;
        let entrance = Plane::new(Vec3::zeros(), -Vec3::y(), Enter);
        let ([first_a, first_b, first_exit], roof_entry, roof_exit, ridge, outward) = match self {
            Self::SchmidtPechan => {
                let a = xy(w / 2.0, w / 2.0);
                let b = a + 0.18 * w * unit_at(112.5);
                let bend = unit_at(135.0);
                let first_exit = b + 0.25 * w * bend;
                let ridge = first_exit + 1.2 * w * bend;
                let outward = unit_at(202.5);
                let h = 1.028 * w;
                let mid_base = xy(-h * (2.0_f64.sqrt() - 1.0) / 2.0, h / 2.0);
                let entry_corner = ridge - mid_base - half_depth * outward;
                (
                    [
                        Plane::new(a, unit_at(11.25), Tir),
                        Plane::new(b, unit_at(33.75), Tir),
                        Plane::new(first_exit, bend, Exit),
                    ],
                    Plane::new(entry_corner, -bend, Enter),
                    Plane::new(entry_corner + xy(h, h), Vec3::y(), Exit),
                    ridge,
                    outward,
                )
            }
            Self::AbbeKoenig => {
                let left = xy(-0.15 * w, 0.075 * w);
                let top = left + xy(0.0, 0.85 * w);
                let opposite = top - xy(0.85 * w, 0.0);
                let outward = unit_at(225.0);
                (
                    [
                        Plane::new(xy(0.0, w), unit_at(112.5), Mirror),
                        Plane::new(xy(w, 0.0), unit_at(-22.5), Mirror),
                        Plane::new(Vec3::zeros(), -Vec3::x(), Exit),
                    ],
                    Plane::new(left, Vec3::x(), Enter),
                    Plane::new(top, Vec3::y(), Exit),
                    (left + opposite) / 2.0 + half_depth * outward,
                    outward,
                )
            }
        };
        let roof_normal = |sign| FRAC_1_SQRT_2 * (outward + Vec3::z() * sign);
        let sign = if upper { 1.0 } else { -1.0 };
        [
            entrance,
            first_a,
            first_b,
            first_exit,
            roof_entry,
            Plane::new(ridge, roof_normal(sign), Tir),
            Plane::new(ridge, roof_normal(-sign), Tir),
            roof_exit,
            Plane::new(xy(0.0, DETECTOR_Y), Vec3::y(), Detect),
        ]
    }
}

#[derive(Clone, Copy)]
struct OracleStep {
    point: Vec3,
    direction: Vec3,
    segment_mm: f64,
    index: f64,
    power: f64,
    kind: Option<BranchKind>,
}

fn fresnel_reflectance(n_in: f64, n_out: f64, ci: f64, ct: f64) -> f64 {
    let s = (n_in * ci - n_out * ct) / (n_in * ci + n_out * ct);
    let p = (n_out * ci - n_in * ct) / (n_out * ci + n_in * ct);
    (s * s + p * p) / 2.0
}

fn trace_oracle(planes: [Plane; 9], origin: Vec3, direction: Vec3, glass: f64) -> [OracleStep; 9] {
    let mut point = origin;
    let mut direction = direction;
    let mut index = 1.0;
    let mut power = 1.0;
    planes.map(|plane| {
        let segment_mm = (plane.point - point).dot(&plane.normal) / direction.dot(&plane.normal);
        assert!(segment_mm > 0.0, "oracle misses the prescribed plane");
        point += segment_mm * direction;
        let normal = if direction.dot(&plane.normal) > 0.0 {
            -plane.normal
        } else {
            plane.normal
        };
        let ci = -direction.dot(&normal);
        let incoming_index = index;
        let kind = match plane.action {
            FaceAction::Enter | FaceAction::Exit => {
                index = if matches!(plane.action, FaceAction::Enter) {
                    glass
                } else {
                    1.0
                };
                let tangent = (incoming_index / index) * (direction + ci * normal);
                let ct = (1.0 - tangent.norm_squared()).sqrt();
                assert!(ct.is_finite(), "the prescribed transmitted branch is evanescent");
                power *= 1.0 - fresnel_reflectance(incoming_index, index, ci, ct);
                direction = tangent - ct * normal;
                Some(BranchKind::Refracted)
            }
            FaceAction::Mirror | FaceAction::Tir => {
                direction += 2.0 * ci * normal;
                if matches!(plane.action, FaceAction::Tir) {
                    assert!(index * index * (1.0 - ci * ci) > 1.0, "below the critical angle");
                    Some(BranchKind::TotalInternalReflection)
                } else {
                    Some(BranchKind::Reflected)
                }
            }
            FaceAction::Detect => None,
        };
        OracleStep {
            point,
            direction,
            segment_mm,
            index: incoming_index,
            power,
            kind,
        }
    })
}

fn config() -> TraceConfig {
    let mut config = TraceConfig::deterministic().recording(512).with_max_depth(64);
    config.energy_cutoff = 1e-13;
    config
}

fn detector(scene: &mut Scene, point: Vec3, normal: Vec3, medium: Arc<dyn Material>) -> usize {
    scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::looking_along(point, normal).unwrap())
                .with_aperture(Aperture::circular(1000.0)),
            medium.clone(),
            medium,
        )
        .detector(),
    )
}

fn launch(origin: Vec3, direction: Vec3) -> Ray {
    Ray::new(origin, direction, NM, 1.0).unwrap()
}

fn close(got: f64, expected: f64, tolerance: f64) {
    assert!((got - expected).abs() <= tolerance, "{got:.15} vs {expected:.15}");
}

#[test]
fn the_full_erector_paths_match_independent_plane_oracles() {
    for erector in ERECTORS {
        let (mut assembly, reported_glass, n) = erector.build();
        let routes = erector.routes(&assembly);
        let exit = detector(&mut assembly.scene, xy(0.0, DETECTOR_Y), Vec3::y(), Arc::new(Vacuum));
        let config = config().recording(usize::MAX).with_max_depth(20);
        let tracer = Tracer::new(&assembly.scene, &config);
        let mut errors = [0.0_f64; 4];
        for x in [14.8, 15.0, 15.2] {
            for z in [-2.0, -0.5, 0.5, 2.0] {
                for direction in [Vec3::y(), Vec3::new(0.002, 1.0, -0.001).normalize()] {
                    let origin = Vec3::new(x, -10.0, z);
                    let upper = z > 0.0;
                    let ray = launch(origin, direction);
                    let oracle = trace_oracle(erector.prescription(upper), origin, ray.direction, n);
                    let trace = tracer.trace_one(&ray, 0).unwrap();
                    assert!(trace.closes(OPTICAL_TOL), "{erector:?}: {trace:?}");
                    for state in [JonesVector::linear_horizontal(), JonesVector::linear_vertical()] {
                        assert!(
                            tracer
                                .trace_one_polarized(&ray, &state, 0)
                                .unwrap()
                                .trace
                                .closes(OPTICAL_TOL)
                        );
                    }
                    let (hit, path) = trace
                        .detector_hits
                        .iter()
                        .zip(&trace.paths)
                        .filter(|(hit, _)| hit.surface == exit)
                        .max_by(|(a, _), (b, _)| a.energy.total_cmp(&b.energy))
                        .expect("primary route reaches the detector");
                    assert!(
                        path.surface_ids().eq(routes[usize::from(upper)]),
                        "{erector:?} {origin:?} {direction:?}, got {:?}, wanted {:?}, energy {}",
                        path.surface_ids().collect::<Vec<_>>(),
                        routes[usize::from(upper)],
                        hit.energy
                    );
                    for (step, want) in path.steps.iter().zip(&oracle) {
                        assert_eq!(Some(step.kind), want.kind);
                        errors[0] = errors[0].max((step.point - want.point).norm());
                        errors[1] = errors[1].max((step.direction - want.direction).norm());
                        close(step.segment_mm, want.segment_mm, LENGTH_TOL);
                        close(step.n_before, want.index, OPTICAL_TOL);
                        errors[3] = errors[3].max((step.energy - want.power).abs());
                    }
                    let want = oracle[8];
                    errors[0] = errors[0].max((hit.point - want.point).norm());
                    errors[1] = errors[1].max((hit.direction - want.direction).norm());
                    let to_detector = (hit.point - path.steps.last().unwrap().point).norm();
                    let expected_opl = oracle.iter().map(|s| s.index * s.segment_mm).sum::<f64>();
                    errors[2] = errors[2].max((path.opl_mm() + to_detector - expected_opl).abs());
                    errors[3] = errors[3].max((hit.energy - want.power).abs());
                    if x == 15.0 && direction == Vec3::y() {
                        let expected_glass = oracle
                            .iter()
                            .filter(|s| s.index > 1.0)
                            .map(|s| s.segment_mm)
                            .sum::<f64>();
                        close(reported_glass, expected_glass, LENGTH_TOL);
                    }
                }
            }
        }
        eprintln!(
            "{erector:?} 24 rays: point, direction, OPL and power errors {errors:?}; glass {reported_glass:.10} mm"
        );
        assert!(errors[0] < LENGTH_TOL && errors[2] < LENGTH_TOL);
        assert!(errors[1] < OPTICAL_TOL && errors[3] < OPTICAL_TOL);
    }
}

fn flat_interface(scene: &mut Scene, z: f64, front: Arc<dyn Material>, back: Arc<dyn Material>) -> usize {
    scene.push(SceneSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
            .with_frame(Frame::looking_along(Vec3::new(0.0, 0.0, z), Vec3::z()).unwrap()),
        front,
        back,
    ))
}

fn energy_at(result: &taffeta_waveguide::TraceResult, id: usize) -> f64 {
    result
        .detector_hits
        .iter()
        .filter(|hit| hit.surface == id)
        .map(|hit| hit.energy)
        .sum()
}

#[test]
fn each_erector_transmitting_interface_balances_both_measured_outputs() {
    for erector in ERECTORS {
        let (assembly, _, n) = erector.build();
        let routes = erector.routes(&assembly);
        let origin = Vec3::new(15.0, -10.0, 2.0);
        let steps = trace_oracle(erector.prescription(true), origin, Vec3::y(), n);
        for i in [0, 3, 4, 7] {
            let at = steps[i].point;
            let direction = steps[i].direction;
            let face = assembly.scene.surface(routes[1][i]).unwrap();
            let (before, after) = if direction.dot(&face.surface.frame.axis()) > 0.0 {
                (&face.front, &face.back)
            } else {
                (&face.back, &face.front)
            };
            close(before.n(NM), steps[i].index, OPTICAL_TOL);
            close(after.n(NM), steps[i + 1].index, OPTICAL_TOL);
            let mut scene = Scene::new();
            scene.push(face.clone());
            let reflected = detector(&mut scene, at - 0.1 * direction, direction, before.clone());
            let transmitted = detector(&mut scene, at + 0.1 * direction, direction, after.clone());
            let config = config();
            let result = Tracer::new(&scene, &config)
                .trace_one(&launch(at - 0.05 * direction, direction), 0)
                .unwrap();
            let r = fresnel_reflectance(steps[i].index, steps[i + 1].index, 1.0, 1.0);
            assert!(result.closes(OPTICAL_TOL));
            close(energy_at(&result, reflected), r, OPTICAL_TOL);
            close(energy_at(&result, transmitted), 1.0 - r, OPTICAL_TOL);
        }
    }
}

#[test]
fn equal_index_cement_is_invisible_and_closes_the_ledger() {
    let glass = Arc::new(Constant::real("glass", 1.5));
    let cement = Arc::new(Constant::real("equal-index cement", 1.5));
    for with_joint in [false, true] {
        let mut scene = Scene::new();
        if with_joint {
            flat_interface(&mut scene, 0.0, glass.clone(), cement.clone());
            flat_interface(&mut scene, 0.2, cement.clone(), glass.clone());
        }
        let exit = detector(&mut scene, 3.0 * Vec3::z(), Vec3::z(), glass.clone());
        let ray = launch(-Vec3::z(), Vec3::new(0.6, 0.0, 0.8));
        let config = config();
        let result = Tracer::new(&scene, &config).trace_one(&ray, 0).unwrap();
        assert!(result.closes(OPTICAL_TOL));
        assert_eq!(result.detector_hits.len(), 1);
        let hit = &result.detector_hits[0];
        assert_eq!(hit.surface, exit);
        assert_eq!(result.paths[0].len(), if with_joint { 2 } else { 0 });
        close(hit.energy, 1.0, OPTICAL_TOL);
        close((hit.direction - ray.direction).norm(), 0.0, OPTICAL_TOL);
        close((hit.point - Vec3::new(3.0, 0.0, 3.0)).norm(), 0.0, LENGTH_TOL);
    }
}

#[test]
fn an_air_gap_has_the_closed_form_critical_angle_and_energy_partition() {
    let n: f64 = 1.5;
    let glass = Arc::new(Constant::real("glass", n));
    let air = Arc::new(Vacuum);
    let mut scene = Scene::new();
    flat_interface(&mut scene, 0.0, glass.clone(), air.clone());
    flat_interface(&mut scene, 1.0, air, glass.clone());
    let reflected = detector(&mut scene, -2.0 * Vec3::z(), Vec3::z(), glass.clone());
    let transmitted = detector(&mut scene, 3.0 * Vec3::z(), Vec3::z(), glass);
    let config = config();
    let tracer = Tracer::new(&scene, &config);
    let critical = (1.0 / n).asin();
    for offset_deg in [-1.0_f64, -0.25, 0.25, 1.0] {
        let angle = critical + offset_deg.to_radians();
        let (sin, cos) = angle.sin_cos();
        let result = tracer
            .trace_one(&launch(-Vec3::z(), xy(sin, 0.0) + cos * Vec3::z()), 0)
            .unwrap();
        assert!(result.closes(OPTICAL_TOL));
        assert!(result.cutoff < OPTICAL_TOL);
        let t = if offset_deg < 0.0 {
            let ct = (1.0 - (n * sin).powi(2)).sqrt();
            let r = fresnel_reflectance(n, 1.0, cos, ct);
            let first_reflection = result
                .detector_hits
                .iter()
                .zip(&result.paths)
                .find(|(hit, path)| hit.surface == reflected && path.len() == 1)
                .unwrap()
                .0;
            let first_transmission = result
                .detector_hits
                .iter()
                .zip(&result.paths)
                .find(|(hit, path)| hit.surface == transmitted && path.len() == 2)
                .unwrap()
                .0;
            close(first_reflection.energy, r, OPTICAL_TOL);
            close(first_transmission.energy, (1.0 - r).powi(2), OPTICAL_TOL);
            // Sum all incoherent internal round trips, with the same R at
            // both interfaces by reciprocity.
            (1.0 - r) / (1.0 + r)
        } else {
            assert_eq!(result.tir_count, 1);
            assert_eq!(
                result.paths[0].kinds().collect::<Vec<_>>(),
                [BranchKind::TotalInternalReflection]
            );
            0.0
        };
        close(energy_at(&result, transmitted), t, OPTICAL_TOL);
        close(energy_at(&result, reflected), 1.0 - t, OPTICAL_TOL);
        eprintln!(
            "critical {:.8} deg, offset {offset_deg:+.2} deg: transmitted {t:.10}",
            critical.to_degrees()
        );
    }
}

#[test]
fn both_compound_erectors_pass_the_p1_jones_pupil_pipeline() {
    let size = 8;
    let diameter = 1.0;
    let input = JonesVector::linear_45();
    for erector in ERECTORS {
        let (mut assembly, _, n) = erector.build();
        let routes = erector.routes(&assembly);
        let route_slices = routes.each_ref().map(<[_; 8]>::as_slice);
        let exit = detector(&mut assembly.scene, xy(0.0, DETECTOR_Y), Vec3::y(), Arc::new(Vacuum));
        let frame = Frame::from_tilts_deg(xy(15.0, -10.0), -90.0, 0.0, 0.0).unwrap();
        let spec = PrismPupilSpec {
            launch_frame: frame,
            size,
            diameter_mm: diameter,
            aperture: Aperture::rectangular(diameter + 0.01, diameter + 0.01),
            wavelength_nm: NM,
            detector: exit,
            routes: &route_slices,
            output_axes: [Vec3::x(), -Vec3::z()],
            ridge: None,
            field: Field::on_axis(),
            n_image: 1.0,
            bandwidth: Vec2::new(0.2, 0.2),
        };
        let pupil = trace_prism_pupil(&assembly.scene, &spec).unwrap();
        assert_eq!(pupil.samples().iter().flatten().count(), size * size);
        let mut reference = None;
        let mut coherent = [Index::new(0.0, 0.0); 2];
        let mut fields = Vec::new();
        for (i, sample) in pupil.samples().iter().enumerate() {
            let pitch = diameter / (size - 1) as f64;
            let point = |index: usize| index as f64 * pitch - diameter / 2.0;
            let origin = frame.to_global_point(xy(point(i % size), point(i / size)));
            let oracle = trace_oracle(erector.prescription(origin.z > 0.0), origin, Vec3::y(), n);
            let opl = oracle.iter().map(|s| s.index * s.segment_mm).sum::<f64>();
            let sample = sample.unwrap();
            close(sample.opd_mm, opl - *reference.get_or_insert(opl), LENGTH_TOL);
            let state = input.apply(&sample.jones);
            close(state.intensity(), oracle[8].power, OPTICAL_TOL);
            let phase = Index::from_polar(1.0, -TAU * sample.opd_mm / (NM * 1e-6));
            let field = [state.ex * phase, state.ey * phase];
            for (sum, component) in coherent.iter_mut().zip(field) {
                *sum += component;
            }
            fields.push(field);
        }
        let jones = pupil.for_polarization(input).unwrap();
        let psf = DiffractionPsf::from_jones_pupil(&jones, 32).unwrap();
        let mtf = Mtf::diffraction_jones(&jones);
        let expected_dc = coherent.iter().map(|z| z.norm_sqr()).sum::<f64>() / (size * size).pow(2) as f64;
        close(psf.at(16, 16), expected_dc, OPTICAL_TOL);
        let energy = fields.iter().flatten().map(|z| z.norm_sqr()).sum::<f64>();
        for (curve, stride) in [(&mtf.sagittal, 1), (&mtf.tangential, size)] {
            close(curve.values[0], 1.0, OPTICAL_TOL);
            let mut correlation = Index::new(0.0, 0.0);
            for (i, field) in fields.iter().enumerate() {
                if (if stride == 1 { i % size } else { i / size }) + 2 < size {
                    for (a, b) in field.iter().zip(fields[i + 2 * stride]) {
                        correlation += a.conj() * b;
                    }
                }
            }
            close(curve.values[2], correlation.norm() / energy, OPTICAL_TOL);
        }
        eprintln!(
            "{erector:?} pupil 64/64, PSF centre {expected_dc:.9}, MTF[2] {:.9}/{:.9}",
            mtf.sagittal.values[2], mtf.tangential.values[2]
        );
    }
}
