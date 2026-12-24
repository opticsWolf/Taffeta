//! Prints detector, coating and prism results as JSON, for the Python tests to
//! compare with.
//!
//! ```text
//! cargo run --release -p taffeta --example python_reference_detectors -- detectors
//! cargo run --release -p taffeta --example python_reference_detectors -- coatings
//! ```
//!
//! `test_detectors.py` and `test_prism_coatings.py` in `crates/taffeta-py/tests`
//! run this, build the same scenes and expect every number to be equal. A float is printed as text in its
//! shortest exact form, because JSON has no infinity.

use std::error::Error;
use std::sync::Arc;

use serde_json::{Value, json};
use taffeta::prism_pupil::{PrismPupilSpec, RidgeMask, trace_prism_pupil};
use taffeta_coatings::{
    CoatingLut, LayerSpec, LayerStack, MaterialRegistry, MetalMirror, NavetteCoating, PhaseCoatingSpec, PhaseLayer,
    optimize_phase_coating,
};
use taffeta_core::coating::{Coating, FresnelCoating};
use taffeta_core::fresnel::Index;
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::Absorbing;
use taffeta_core::irradiance::{MapGrid, SubBin};
use taffeta_core::material::{Constant, Material, Vacuum};
use taffeta_core::polarization::{ComplexField, JonesVector, Stokes};
use taffeta_core::{Aperture, CoatingSide, Frame, Ray, Surface, Vec2, Vec3};
use taffeta_materials::presets;
use taffeta_seq::analysis::{DiffractionPsf, JonesPupil, Mtf};
use taffeta_seq::field::Field;
use taffeta_waveguide::prism::{PrismBuilder, PrismSection};
use taffeta_waveguide::{
    Analyzer, BeamConfig, BeamLaunch, BeamTracer, CoherenceDetector, CoherenceMode, EdgeWalls, Face, GratingSpec,
    MergePolicy, Obliquity, PhasedBeamResult, Plate, ProjectingSensor, PupilGrid, RoofCoating, RoofPrism,
    RoofPrismBuilder, RoofedFace, Scene, SceneSurface, SensorLedger, SensorMap, SensorResponse, SlabBuilder,
    SourceGrid, TraceConfig, Tracer, WallBehaviour, amici_roof_with_coating, gaussian_coherence_length_mm,
    gaussian_coherence_weight, recover_linear_stokes, recover_stokes,
};

type Fallible<T> = Result<T, Box<dyn Error>>;

fn number(value: f64) -> Value {
    json!(format!("{value:?}"))
}

fn numbers(values: impl IntoIterator<Item = f64>) -> Value {
    values.into_iter().map(number).collect()
}

fn complex(values: impl IntoIterator<Item = Index>) -> Value {
    numbers(values.into_iter().flat_map(|z| [z.re, z.im]))
}

// ---------------------------------------------------------------- detectors

const LAMBDA_NM: f64 = 532.0;

fn constant(name: &str, index: f64) -> Arc<dyn Material> {
    Arc::new(Constant::real(name, index))
}

/// An absorbing detector plane as `taffeta.Detector` builds it.
fn detector(z_mm: f64, half: (f64, f64), centre_x: f64, tilt_deg: Option<(f64, f64, f64)>) -> Fallible<SceneSurface> {
    let origin = Vec3::new(0.0, 0.0, z_mm);
    let frame = match tilt_deg {
        Some((x, y, z)) => Frame::from_tilts_deg(origin, x, y, z)?,
        None => Frame::translation(origin)?,
    };
    let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(frame)
        .with_aperture(Aperture::rectangular(half.0, half.1).decentered(centre_x, 0.0));
    Ok(SceneSurface::new(surface, constant("air", 1.0), constant("air", 1.0)).detector())
}

/// A pupil expander whose replicas overlap, a flat detector above it, and a
/// tilted one far from every beam of the first cases.
fn expander() -> Fallible<(Plate, usize, usize)> {
    let grating = |half_width, centre, order| {
        let footprint = Aperture::rectangular(half_width, 3.0).decentered(centre, 0.0);
        GratingSpec::with_table(footprint, 380e-6, 0.0, vec![order])
    };
    let mut plate = SlabBuilder::new(constant("glass", 1.8), constant("air", 1.0), 1.0)?
        .size(14.0, 3.0)?
        .region(Face::Bottom, grating(2.5, 0.0, (1, 1.0))?)
        .region(Face::Top, grating(5.0, 7.0, (-1, 0.3))?)
        .walls(EdgeWalls::absorbing())
        .build()?;
    let eye = plate.scene.push(detector(5.0, (8.0, 3.0), 7.0, None)?);
    let tilted = plate
        .scene
        .push(detector(9.0, (4.0, 4.0), 0.0, Some((12.0, -25.0, 40.0)))?);
    Ok((plate, eye, tilted))
}

fn stokes(values: &[Stokes]) -> Value {
    numbers(values.iter().flat_map(|s| [s.s0, s.s1, s.s2, s.s3]))
}

fn sensor_ledger(ledger: &SensorLedger) -> Value {
    numbers([
        ledger.incident,
        ledger.response_loss,
        ledger.projected_away,
        ledger.obliquity_loss,
        ledger.analyzer_loss,
        ledger.outside,
        ledger.recorded,
        ledger.accounted(),
    ])
}

fn coherence(detector: &CoherenceDetector) -> Value {
    json!({
        "energy": numbers(detector.energy_map().iter().copied()),
        "stokes": stokes(detector.stokes_map()),
        "signal": numbers(detector.signal_map()),
        "channel": numbers(detector.channel(&Analyzer::circular_right())),
        "total": number(detector.total_energy()),
        "kept": [detector.kept_beams(), detector.kept_bytes()],
        "ledger": detector.ledger().map(|ledger| json!({
            "power": sensor_ledger(&ledger.power),
            "rest": numbers([ledger.interference, ledger.accounted()]),
        })),
    })
}

fn phase_trace(trace: &PhasedBeamResult) -> Fallible<Value> {
    let beams: Vec<_> = trace.detector_beams().collect();
    let position = [7.25, -0.5];
    let last = beams.last().ok_or("the expander delivered nothing")?;
    Ok(json!({
        "wavelength_nm": number(trace.wavelength_nm()),
        "delivered": number(trace.result().delivered),
        "surfaces": beams.iter().map(|(beam, _)| beam.surface).collect::<Vec<_>>(),
        "powers": numbers(beams.iter().map(|(beam, _)| beam.power)),
        "directions": numbers(beams.iter().flat_map(|(_, phase)| {
            let k = phase.incident_direction();
            [k.x, k.y, k.z]
        })),
        "fields": complex(beams.iter().flat_map(|(beam, _)| beam.field.iter().flat_map(|e| [e.x, e.y, e.z]))),
        "paths": numbers(beams.iter().map(|(_, phase)| phase.optical_path_mm(position))),
        "difference": number(last.1.difference_mm(beams[0].1, position)),
        "polygons": beams.iter().map(|(beam, _)| numbers(beam.polygon.iter().copied().flatten()))
            .collect::<Vec<_>>(),
        "holes": beams.iter().map(|(beam, _)| beam.holes.len()).collect::<Vec<_>>(),
    }))
}

/// A square plane wave of half-width 0.15 mm that starts just before the flat
/// detector.
fn wave(wavelength_nm: f64, direction: Vec3, field: ComplexField) -> Fallible<BeamLaunch> {
    let corners = [(6.85, -0.15), (7.15, -0.15), (7.15, 0.15), (6.85, 0.15)];
    let corners = corners.map(|(x, y)| Vec3::new(x, y, 4.95)).to_vec();
    Ok(BeamLaunch::new(corners, direction, wavelength_nm, 1.0)?.with_field(field))
}

/// A sensor with every feature: an anti-reflection stack on an absorbing
/// medium, an angular acceptance and a mosaic.
fn full_sensor() -> Fallible<ProjectingSensor> {
    let registry = MaterialRegistry::new()
        .with(constant("SiO2", 1.46))
        .with(constant("TiO2", 2.35));
    let stack = LayerStack::new(vec![LayerSpec::new("SiO2", 90.0), LayerSpec::new("TiO2", 45.0)]);
    let silicon = Constant {
        name: "silicon".into(),
        index: Index::new(4.1, 0.05),
    };
    let coating = NavetteCoating::new(Arc::new(stack), Arc::new(registry));
    Ok(ProjectingSensor::new()
        .with_response(SensorResponse::new(Arc::new(coating), Arc::new(silicon)))
        .with_obliquity(Obliquity::CosinePower(1.5))?
        .with_analyzer_mosaic(2, Analyzer::linear_set().to_vec())?)
}

fn detectors() -> Fallible<Value> {
    let (plate, eye, tilted) = expander()?;
    let scene = &plate.scene;
    let config = BeamConfig::default().with_merge(MergePolicy::None).with_polarized(true);
    let tracer = BeamTracer::new(scene, &config)?;

    // The replicas of one launch, in every mode.
    let corners = [(-2.0, -1.0), (2.0, -1.0), (2.0, 1.0), (-2.0, 1.0)];
    let corners = corners.map(|(x, y)| Vec3::new(x, y, -5.0)).to_vec();
    let state = JonesVector::from_sp(Index::new(0.8, 0.0), Index::new(0.0, 0.6));
    let launch = BeamLaunch::new(corners, Vec3::z(), LAMBDA_NM, 1.0)?.with_jones(state);
    let trace = tracer.trace_field_with_phase(&launch)?;
    let mut modes = Vec::new();
    for mode in [
        CoherenceMode::Incoherent,
        CoherenceMode::Coherent,
        CoherenceMode::partially_coherent(0.2)?,
    ] {
        let mut detector = CoherenceDetector::new(eye, 28, 6, (0.0, 14.0), (-3.0, 3.0), mode)?;
        detector.accumulate(scene, &trace, 0, 0)?;
        modes.push(coherence(&detector));
    }

    // Crossing beams on a sensor. The second pair interferes with the first.
    let (one, half) = (Index::new(1.0, 0.0), Index::new(0.3, 0.4));
    let zero = Index::default();
    let steep = ComplexField::new(one * 0.8, half, one * -0.6);
    let traces = |wavelength_nm| -> Fallible<Vec<PhasedBeamResult>> {
        Ok(vec![
            tracer.trace_field_with_phase(&wave(wavelength_nm, Vec3::z(), ComplexField::new(one, half, zero))?)?,
            tracer.trace_field_with_phase(&wave(
                wavelength_nm,
                Vec3::new(0.0, 0.004, 1.0),
                ComplexField::new(half, zero, zero),
            )?)?,
            tracer.trace_field_with_phase(&wave(wavelength_nm, Vec3::new(0.6, 0.0, 0.8), steep)?)?,
        ])
    };
    let (green, red) = (traces(LAMBDA_NM)?, traces(633.0)?);
    let mut crossing = Vec::new();
    for mode in [
        CoherenceMode::Incoherent,
        CoherenceMode::Coherent,
        CoherenceMode::partially_coherent(5.0)?,
    ] {
        let mut detector =
            CoherenceDetector::new(eye, 5, 3, (6.9, 7.3), (-0.12, 0.1), mode)?.with_sensor(full_sensor()?)?;
        detector.accumulate(scene, &green[0], 3, 1)?;
        detector.accumulate_complete_group(scene, green.iter().chain(&red), 4, 0)?;
        detector.accumulate(scene, &green[2], 3, 1)?;
        crossing.push(coherence(&detector));
    }

    // Ray hits on sensors: a two-colour source on the flat detector, and
    // oblique rays on the tilted one.
    let source = SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![500.0, 560.0])?
        .with_pupil(PupilGrid::square(2.0, 1.0, 9, 5)?)?;
    let trace_config = TraceConfig::deterministic();
    let rays = Tracer::new(scene, &trace_config);
    let launched = source.rays()?;
    let batch: Vec<Ray> = launched.iter().map(|ray| ray.ray).collect();
    let hits = rays.trace_polarized(
        &batch,
        &JonesVector::from_sp(Index::new(0.6, 0.0), Index::new(0.8, 0.0)),
    )?;
    let grid = MapGrid::new((0.0, 13.0), (-2.0, 2.0), 7, 4)?;
    let mut mosaic = SensorMap::new(eye, grid, full_sensor()?)?;
    for (ray, hit) in launched.iter().zip(&hits) {
        mosaic.accumulate(scene, &hit.trace, ray.ray.wavelength_nm)?;
    }

    let (sin, cos) = (0.28, 0.96);
    let slanted = (0..12)
        .map(|i| {
            let origin = Vec3::new(-1.0 + 0.2 * f64::from(i), 0.1 * f64::from(i) - 0.4, 6.0);
            Ray::new(origin, Vec3::new(sin, 0.0, cos), 610.0, 0.5)
        })
        .collect::<Result<Vec<_>, _>>()?;
    let hits = rays.trace_polarized(
        &slanted,
        &JonesVector::from_sp(Index::new(0.6, 0.0), Index::new(-0.8, 0.0)),
    )?;
    let bare =
        ProjectingSensor::new().with_response(SensorResponse::new(Arc::new(FresnelCoating), constant("glass", 1.5)));
    let mut spread =
        SensorMap::new(tilted, MapGrid::new((-3.0, 5.0), (-4.0, 4.0), 5, 6)?, bare)?.with_sub_bin(SubBin::CloudInCell);
    for hit in &hits {
        spread.accumulate(scene, &hit.trace, 610.0)?;
    }
    let sensor_map = |map: &SensorMap| {
        json!({
            "signal": numbers(map.signal_map().iter().copied()),
            "stokes": stokes(map.stokes_map()),
            "channels": Analyzer::full_set().iter().map(|a| numbers(map.channel(a))).collect::<Vec<_>>(),
            "ledger": sensor_ledger(map.ledger()),
        })
    };

    let six = [0.31, 0.22, 0.17, 0.26, 0.4, 0.08];
    Ok(json!({
        "trace": phase_trace(&trace)?,
        "modes": modes,
        "crossing": crossing,
        "maps": [sensor_map(&mosaic), sensor_map(&spread)],
        "recovered": [
            numbers(recover_linear_stokes([six[0], six[1], six[2], six[3]])),
            stokes(&[recover_stokes(six)]),
        ],
        "analyzers": Analyzer::full_set().iter().map(|a| {
            let j = a.jones();
            complex([j.a, j.b, j.c, j.d])
        }).collect::<Vec<_>>(),
        "coherence": numbers([
            gaussian_coherence_length_mm(LAMBDA_NM, 0.2),
            gaussian_coherence_weight(0.4, LAMBDA_NM, 0.2),
        ]),
    }))
}

// ------------------------------------------------------- coatings and prisms

/// The exit detector of a prism whose beam leaves along `-x`.
fn exit_detector(origin: Vec3) -> Fallible<SceneSurface> {
    let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::from_tilts_deg(origin, 0.0, -90.0, 0.0)?)
        .with_aperture(Aperture::rectangular(40.0, 40.0));
    Ok(SceneSurface::new(surface, constant("air", 1.0), constant("air", 1.0)).detector())
}

fn mtf(curves: &Mtf) -> Value {
    json!([&curves.tangential, &curves.sagittal].map(|curve| json!({
        "frequencies": numbers(curve.frequencies_cpmm.iter().copied()),
        "values": numbers(curve.values.iter().copied()),
        "cutoff": number(curve.cutoff_cpmm),
    })))
}

fn image(pupil: &JonesPupil) -> Fallible<Value> {
    let psf = DiffractionPsf::from_jones_pupil(pupil, 32)?;
    Ok(json!({
        "mtf": mtf(&Mtf::diffraction_jones(pupil)),
        "strehl": number(psf.strehl),
        "spacing": numbers([psf.spacing_mm.x, psf.spacing_mm.y]),
        "psf": numbers(psf.samples.iter().copied()),
    }))
}

/// The pupil through a prism at each wavelength, and the image it makes.
fn prism_images(
    scene: &mut Scene,
    routes: &[&[usize]],
    launch_x_mm: f64,
    ridge: Option<RidgeMask>,
    wavelengths_nm: &[f64],
) -> Fallible<Value> {
    let detector = scene.push(exit_detector(Vec3::new(-20.0, 13.0, 0.0))?);
    let mut images = Vec::new();
    for &wavelength_nm in wavelengths_nm {
        let spec = PrismPupilSpec {
            launch_frame: Frame::from_tilts_deg(Vec3::new(launch_x_mm, -8.0, 0.0), -90.0, 0.0, 0.0)?,
            size: 12,
            diameter_mm: 6.0,
            aperture: Aperture::circular(2.9),
            wavelength_nm,
            detector,
            routes,
            output_axes: [Vec3::y(), Vec3::z()],
            ridge,
            field: Field::on_axis(),
            n_image: 1.0,
            bandwidth: Vec2::new(0.2, 0.15),
        };
        let pupil = trace_prism_pupil(scene, &spec)?;
        let samples = pupil.samples();
        let input = JonesVector::new(Index::new(0.6, 0.0), Index::new(0.0, -0.8));
        images.push(json!({
            "transmits": samples.iter().map(Option::is_some).collect::<Vec<_>>(),
            "jones": complex(samples.iter().flatten().flat_map(|s| [s.jones.a, s.jones.b, s.jones.c, s.jones.d])),
            "opd": numbers(samples.iter().flatten().map(|s| s.opd_mm)),
            "ridge": numbers(samples.iter().flatten().map(|s| s.ridge_amplitude)),
            "image": image(&pupil.for_polarization(input)?)?,
        }));
    }
    Ok(images.into())
}

fn roof_images(mut prism: RoofPrism, launch_x_mm: f64, ridge_mm: f64, wavelengths_nm: &[f64]) -> Fallible<Value> {
    let id = |role| prism.surface(role).ok_or("the prism lacks a face");
    let (entrance, exit) = (id(RoofedFace::Entrance)?, id(RoofedFace::Exit)?);
    let (a, b) = (id(RoofedFace::RoofA)?, id(RoofedFace::RoofB)?);
    let routes = [[a, b], [b, a]].map(|roof| {
        let mut route = vec![entrance];
        route.extend(prism.surface(RoofedFace::Reflecting));
        route.extend(roof);
        route.push(exit);
        route
    });
    let ridge = RidgeMask {
        ridge: prism.ridge(),
        width_mm: ridge_mm,
    };
    let routes = routes.each_ref().map(Vec::as_slice);
    prism_images(prism.scene_mut(), &routes, launch_x_mm, Some(ridge), wavelengths_nm)
}

fn coatings() -> Fallible<Value> {
    let catalogue = presets();
    let glass = catalogue.get("N-BK7").ok_or("no N-BK7")?;
    let registry = MaterialRegistry::new()
        .with(catalogue.get("fused silica").ok_or("no fused silica")?)
        .with(catalogue.get("diamond").ok_or("no diamond")?);

    let mut metals = Vec::new();
    for metal in [MetalMirror::Silver, MetalMirror::Aluminum] {
        for wavelength_nm in [400.0, 532.0, 587.6, 700.0] {
            let index = metal.index(wavelength_nm).ok_or("outside the metal's band")?;
            let power = metal.try_response(0.7, wavelength_nm, Index::new(1.52, 0.0), Index::default(), true)?;
            metals.push(numbers([index.re, index.im, power.rs, power.rp, power.ts, power.tp]));
        }
    }

    // A phase design with one fixed film, on a small grid.
    let layers = [
        ("fused silica", 8.0, 150.0),
        ("diamond", 60.0, 60.0),
        ("fused silica", 8.0, 150.0),
    ];
    let layers = layers.map(|(material, min_nm, max_nm)| PhaseLayer {
        material,
        min_nm,
        max_nm,
    });
    let design = optimize_phase_coating(
        &PhaseCoatingSpec {
            layers: &layers,
            wavelengths_nm: &[524.0, 532.0, 540.0],
            incidence_cosines: &[0.649, 0.653, 0.657],
            incident: &*glass,
            exit: &Vacuum,
            reflectance_floor: 0.999,
        },
        &registry,
    )?;

    // The design on both roofs, and every other treatment.
    let direct: Arc<dyn Coating> = Arc::new(NavetteCoating::new(design.stack.clone(), registry.clone()));
    let lut: Arc<dyn Coating> = Arc::new(
        CoatingLut::builder(design.stack.clone(), registry, &*glass, &Vacuum)
            .angle_intervals(127)
            .wavelength_range_nm(523.0, 541.0, 3.0)
            .build()?,
    );
    let stack = |coating: &Arc<dyn Coating>, side| RoofCoating::Stack {
        coating: Arc::clone(coating),
        side,
    };
    let silver = || Arc::new(MetalMirror::Silver);
    let mut amici = Vec::new();
    for coating in [
        RoofCoating::Bare,
        RoofCoating::IdealPhaseCorrected,
        stack(&direct, CoatingSide::Front),
        stack(&direct, CoatingSide::Back),
        RoofCoating::Mirror {
            coating: silver(),
            side: CoatingSide::Front,
        },
    ] {
        let prism = amici_roof_with_coating(30.0, 20.0, coating)?;
        amici.push(roof_images(prism, 13.0, 0.4, &[532.0])?);
    }
    let air: Arc<dyn Material> = Arc::new(Vacuum);
    let roof_pentaprism = RoofPrismBuilder::pentaprism(Arc::clone(&glass), Arc::clone(&air), 25.0)?
        .length_mm(18.0)?
        .roof_coating(stack(&lut, CoatingSide::Front))?
        .reflector_coating(silver(), CoatingSide::Front)?
        .build()?;

    // A flat pentaprism with an aluminum and a silver reflector.
    let metal = |metal| WallBehaviour::CoatedMirror {
        coating: Arc::new(metal),
        side: CoatingSide::Front,
    };
    let mut flat = PrismBuilder::new(glass, air, PrismSection::pentaprism(25.0)?)
        .face(1, metal(MetalMirror::Aluminum))?
        .face(3, metal(MetalMirror::Silver))?
        .build()?;
    let ids = flat.faces().to_vec();
    let route = [ids[0], ids[3], ids[1], ids[4]];
    let flat = prism_images(&mut flat.scene, &[&route], 11.0, None, &[532.0])?;

    // A pupil given sample by sample.
    let fields: Vec<_> = (0..36)
        .map(|i| {
            let t = f64::from(i);
            JonesVector::new(Index::new(1.0, 0.02 * t), Index::new(0.3, -0.01 * t))
        })
        .collect();
    let free = JonesPupil::new(6, &fields, Field::angle(1.0, 2.0), 610.0, 1.33, Vec2::new(0.1, 0.12))?;

    Ok(json!({
        "metals": metals,
        "design": {
            "thicknesses": numbers(design.stack.layers().iter().map(|layer| layer.thickness_nm)),
            "metrics": numbers([design.max_retardance_rad, design.min_reflectance]),
        },
        "amici": amici,
        "roof_pentaprism": roof_images(roof_pentaprism, 11.0, 0.0, &[524.0, 540.0])?,
        "flat_pentaprism": flat,
        "free": image(&free)?,
    }))
}

fn main() -> Fallible<()> {
    let value = match std::env::args().nth(1).as_deref() {
        Some("detectors") => detectors()?,
        Some("coatings") => coatings()?,
        _ => return Err("give the group to print: detectors or coatings".into()),
    };
    println!("{value}");
    Ok(())
}
