//! Prints ghost, hero-footprint and assembly results as JSON, for the Python
//! tests to compare with.
//!
//! ```text
//! cargo run --release -p taffeta --example python_reference_ghosts -- ghost
//! ```
//!
//! The tests in `crates/taffeta-py/tests` build the same systems in Python and
//! expect every number to be equal. A float is printed as text in its shortest
//! exact form, because JSON has no infinity.

use std::error::Error;
use std::sync::Arc;

use serde_json::{Value, json};
use taffeta::prism_optics::beamsplitter_cube;
use taffeta_color::{Observer, illuminant_d65};
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::Absorbing;
use taffeta_core::irradiance::{DifferentialEstimator, IrradianceMap};
use taffeta_core::material::Constant;
use taffeta_core::material::MaterialLibrary;
use taffeta_core::nalgebra::Complex;
use taffeta_core::polarization::JonesVector;
use taffeta_core::sampling::{SpectralLine, SpectralSource, Spectrum};
use taffeta_core::{Aperture, Frame, Ray, Surface, Vec3};
use taffeta_materials::presets::presets;
use taffeta_seq::analysis::ghost::{
    GhostAnalysis, GhostFocus, GhostLeg, GhostLight, GhostOptions, GhostPath, GhostRoute, GhostScreen, GhostSite,
    GhostStation, RouteAnalysis, RouteFocus, RouteSite, RouteSpot, RouteStation,
};
use taffeta_seq::builder::{Grating, Row, SystemBuilder};
use taffeta_seq::{Field, SequentialSystem};
use taffeta_waveguide::hero::{HeroConfig, HeroDensity, HeroImportance, HeroTraceResult};
use taffeta_waveguide::plate::WallBehaviour;
use taffeta_waveguide::prism::{Prism, PrismBuilder, PrismSection};
use taffeta_waveguide::scene::{Scene, SceneSurface};
use taffeta_waveguide::solid::{HalfSpace, PolyhedronBuilder};
use taffeta_waveguide::source::{StochasticSource, WavelengthDomain};
use taffeta_waveguide::{Assembly, AssemblyBuilder, Eyebox, FaceRef, Joint, TraceConfig, Tracer};

/// The helium d line, nm.
const NM: f64 = 587.5618;

fn number(value: f64) -> Value {
    json!(format!("{value:?}"))
}

fn optional(value: Option<f64>) -> Value {
    value.map_or(Value::Null, number)
}

fn leg(value: GhostLeg) -> &'static str {
    match value {
        GhostLeg::Outbound => "outbound",
        GhostLeg::FirstReflection => "first_reflection",
        GhostLeg::Return => "return",
        GhostLeg::SecondReflection => "second_reflection",
        GhostLeg::Between => "between",
        GhostLeg::ThirdReflection => "third_reflection",
        GhostLeg::SecondReturn => "second_return",
        GhostLeg::FourthReflection => "fourth_reflection",
        GhostLeg::Final => "final",
    }
}

fn focus(value: &GhostFocus) -> Value {
    json!([
        value.after_surface,
        leg(value.leg),
        number(value.distance_mm),
        value.in_element
    ])
}

fn light(value: &GhostLight) -> Value {
    json!([
        number(value.power),
        number(value.rms_radius_mm),
        number(value.geometric_peak),
        optional(value.diffraction_peak),
        number(value.concentration),
        number(value.peak()),
    ])
}

fn station(value: &GhostStation) -> Value {
    let (kind, surface, at, inner) = match value.site {
        GhostSite::Surface { surface, leg: at } => ("surface", Some(surface), at, None),
        GhostSite::InElement(inner) => ("in_element", None, inner.leg, Some(inner)),
    };
    json!([kind, surface, leg(at), inner.as_ref().map(focus), light(&value.light)])
}

fn screen(value: &GhostScreen) -> Value {
    json!({
        "wavelength_nm": number(value.wavelength_nm),
        "pupil_radius_mm": number(value.pupil_radius_mm),
        "surfaces": value.surfaces,
        "ghosts": value.ghosts.iter().map(|g| json!({
            "path": [g.path.first, g.path.second],
            "reflectance": [number(g.reflectance.0), number(g.reflectance.1)],
            "image_radius_mm": number(g.image_radius_mm),
            "image_area_mm2": number(g.image_area_mm2),
            "image_defocus_mm": optional(g.image_defocus_mm),
            "foci": g.foci.iter().map(focus).collect::<Vec<_>>(),
            "score": number(g.score),
        })).collect::<Vec<_>>(),
    })
}

/// The fourth-order part of an analysis.
fn fourth_order(value: &GhostAnalysis) -> Value {
    let pair = |path: GhostPath| [path.first, path.second];
    json!({
        "screen": value.screen.fourth_order.iter().map(|g| json!({
            "again": g.again.map(pair),
            "path": pair(g.path),
            "reflectance": [number(g.reflectance.0), number(g.reflectance.1)],
            "again_reflectance": g.again_reflectance.map(|(a, b)| [number(a), number(b)]),
            "foci": g.foci.iter().map(focus).collect::<Vec<_>>(),
            "score": number(g.score),
            "internal_peak": number(g.internal_peak),
        })).collect::<Vec<_>>(),
        "traced": value.traced.iter().map(|g| json!([
            pair(g.path),
            g.again.map(pair),
            g.image.as_ref().map(light),
            g.stations.iter().map(station).collect::<Vec<_>>(),
        ])).collect::<Vec<_>>(),
        "findings": value.findings.iter().map(|f| {
            json!([pair(f.path), f.again.map(pair), station(&f.station)])
        }).collect::<Vec<_>>(),
    })
}

fn analysis(value: &GhostAnalysis) -> Value {
    json!({
        "screen": screen(&value.screen),
        "traced": value.traced.iter().map(|g| json!({
            "path": [g.path.first, g.path.second],
            "image": g.image.as_ref().map(light),
            "stations": g.stations.iter().map(station).collect::<Vec<_>>(),
        })).collect::<Vec<_>>(),
        "findings": value.findings.iter().map(|f| {
            json!([[f.path.first, f.path.second], station(&f.station)])
        }).collect::<Vec<_>>(),
    })
}

fn lens(builder: SystemBuilder, image_mm: f64) -> Result<SequentialSystem, Box<dyn Error>> {
    Ok(builder
        .build(&MaterialLibrary::new())?
        .with_image_plane(image_mm, None)?)
}

/// Six surfaces, 15 ghosts, with model glasses.
fn triplet() -> Result<SequentialSystem, Box<dyn Error>> {
    lens(
        SystemBuilder::new()
            .row(Row::new(30.0189, 4.0).index(1.62041))
            .row(Row::new(-63.0945, 4.21698))
            .row(Row::new(-18.2466, 4.0).index(1.62004))
            .row(Row::new(31.338, 2.17393).semi_diameter(4.0))
            .row(Row::new(623.507, 4.0).index(1.62041))
            .row(Row::new(-16.4225, 43.5928))
            .with_stop(3),
        43.5928,
    )
}

/// A singlet whose ghost focuses inside its glass.
fn inner_focus() -> Result<SequentialSystem, Box<dyn Error>> {
    lens(
        SystemBuilder::new()
            .row(Row::new(50.0, 15.0).index(1.5).semi_diameter(5.0))
            .row(Row::new(-20.0, 30.0))
            .with_stop(0),
        30.0,
    )
}

/// A lens, a fold mirror and a plate whose rear face is a grating.
fn folded() -> Result<SequentialSystem, Box<dyn Error>> {
    lens(
        SystemBuilder::new()
            .row(Row::new(60.0, 5.0).index(1.5).semi_diameter(6.0))
            .row(Row::new(-80.0, 20.0).semi_diameter(8.0))
            .row(
                Row::new(0.0, 20.0)
                    .mirror()
                    .semi_diameter(12.0)
                    .tilt_deg(Vec3::new(45.0, 0.0, 0.0)),
            )
            .row(Row::new(0.0, 3.0).index(1.5).semi_diameter(9.0))
            .row(Row::new(0.0, 60.0).grating(Grating::new(0.005, 1)).semi_diameter(9.0))
            .with_stop(0),
        60.0,
    )
}

fn way(route: &GhostRoute) -> Value {
    let steps: Vec<_> = route.steps().iter().map(|s| (s.surface, s.backward)).collect();
    json!([
        steps,
        route.reflections(),
        route.orders(),
        route.wrong_orders(),
        route.has_known_power()
    ])
}

fn route_focus(value: &RouteFocus) -> Value {
    json!([
        value.after_step,
        value.after_surface,
        number(value.distance_mm),
        value.point.iter().map(|&x| number(x)).collect::<Vec<_>>(),
        value.in_element,
    ])
}

fn route_spot(value: &RouteSpot) -> Value {
    json!([
        number(value.centroid_mm.x),
        number(value.centroid_mm.y),
        number(value.rms_radius_mm),
        value.rays,
    ])
}

fn route_station(value: &RouteStation) -> Value {
    let (step, surface, inner) = match &value.site {
        RouteSite::Surface { step, surface } => (*step, Some(*surface), None),
        RouteSite::InElement(at) => (at.after_step, None, Some(route_focus(at))),
    };
    json!([step, surface, inner, light(&value.light)])
}

fn routes(value: &RouteAnalysis) -> Value {
    json!({
        "pupil_radius_mm": number(value.pupil_radius_mm),
        "gradient_gaps": value.gradient_gaps,
        "screened": value.screened.iter().map(|g| json!([
            way(&g.route),
            optional(g.power),
            g.spot.as_ref().map(route_spot),
            optional(g.image_area_mm2),
            g.foci.iter().map(route_focus).collect::<Vec<_>>(),
            optional(g.score),
            number(g.internal_peak),
        ])).collect::<Vec<_>>(),
        "traced": value.traced.iter().map(|g| json!([
            way(&g.route),
            g.spot.as_ref().map(route_spot),
            g.image.as_ref().map(light),
            g.stations.iter().map(route_station).collect::<Vec<_>>(),
        ])).collect::<Vec<_>>(),
        "findings": value.findings.iter().map(|f| {
            json!([way(&f.route), route_station(&f.station)])
        }).collect::<Vec<_>>(),
    })
}

/// The refusals a Python caller can reach, by name.
fn refusals() -> Result<Value, Box<dyn Error>> {
    let mirror = lens(
        SystemBuilder::new().row(Row::new(-100.0, 50.0).mirror().semi_diameter(5.0)),
        50.0,
    )?;
    let tilted = lens(
        SystemBuilder::new()
            .row(Row::new(80.0, 4.0).index(1.5).semi_diameter(5.0))
            .row(Row::new(-80.0, 70.0).tilt_deg(taffeta_core::Vec3::new(1.0, 0.0, 0.0))),
        70.0,
    )?;
    let mut open = triplet()?;
    open.surfaces.pop();
    let message = |system: &SequentialSystem, pupil: Option<f64>| {
        GhostScreen::with_pupil_radius(system, NM, pupil)
            .map(|_| String::new())
            .unwrap_or_else(|error| error.to_string())
    };
    Ok(json!({
        "mirror": message(&mirror, None),
        "tilted": message(&tilted, None),
        "open": message(&open, None),
        "pupil": message(&triplet()?, Some(-1.0)),
    }))
}

fn ghost() -> Result<Value, Box<dyn Error>> {
    let cooke = taffeta_seq::presets::cooke_triplet_50mm(&presets())?.with_image_plane(42.0, None)?;
    let changed = GhostOptions {
        top_k: 15,
        trace_internal_foci: false,
        field: Some(Field::angle_y(3.0)),
        pupil_radius_mm: Some(4.0),
        rings: 8,
        grid: 32,
        surface_concentration_limit: 0.5,
        ..GhostOptions::default()
    };
    let fourth = GhostOptions {
        fourth_order_top_k: 4,
        surface_concentration_limit: 0.0,
        ..GhostOptions::default()
    };
    let polarized = GhostOptions {
        polarization: Some(JonesVector::new(Complex::new(1.0, 0.0), Complex::new(0.5, -2.0))),
        beam_radius_mm: Some(6.5),
        ..changed
    };
    let followed = GhostOptions {
        top_k: 10,
        rings: 8,
        pupil_radius_mm: Some(4.0),
        surface_concentration_limit: 0.0,
        unlisted_orders: 1,
        ..GhostOptions::default()
    };
    let narrow = GhostOptions {
        top_k: 0,
        pupil_radius_mm: Some(1.0),
        ..GhostOptions::default()
    };
    Ok(json!({
        "triplet": analysis(&GhostAnalysis::compute(&triplet()?, NM, &GhostOptions::default())?),
        "cooke": analysis(&GhostAnalysis::compute(&cooke, NM, &changed)?),
        "fourth_order": fourth_order(&GhostAnalysis::compute(&triplet()?, NM, &fourth)?),
        "polarized": analysis(&GhostAnalysis::compute(&cooke, NM, &polarized)?),
        "inner_focus": analysis(&GhostAnalysis::compute(&inner_focus()?, NM, &narrow)?),
        "screen": screen(&GhostScreen::with_pupil_radius(&triplet()?, NM, Some(3.0))?),
        "routes": routes(&RouteAnalysis::compute(&folded()?, NM, &followed)?),
        "refusals": refusals()?,
    }))
}

/// The equilateral N-SF11 prism with one tilted detector.
fn hero_scene() -> Result<(Scene, usize), Box<dyn Error>> {
    let glass = presets().get("N-SF11").ok_or("no N-SF11")?;
    let air: Arc<dyn taffeta_core::Material> = Arc::new(Constant::real("air", 1.0));
    let mut prism = PrismBuilder::new(glass, Arc::clone(&air), PrismSection::equilateral(20.0)?)
        .length_mm(20.0)?
        .build()?;
    let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::from_tilts_deg(Vec3::new(0.0, 0.0, -25.0), 0.0, -45.0, 0.0)?)
        .with_aperture(Aperture::rectangular(50.0, 50.0).decentered(0.0, 0.0));
    let detector = prism.scene.push(
        SceneSurface::new(surface, Arc::clone(&air), air)
            .detector()
            .named("prism_det"),
    );
    Ok((prism.scene, detector))
}

/// The footprints of a batch in hit order.
fn footprints(results: &[HeroTraceResult<4>]) -> Value {
    let (mut du, mut dv, mut folded, mut valid) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for result in results {
        for hit in result.detector_footprints() {
            for slot in hit {
                du.extend([number(slot.du.x), number(slot.du.y)]);
                dv.extend([number(slot.dv.x), number(slot.dv.y)]);
                folded.push(slot.folded);
                valid.push(slot.valid);
            }
        }
    }
    let weights: Vec<Value> = results
        .iter()
        .flat_map(|r| r.detector_hits.iter().flat_map(|h| h.weights.map(number)))
        .collect();
    json!({ "du": du, "dv": dv, "folded": folded, "valid": valid, "weights": weights })
}

fn map(value: &IrradianceMap) -> Value {
    let report = value.energy_report;
    json!({
        "values": value.values.iter().copied().map(number).collect::<Vec<_>>(),
        "energy": number(value.energy()),
        "peak": number(value.peak()),
        "hit_energy": number(report.hit_energy),
        "outside_energy": number(report.outside_energy),
        "invalid_rays": report.invalid_rays,
    })
}

fn hero() -> Result<Value, Box<dyn Error>> {
    let (scene, detector) = hero_scene()?;
    let (wavelengths, powers) = illuminant_d65();
    let d65: Vec<(f64, f64)> = wavelengths.iter().copied().zip(powers.iter().copied()).collect();
    let line = SpectralLine::tabulated(Spectrum::new(&d65)?, 1.0)?;
    let domain = WavelengthDomain::Spectral(SpectralSource::single(line)?);
    let importance = HeroImportance::new(
        &domain,
        &HeroDensity::Color {
            observer: Observer::Cie1931_2deg,
        },
    )?;
    let source = StochasticSource::with_axes(
        Vec3::new(-18.0, 5.0, 0.0),
        Vec3::new(0.95, 0.312_249_9, 0.0),
        Vec3::z(),
        550.0,
    )?
    .with_wavelength(domain)?;
    let rays = source.sample_hero_batch::<4>(64, 7, &importance)?;
    let eyebox = Eyebox::new(detector, 16, 16, (-50.0, 50.0), (-50.0, 50.0), 1, 1)?;
    let jones = JonesVector::linear_horizontal();
    let deterministic = TraceConfig::deterministic();
    let roulette = TraceConfig::roulette(11);

    let case = |results: Vec<HeroTraceResult<4>>| -> Result<Value, Box<dyn Error>> {
        let estimate = eyebox.irradiance_map_hero_differentials(&DifferentialEstimator::new(), &scene, &results)?;
        Ok(json!({ "footprints": footprints(&results), "map": map(&estimate) }))
    };
    let tracer = Tracer::new(&scene, &deterministic).with_differential_cell_area(0.02);
    let lucky = Tracer::new(&scene, &roulette).with_differential_cell_area(0.02);
    Ok(json!({
        "split": case(tracer.trace_hero(&rays, &HeroConfig::for_colour())?)?,
        "terminate": case(tracer.trace_hero(&rays, &HeroConfig::for_flux())?)?,
        "polarized": case(tracer.trace_hero_polarized(&rays, &jones, &HeroConfig::for_colour())?)?,
        "roulette": case(lucky.trace_hero(&rays, &HeroConfig::for_colour())?)?,
    }))
}

/// The rays of the assembly cases, as the Python test builds them.
fn assembly_rays() -> Result<Vec<Ray>, Box<dyn Error>> {
    let mut rays = Vec::new();
    for step in 0..8 {
        for z in [-2.0, 2.0] {
            let y = 1.5 + f64::from(step);
            rays.push(Ray::new(Vec3::new(-10.0, y, z), Vec3::new(1.0, 0.01, 0.005), NM, 1.0)?);
        }
    }
    Ok(rays)
}

/// Adds the two screens and traces the rays through an assembly's scene.
fn assembly_trace(mut scene: Scene) -> Result<Value, Box<dyn Error>> {
    let air: Arc<dyn taffeta_core::Material> = Arc::new(Constant::real("air", 1.0));
    for (name, z, tilt_x, tilt_y) in [("through", 45.0, 0.0, 45.0), ("reflected", -20.0, -45.0, 0.0)] {
        let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(Frame::from_tilts_deg(Vec3::new(0.0, 0.0, z), tilt_x, tilt_y, 0.0)?)
            .with_aperture(Aperture::rectangular(80.0, 80.0).decentered(0.0, 0.0));
        scene.push(
            SceneSurface::new(surface, Arc::clone(&air), Arc::clone(&air))
                .detector()
                .named(name),
        );
    }
    let names: Vec<Value> = scene.surfaces().iter().map(|surface| json!(surface.name)).collect();
    let results = Tracer::new(&scene, &TraceConfig::deterministic().recording(4)).trace(&assembly_rays()?)?;
    let paths: Vec<Value> = results
        .iter()
        .flat_map(|result| &result.paths)
        .map(|path| {
            json!({
                "surfaces": path.steps.iter().map(|step| step.surface).collect::<Vec<_>>(),
                "energies": path.steps.iter().map(|step| number(step.energy)).collect::<Vec<_>>(),
                "points": path.steps.iter()
                    .map(|step| step.point.iter().copied().map(number).collect::<Vec<_>>())
                    .collect::<Vec<_>>(),
            })
        })
        .collect();
    Ok(json!({
        "names": names,
        "delivered": results.iter().map(|r| number(r.delivered)).collect::<Vec<_>>(),
        "absorbed": results.iter().map(|r| number(r.absorbed)).collect::<Vec<_>>(),
        "escaped": results.iter().map(|r| number(r.escaped)).collect::<Vec<_>>(),
        "interactions": results.iter().map(|r| r.interactions).collect::<Vec<_>>(),
        "paths": paths,
    }))
}

/// A built assembly with its parts and joints.
fn assembled(assembly: Assembly) -> Result<Value, Box<dyn Error>> {
    let parts: Vec<Value> = assembly
        .parts()
        .iter()
        .map(|part| {
            json!([
                part.name(),
                part.faces(),
                part.owned_faces().collect::<Vec<_>>(),
                part.ends(),
            ])
        })
        .collect();
    let joints = json!(assembly.joints());
    let mut value = assembly_trace(assembly.scene)?;
    value["parts"] = json!(parts);
    value["joints"] = joints;
    Ok(value)
}

/// A square prism 10 mm on a side, its lower left corner at `x`.
fn square(x: f64, glass: &Arc<dyn taffeta_core::Material>) -> Result<Prism, Box<dyn Error>> {
    let air: Arc<dyn taffeta_core::Material> = Arc::new(Constant::real("air", 1.0));
    let section = PrismSection::new(vec![(x, 0.0), (x + 10.0, 0.0), (x + 10.0, 10.0), (x, 10.0)])?;
    Ok(PrismBuilder::new(Arc::clone(glass), air, section)
        .length_mm(10.0)?
        .build()?)
}

/// The catalogue's beamsplitter cube, two slabs with an air gap, and a prism
/// cemented to a box given as half-spaces.
fn assembly() -> Result<Value, Box<dyn Error>> {
    let cube = beamsplitter_cube(&presets(), 25.0)?;
    let parts: Vec<Value> = cube
        .parts
        .iter()
        .map(|part| json!([part.name, part.faces, part.ends]))
        .collect();
    let mut cube_value = assembly_trace(cube.scene)?;
    cube_value["parts"] = json!(parts);

    let crown: Arc<dyn taffeta_core::Material> = Arc::new(Constant::real("crown", 1.5));
    let flint: Arc<dyn taffeta_core::Material> = Arc::new(Constant::real("flint", 1.7));
    let air: Arc<dyn taffeta_core::Material> = Arc::new(Constant::real("air", 1.0));
    let gap = AssemblyBuilder::new()
        .prism("first", &square(0.0, &crown)?)?
        .prism("second", &square(10.5, &flint)?)?
        .joint(Joint::air_gap(FaceRef::new(0, 1), FaceRef::new(1, 3), 0.5))
        .build()?;

    let spaces = [
        ([-1.0, 0.0, 0.0], -10.0),
        ([1.0, 0.0, 0.0], 15.0),
        ([0.0, -1.0, 0.0], 0.0),
        ([0.0, 1.0, 0.0], 10.0),
        ([0.0, 0.0, -1.0], 5.0),
        ([0.0, 0.0, 1.0], 5.0),
    ]
    .into_iter()
    .map(|([x, y, z], offset)| HalfSpace::new(Vec3::new(x, y, z), offset, WallBehaviour::Polished))
    .collect::<Result<Vec<_>, _>>()?;
    let solid = PolyhedronBuilder::from_half_spaces(flint, air, spaces)?
        .named("box")
        .build()?;
    let cemented = AssemblyBuilder::new()
        .prism("prism", &square(0.0, &crown)?)?
        .polyhedron("box", &solid)?
        .joint(Joint::cemented(FaceRef::new(0, 1), FaceRef::new(1, 0)).named("cement"))
        .build()?;

    Ok(json!({ "cube": cube_value, "gap": assembled(gap)?, "solid": assembled(cemented)? }))
}

fn main() -> Result<(), Box<dyn Error>> {
    let which = std::env::args().nth(1).unwrap_or_default();
    let value = match which.as_str() {
        "ghost" => ghost()?,
        "hero" => hero()?,
        "assembly" => assembly()?,
        other => return Err(format!("unknown case {other:?}: use ghost, hero or assembly").into()),
    };
    println!("{value}");
    Ok(())
}
