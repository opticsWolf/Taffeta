//! Catalogue glass that absorbs as its data sheet says, in both tracers, and
//! behind a film stack.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use std::sync::Arc;

use taffeta_coatings::{LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_core::coating::Coating;
use taffeta_core::interaction::{Absorbing, PassThrough, Refractive};
use taffeta_core::material::Vacuum;
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Conic, Frame, Material, Ray, Surface, Vec3};
use taffeta_materials::presets;
use taffeta_seq::system::{SeqSurface, SequentialSystem};
use taffeta_seq::{trace, trace_polarized};
use taffeta_waveguide::{Scene, SceneSurface, TraceConfig, Tracer};

const THICKNESS: f64 = 10.0;

fn face(z: f64, coating: Option<Arc<dyn Coating>>) -> Surface {
    let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: false }))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z)).unwrap());
    match coating {
        Some(coating) => surface.with_coating(coating),
        None => surface,
    }
}

fn window(glass: &Arc<dyn Material>, coating: Option<Arc<dyn Coating>>) -> SequentialSystem {
    let air: Arc<dyn Material> = Arc::new(Vacuum);
    let mut system = SequentialSystem::vacuum();
    for (medium, gap) in [(glass, THICKNESS), (&air, 5.0)] {
        system.push(SeqSurface::new(face(0.0, coating.clone()), Arc::clone(medium), gap));
    }
    let end = Surface::new(Arc::new(Conic::plane()), Arc::new(PassThrough));
    system.push(SeqSurface::new(end, air, 0.0));
    system
}

fn scene(glass: &Arc<dyn Material>, coating: Option<Arc<dyn Coating>>) -> Scene {
    let air: Arc<dyn Material> = Arc::new(Vacuum);
    let mut scene = Scene::new();
    scene.push(SceneSurface::new(
        face(0.0, coating.clone()),
        Arc::clone(&air),
        Arc::clone(glass),
    ));
    scene.push(SceneSurface::new(
        face(THICKNESS, coating),
        Arc::clone(glass),
        Arc::clone(&air),
    ));
    let eye = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, THICKNESS + 5.0)).unwrap());
    scene.push(SceneSurface::new(eye, Arc::clone(&air), air).detector());
    scene
}

fn ray(wavelength_nm: f64) -> Ray {
    Ray::new(Vec3::new(0.0, 0.0, -1.0), Vec3::z(), wavelength_nm, 1.0).unwrap()
}

/// Schott prints for 10 mm of N-BK7: 0.292 at 300 nm, 0.967 at 350 nm and 0.998
/// at 546 nm.
#[test]
fn ten_millimetres_of_n_bk7_transmit_what_schott_prints() {
    let glass = presets().get("N-BK7").unwrap();
    let films = MaterialRegistry::new().with(presets().get("fused silica").unwrap());
    let stack = LayerStack::new(vec![LayerSpec::new("fused silica", 95.0)]);
    let coated: Arc<dyn Coating> = Arc::new(NavetteCoating::new(stack, films));
    for coating in [None, Some(coated)] {
        for (nm, printed) in [(300.0, 0.292), (350.0, 0.967), (546.0, 0.998)] {
            let clear = window(&glass, coating.clone());
            let dark = clear.clone().with_bulk_absorption();
            let through = |system: &SequentialSystem| {
                let result = trace::trace(&system.resolve().unwrap(), &ray(nm)).unwrap();
                assert!(result.blocked.is_none());
                result.throughput
            };
            // The faces, coated or not, see the same real index either way.
            let internal = through(&dark) / through(&clear);
            assert!(
                (internal - printed).abs() < 1.5e-3,
                "{nm} nm: {internal} against {printed}"
            );

            let state = JonesVector::linear_at(0.2);
            let field = trace_polarized(&dark.resolve().unwrap(), &ray(nm), &state).unwrap();
            assert!((field.transmission() - through(&dark)).abs() < 1e-12);

            // The other tracer agrees to rounding.
            let scene = scene(&glass, coating.clone());
            let config = TraceConfig::deterministic().with_bulk_absorption();
            let found = Tracer::new(&scene, &config).trace_one(&ray(nm), 1).unwrap();
            assert!((found.delivered - through(&dark)).abs() < 1e-12);
            assert!(found.absorbed > 0.0);
        }
    }
}
