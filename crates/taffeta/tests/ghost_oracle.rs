// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Sequential ghost paths against the non-sequential engine.
//!
//! The waveguide tracer is given the same doublet as three free surfaces and a
//! detector. It knows nothing of ghost paths: it searches for the nearest surface
//! and splits every ray by Fresnel. The branch that happened to reflect at `i`
//! and then at `j` must land where the unfolded ghost system says, with the same
//! power.

use std::sync::Arc;

use taffeta_core::interaction::{Absorbing, Refractive};
use taffeta_core::material::{Constant, Material, MaterialLibrary, Vacuum};
use taffeta_core::{Aperture, Conic, Frame, Ray, Surface, Vec3};
use taffeta_seq::analysis::{GhostPath, fourth_order_ghost_system, ghost_system};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::trace;
use taffeta_waveguide::{Scene, SceneSurface, TraceConfig, Tracer};

const NM: f64 = 587.5618;
const RADII: [f64; 3] = [61.0, -44.0, -130.0];
const INDEX: [f64; 2] = [1.5168, 1.6727];
const GAPS: [f64; 3] = [6.0, 2.5, 20.0];
const SEMI_MM: f64 = 12.0;

#[test]
fn doublet_ghosts_land_where_a_nonsequential_trace_puts_them() {
    let system = SystemBuilder::new()
        .row(
            Row::new(RADII[0], GAPS[0])
                .index(INDEX[0])
                .semi_diameter(SEMI_MM)
                .stop(),
        )
        .row(Row::new(RADII[1], GAPS[1]).index(INDEX[1]).semi_diameter(SEMI_MM))
        .row(Row::new(RADII[2], GAPS[2]).semi_diameter(SEMI_MM))
        .build(&MaterialLibrary::new())
        .unwrap()
        .with_image_plane(GAPS[2], None)
        .unwrap();

    let glass = |n: f64| -> Arc<dyn Material> { Arc::new(Constant::real("glass", n)) };
    let media: [Arc<dyn Material>; 4] = [Arc::new(Vacuum), glass(INDEX[0]), glass(INDEX[1]), Arc::new(Vacuum)];
    let mut scene = Scene::new();
    let mut z = 0.0;
    for k in 0..3 {
        let surface = Surface::new(
            Arc::new(Conic::sphere(RADII[k]).unwrap()),
            Arc::new(Refractive { branching: true }),
        )
        .with_aperture(Aperture::circular(SEMI_MM))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z)).unwrap());
        scene.push(SceneSurface::new(
            surface,
            Arc::clone(&media[k]),
            Arc::clone(&media[k + 1]),
        ));
        z += GAPS[k];
    }
    let detector = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_aperture(Aperture::circular(500.0))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z)).unwrap());
    let detector = scene.push(SceneSurface::new(detector, Arc::new(Vacuum), Arc::new(Vacuum)).detector());

    let config = TraceConfig::deterministic()
        .recording(4096)
        .with_max_depth(16)
        .with_energy_cutoff(1e-14);
    let tracer = Tracer::new(&scene, &config);
    let direction = Vec3::new(0.01, -0.02, 1.0).normalize();
    for (x, y) in [(0.0, 0.5), (2.0, 3.0), (-1.0, 5.0)] {
        let ray = Ray::new(Vec3::new(x, y, -5.0), direction, NM, 1.0).unwrap();
        let free = tracer.trace_one(&ray, 1).unwrap();
        for (first, second, again, order) in [
            (1, 0, None, vec![0, 1, 0, 1, 2]),
            (2, 1, None, vec![0, 1, 2, 1, 2]),
            (2, 0, None, vec![0, 1, 2, 1, 0, 1, 2]),
            (1, 0, Some((1, 0)), vec![0, 1, 0, 1, 0, 1, 2]),
            (1, 0, Some((2, 1)), vec![0, 1, 0, 1, 2, 1, 2]),
            (1, 0, Some((2, 0)), vec![0, 1, 0, 1, 2, 1, 0, 1, 2]),
            (2, 0, Some((1, 0)), vec![0, 1, 2, 1, 0, 1, 0, 1, 2]),
            (2, 0, Some((2, 1)), vec![0, 1, 2, 1, 0, 1, 2, 1, 2]),
            (2, 0, Some((2, 0)), vec![0, 1, 2, 1, 0, 1, 2, 1, 0, 1, 2]),
            (2, 1, Some((2, 1)), vec![0, 1, 2, 1, 2, 1, 2]),
            (2, 1, Some((2, 0)), vec![0, 1, 2, 1, 2, 1, 0, 1, 2]),
        ] {
            let found: Vec<usize> = free
                .paths
                .iter()
                .enumerate()
                .filter(|(_, path)| {
                    let visited = path.steps.iter().map(|s| s.surface).filter(|&s| s != detector);
                    visited.eq(order.iter().copied())
                })
                .map(|(index, _)| index)
                .collect();
            assert_eq!(found.len(), 1, "one branch along {order:?}");
            let hit = &free.detector_hits[found[0]];

            let path = GhostPath { first, second };
            let ghost = match again {
                None => ghost_system(&system, path),
                Some((first, second)) => fourth_order_ghost_system(&system, path, GhostPath { first, second }),
            };
            let ghost = ghost.unwrap().resolve().unwrap();
            let traced = trace::trace_through(&ghost, &ray).unwrap();
            let image = traced.record_at_image(&ghost).unwrap();
            let miss = (image.point - hit.point).norm();
            assert!(miss < 1e-10, "ghost ({first}, {second}) at ({x}, {y}): {miss} mm apart");
            let power = traced.throughput / hit.energy;
            assert!(
                (power - 1.0).abs() < 1e-12,
                "ghost ({first}, {second}): power ratio {power}"
            );
        }
    }
}
