//! Verify analytic samples and the topology of optical solids.

use std::collections::BTreeMap;
use std::sync::Arc;

use taffeta_core::geometry::Asphere;
use taffeta_core::interaction::Refractive;
use taffeta_core::material::Constant;
use taffeta_core::{Aperture, Conic, Frame, Geometry, Surface, Vacuum, Vec3};
use taffeta_view::{Mesh, Role, Vertex, ViewScene, lens_solid, presets, tessellate};
use taffeta_waveguide::{Face, GratingSpec, SlabBuilder};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn surface(geometry: impl Geometry + 'static, aperture: Aperture, frame: Frame) -> Surface {
    Surface::new(
        Arc::new(geometry),
        Arc::new(Refractive { branching: false }),
    )
    .with_aperture(aperture)
    .with_frame(frame)
}

fn assert_samples(samples: &[Vertex], surface: &Surface) -> TestResult {
    assert!(!samples.is_empty());
    for vertex in samples {
        let p = surface.frame.to_local_point(vertex.position);
        let z = surface
            .geometry
            .sag(p.x, p.y)
            .ok_or("sample outside sag domain")?;
        let normal = surface
            .geometry
            .normal(&p)
            .ok_or("sample outside normal domain")?;
        assert!((z - p.z).abs() <= 1e-9, "{p:?} differs from sag {z}");
        let n = surface.frame.to_local_direction(vertex.normal);
        assert!(
            (n - normal).norm() <= 1e-9,
            "{n:?} differs from normal {normal:?}"
        );
    }
    Ok(())
}

fn assert_watertight(mesh: &Mesh) {
    let mut edges = BTreeMap::<_, (usize, i32)>::new();
    for &[a, b, c] in &mesh.triangles {
        assert!(a != b && b != c && c != a);
        let [pa, pb, pc] = [a, b, c].map(|i| mesh.vertices[i as usize].position);
        assert!(
            (pb - pa).cross(&(pc - pa)).norm() > 1e-12,
            "zero-area triangle"
        );
        for (u, v) in [(a, b), (b, c), (c, a)] {
            let (count, orientation) = edges.entry((u.min(v), u.max(v))).or_default();
            *count += 1;
            *orientation += if u < v { 1 } else { -1 };
        }
    }
    assert!(!edges.is_empty());
    for (edge, incidence) in edges {
        assert_eq!(
            incidence,
            (2, 0),
            "unstitched or inconsistently wound edge {edge:?}"
        );
    }
}

#[test]
fn analytic_sag_and_normal_for_every_vertex_in_transformed_apertures() -> TestResult {
    let frame = Frame::from_tilts_deg(Vec3::new(12.0, -6.0, 7.0), 23.0, -12.0, 36.0)?;
    let apertures = [
        Aperture::circular(5.0),
        Aperture::annular(2.0, 5.0),
        Aperture::rectangular(5.0, 3.0),
        Aperture::elliptical(5.0, 3.0),
        Aperture::polygon(vec![
            (-3.0, -1.0),
            (3.0, -2.0),
            (1.0, 0.0),
            (3.0, 3.0),
            (-3.0, 3.0),
        ]),
    ];
    for aperture in apertures {
        let asphere = Asphere::from_radius(24.0, -0.5, vec![2e-5, -1e-6, 3e-8])?;
        let surface = surface(asphere, aperture.decentered(1.0, -0.5), frame);
        let mesh = tessellate(&surface)?;
        assert_samples(&mesh.vertices, &surface)?;
        let aperture = surface.aperture.as_ref().ok_or("missing test aperture")?;
        for triangle in mesh.triangles {
            let center = triangle
                .into_iter()
                .map(|i| mesh.vertices[i as usize].position)
                .sum::<Vec3>()
                / 3.0;
            let center = frame.to_local_point(center);
            assert!(aperture.contains(center.x, center.y));
        }
    }
    Ok(())
}

#[test]
fn tighter_curvature_refines_the_mesh() -> TestResult {
    let mesh = |geometry| {
        tessellate(&surface(
            geometry,
            Aperture::circular(6.0),
            Frame::identity(),
        ))
    };
    assert!(
        mesh(Conic::from_radius(8.0, 0.0)?)?.triangles.len()
            > mesh(Conic::plane())?.triangles.len()
    );
    Ok(())
}

#[test]
fn round_rectangular_and_annular_lens_solids_are_watertight() -> TestResult {
    let pairs = [
        (Aperture::circular(5.0), Aperture::circular(4.5)),
        (
            Aperture::rectangular(5.0, 3.0),
            Aperture::rectangular(3.0, 2.0),
        ),
        (Aperture::annular(2.0, 5.0), Aperture::annular(1.5, 4.5)),
        (Aperture::rectangular(5.0, 3.0), Aperture::circular(4.0)),
    ];
    for (a, b) in pairs {
        let front = surface(Conic::from_radius(24.0, 0.0)?, a, Frame::identity());
        let back = surface(
            Conic::from_radius(-32.0, 0.0)?,
            b,
            Frame::translation(Vec3::z() * 4.0)?,
        );
        let solid = lens_solid(&front, &back)?;
        assert_watertight(&solid);
        let split = solid
            .vertices
            .partition_point(|vertex| vertex.position.z < 2.0);
        assert!(split > 0 && split < solid.vertices.len());
        assert_samples(&solid.vertices[..split], &front)?;
        assert_samples(&solid.vertices[split..], &back)?;
    }
    Ok(())
}

#[test]
fn cooke_groups_three_lenses_stop_and_image() -> TestResult {
    let scene = presets::cooke()?.view()?;
    let roles: Vec<_> = scene.elements.iter().map(|element| element.role).collect();
    assert_eq!(
        roles,
        [Role::Lens, Role::Lens, Role::Stop, Role::Lens, Role::Image]
    );
    let lens_faces: Vec<_> = scene
        .elements
        .iter()
        .filter(|e| e.role == Role::Lens)
        .flat_map(|e| {
            assert_watertight(&e.mesh);
            e.surfaces.iter().map(|s| s.source_index)
        })
        .collect();
    assert_eq!(lens_faces, [0, 1, 2, 3, 4, 5]);
    assert_eq!(scene.elements[2].surfaces[0].source_index, 3);
    assert_eq!(scene.elements[4].surfaces[0].source_index, 6);
    Ok(())
}

#[test]
fn cascade_has_a_closed_plate_forty_mirrors_and_eyebox() -> TestResult {
    let scene = presets::cascade()?.view()?;
    assert_eq!(scene.elements.len(), 42);
    assert_eq!(scene.elements[0].role, Role::Plate);
    // The ledger uses optically open walls, which still close the display solid.
    assert_eq!(scene.elements[0].surfaces.len(), 2);
    assert_watertight(&scene.elements[0].mesh);
    for (index, mirror) in scene.elements[1..41].iter().enumerate() {
        assert_eq!(mirror.role, Role::Mirror);
        assert_eq!(mirror.surfaces[0].source_index, 2 + index);
        assert_eq!(mirror.surfaces[0].reflectance, Some(0.25));
        assert_samples(&mirror.mesh.vertices, &mirror.surfaces[0].surface)?;
    }
    assert_eq!(scene.elements[41].role, Role::Detector);
    Ok(())
}

#[test]
fn facet_array_contains_forty_analytic_quads_prism_and_eyebox() -> TestResult {
    let scene = presets::facets()?.view()?;
    assert_eq!(scene.elements.len(), 43);
    assert_eq!(scene.elements[0].role, Role::Plate);
    assert_watertight(&scene.elements[0].mesh);
    for (index, facet) in scene.elements[1..41].iter().enumerate() {
        assert_eq!(facet.role, Role::Facet);
        assert_eq!(facet.surfaces[0].source_index, 2 + index);
        assert_eq!(facet.mesh.triangles.len(), 2);
        assert_samples(&facet.mesh.vertices, &facet.surfaces[0].surface)?;
    }
    assert_ne!(scene.elements[1].color, scene.elements[40].color);
    assert_eq!(scene.elements[41].role, Role::Prism);
    assert_eq!(scene.elements[42].role, Role::Detector);
    Ok(())
}

#[test]
fn regional_gratings_use_their_own_decoupled_aperture_and_keep_the_face_frame() -> TestResult {
    let patch = |offset, azimuth, order| {
        GratingSpec::with_table(
            Aperture::rectangular(0.5, 1.0).decentered(offset, 0.0),
            380e-6,
            azimuth,
            vec![(order, 0.5)],
        )
    };
    let plate = SlabBuilder::new(
        Arc::new(Constant::real("plate", 1.8)),
        Arc::new(Vacuum),
        1.0,
    )?
    .region(Face::Bottom, patch(-3.0, 0.0, 1)?)
    .region(Face::Top, patch(0.0, std::f64::consts::FRAC_PI_2, 1)?)
    .region(Face::Top, patch(3.0, 0.0, -1)?)
    .build()?;
    let scene = ViewScene::from_waveguide(&plate.scene, 532.0)?;
    let roles: Vec<_> = scene.elements.iter().map(|element| element.role).collect();
    assert_eq!(
        roles,
        [Role::Plate, Role::InCoupler, Role::Fold, Role::OutCoupler]
    );
    for (element, expected) in scene.elements[1..].iter().zip([1, 1, -1]) {
        let surface = &element.surfaces[0];
        let grating = surface.grating.as_ref().ok_or("missing grating data")?;
        assert_eq!(grating.orders, [expected]);
        assert!((grating.period_mm.ok_or("missing period")? - 380e-6).abs() < 1e-12);
        assert_samples(&element.mesh.vertices, &surface.surface)?;
        assert_eq!(
            surface.surface.frame,
            plate.scene.surfaces()[surface.source_index].surface.frame
        );
    }
    Ok(())
}
