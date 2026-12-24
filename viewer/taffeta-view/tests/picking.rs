//! Verify that viewport picking follows analytic geometry and section planes.

use taffeta_core::{Ray, Vec3};
use taffeta_view::{Picking, Role, presets};

#[test]
fn cooke_pick_returns_the_analytic_point_and_normal() -> Result<(), Box<dyn std::error::Error>> {
    let scene = presets::cooke()?.view()?;
    let face = &scene.elements[0].surfaces[0].surface;
    let (x, y) = (2.173, 1.321);
    let z = face.geometry.sag(x, y).ok_or("test point outside lens")?;
    let point = Vec3::new(x, y, z);
    let ray = Ray::new(Vec3::new(x, y, -10.0), Vec3::z(), 550.0, 1.0)?;
    let pick = scene.pick(&ray, None)?.ok_or("missed the front lens")?;
    assert_eq!(scene.elements[pick.element].role, Role::Lens);
    assert_eq!((pick.element, pick.surface), (0, 0));
    assert!((pick.point - point).norm() < 1e-9);
    let normal = face
        .geometry
        .normal(&point)
        .ok_or("missing analytic normal")?;
    assert!((pick.normal - normal).norm() < 1e-9);
    assert!(scene.pick(&ray, Some(scene.section_plane()))?.is_none());
    Ok(())
}
