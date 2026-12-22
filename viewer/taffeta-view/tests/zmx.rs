//! Viewer import preserves supported prescriptions and reports unsupported rows.

use taffeta_view::{Role, ViewScene, import_zmx};

const PLANO_CONVEX: &[u8] =
    include_bytes!("../../../crates/taffeta-io/tests/fixtures/plano_convex_100mm.zmx");
// Zemax `EVENASPH` `PARM 1` is the r² coefficient; the r⁴ term is `PARM 2`.
const ASPHERE: &str = "MODE SEQ\nUNIT MM\nENPD 8\nWAVL 0.58756 1\nYFLD 0\n\
    SURF 0\nTYPE STANDARD\nDISZ INFINITY\n\
    SURF 1\nTYPE EVENASPH\nCURV 0.025\nCONI -0.5\nPARM 2 1e-6\nDISZ 3\nGLAS N-BK7\nDIAM 5\nSTOP\n\
    SURF 2\nTYPE STANDARD\nDISZ 42\nDIAM 5\n\
    SURF 3\nTYPE STANDARD\nDISZ 0\nDIAM 6\n";

type TestResult = Result<(), Box<dyn std::error::Error>>;

#[test]
fn standard_file_reuses_catalogue_glass_and_preserves_dimensions() -> TestResult {
    let imported = import_zmx(PLANO_CONVEX)?;
    let scene = ViewScene::from_sequential(&imported.system)?;
    assert_eq!(scene.elements[0].role, Role::Lens);
    assert_eq!(scene.elements[0].surfaces[0].material.name(), "N-BK7");
    assert_eq!(scene.elements[0].surfaces[0].thickness_mm, Some(5.0));
    assert_eq!(imported.system.surfaces[0].semi_diameter_mm(), Some(12.0));
    assert_eq!(imported.aperture.entrance_pupil_diameter_mm, Some(20.0));
    Ok(())
}

#[test]
fn even_asphere_retains_its_terms_and_stop_semi_diameter() -> TestResult {
    let imported = import_zmx(ASPHERE.as_bytes())?;
    let row = &imported.system.surfaces[0];
    let base = row
        .surface
        .geometry
        .base_conic()
        .ok_or("missing asphere base")?;
    assert_eq!(base.conic_constant, -0.5);
    let (even, odd) = row.surface.geometry.radial_coefficients();
    assert_eq!(&even[..2], &[0.0, 1e-6]);
    assert!(odd.is_empty());
    assert_eq!(row.semi_diameter_mm(), Some(5.0));
    assert_eq!(imported.aperture.entrance_pupil_diameter_mm, Some(8.0));
    assert!(
        ViewScene::from_sequential(&imported.system)?
            .elements
            .iter()
            .any(|e| e.role == Role::Stop)
    );
    Ok(())
}

#[test]
fn unsupported_geometry_coating_and_glass_name_the_surface() -> TestResult {
    for (from, to, detail) in [
        ("TYPE EVENASPH", "TYPE TOROIDAL", "TOROIDAL"),
        ("TYPE EVENASPH", "TYPE CUSTOM", "CUSTOM"),
        ("GLAS N-BK7", "GLAS N-BK7\nCOAT MY-AR", "MY-AR"),
        ("GLAS N-BK7", "GLAS UNKNOWN-GLASS", "UNKNOWN-GLASS"),
    ] {
        let input = ASPHERE.replacen(from, to, 1);
        let Err(error) = import_zmx(input.as_bytes()) else {
            return Err(format!("the viewer accepted unsupported {detail}").into());
        };
        let error = error.to_string();
        assert!(error.to_lowercase().contains("surface 1"), "{error}");
        assert!(error.contains(detail), "{error}");
    }
    Ok(())
}
