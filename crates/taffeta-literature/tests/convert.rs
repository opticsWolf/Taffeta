//! Integration tests for the literature converters and overview + index writer.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use std::fs;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

use serde_json::{Value, json};
use taffeta_core::geometry::RadialProfile;
use taffeta_core::material::{Material, lines};
use taffeta_io::document::MediumRef;
use taffeta_literature::{
    ConvertOptions, convert_overview, load_catalogue, parse_lensed, parse_lenslibrary_txt, parse_optc, parse_os_optics,
    parse_zmx_bytes, try_generate,
};
use taffeta_materials::dispersion::SellmeierN;
use taffeta_materials::{NavetteMaterial, presets};
use taffeta_seq::SurfaceRole;
use taffeta_seq::paraxial::ParaxialSystem;

static NEXT_TEMP: AtomicUsize = AtomicUsize::new(0);

struct TempDir {
    path: PathBuf,
}

impl TempDir {
    fn new(name: &str) -> Self {
        let unique = NEXT_TEMP.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "taffeta-literature-test-{name}-{}-{unique}",
            std::process::id()
        ));
        fs::create_dir_all(&path).expect("create temp dir");
        Self { path }
    }

    fn path(&self) -> &Path {
        &self.path
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.path);
    }
}

fn write_fixture(root: &Path, relative: &str, content: &str) {
    let path = root.join(relative);
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).expect("create fixture parent");
    }
    fs::write(&path, content).expect("write fixture");
}

const ZMX_EVENASPH: &str = r#"VERS 161019 507 33785
MODE SEQ
NAME EVENASPH test
UNIT MM
WAVM 1 0.5875618 1
SURF 0
  TYPE STANDARD
  CURV 0.0
  DISZ INFINITY
SURF 1
  TYPE EVENASPH
  CURV 0.02
  DISZ 5.0
  GLAS N-BK7
  PARM 1 0.001
  PARM 2 2.0E-6
SURF 2
  TYPE STANDARD
  CURV -0.02
  DISZ 0.0
SURF 3
  TYPE STANDARD
  CURV 0.0
  DISZ 0.0
"#;

const ZMX_XOSPHERE: &str = r#"VERS 161019 507 33785
MODE SEQ
UNIT MM
WAVM 1 0.5875618 1
SURF 0
  TYPE STANDARD
  CURV 0.0
  DISZ INFINITY
SURF 1
  TYPE XOSPHERE
  CURV 0.02
  DISZ 5.0
  GLAS N-BK7
  XDAT 2 2.0
  XDAT 4 0.004
  XDAT 5 0.008
  XDAT 6 0.032
SURF 2
  TYPE STANDARD
  CURV -0.02
  DISZ 0.0
SURF 3
  TYPE STANDARD
  CURV 0.0
  DISZ 0.0
"#;

const ZMX_XASPHERE_ALIAS: &str = r#"VERS 161019 507 33785
MODE SEQ
UNIT MM
WAVM 1 0.5875618 1
SURF 0
  TYPE STANDARD
  CURV 0.0
  DISZ INFINITY
SURF 1
  TYPE XASPHERE
  CURV 0.02
  DISZ 5.0
  GLAS N-BK7
  PARM 1 0.001
  PARM 2 2.0E-6
SURF 2
  TYPE STANDARD
  CURV -0.02
  DISZ 0.0
SURF 3
  TYPE STANDARD
  CURV 0.0
  DISZ 0.0
"#;

fn lensed_json() -> String {
    json!({
        "lensed": 1,
        "name": "fixture lens",
        "lens": {
            "surfaces": [
                {
                    "type": "sphere",
                    "radius": 100.0,
                    "thickness": 5.0,
                    "conic": -0.5,
                    "semiDiameter": 10.0,
                    "glass": "N-BK7"
                },
                {
                    "type": "stop",
                    "thickness": 10.0,
                    "semiDiameter": 6.0
                },
                {
                    "type": "asphere",
                    "radius": -80.0,
                    "thickness": 4.0,
                    "semiDiameter": 9.0,
                    "glass": {"n": 1.6, "v": 60.0},
                    "a2": 0.0,
                    "coefficients": [2.0e-6]
                },
                {
                    "type": "flat",
                    "thickness": 0.0,
                    "semiDiameter": 9.0
                }
            ]
        }
    })
    .to_string()
}

fn bad_lensed_json() -> String {
    // `toric` is not a lensed surface type (toroids arrive through ZMX
    // TOROIDAL), so this rig is still refused; a `cylinder` rig converts
    // since Phase 7 Part A (see lensed_cylinder_and_biconic_parse).
    json!({
        "lens": {
            "surfaces": [{
                "type": "toric",
                "radius": 100.0,
                "thickness": 5.0,
                "axis": 0
            }]
        }
    })
    .to_string()
}

fn cylinder_lensed_json() -> String {
    let half_pi = std::f64::consts::FRAC_PI_2;
    json!({
        "lens": {
            "surfaces": [
                {
                    "type": "cylinder",
                    "radius": 50.0,
                    "thickness": 5.0,
                    "axis": 0,
                    "glass": "N-BK7",
                    "semiDiameter": 10.0
                },
                {
                    "type": "cylinder",
                    "radius": -25.0,
                    "thickness": 0.0,
                    "axis": half_pi,
                    "glass": "air",
                    "semiDiameter": 10.0
                },
                {
                    "type": "biconic",
                    "radiusX": 40.0,
                    "conicX": 0.0,
                    "radiusY": -80.0,
                    "conicY": -1.0,
                    "axis": 0,
                    "thickness": 3.0,
                    "glass": "N-BK7",
                    "semiDiameter": 8.0
                }
            ]
        }
    })
    .to_string()
}

fn lenslibrary_text() -> String {
    [
        "Primary Wavelength [µm] :\t0.5875618",
        "",
        "SURFACE DATA SUMMARY:",
        "Surf\tType\tRadius\tThickness\tGlass\tDiameter\tConic\tComment",
        "OBJ\tSTANDARD\tInfinity\tInfinity\t\t0\t0",
        "1\tSTANDARD\t100\t5\tN-BK7\t20\t-0.5",
        "2\tEVENASPH\t-100\t2\t\t18\t0",
        "STO\tSTANDARD\tInfinity\t0\t\t8\t0",
        "IMA\tSTANDARD\tInfinity\t\t\t0\t0",
        "",
        "SURFACE DATA DETAIL:",
        "Surface 2 EVENASPH",
        "Coefficient on r^4: 2.5E-6",
    ]
    .join("\n")
}

const OPTC_TEXT: &str = r#"# fixture
ELEMENTS:
  - type: element
    surfaces:
      - type: spherical
        curvature: -75 mm
        diameter: 50 mm
      - type: spherical
        curvature: 90 mm
        diameter: 46 mm
    thickness: 10 mm
    spacing: 5 mm
    material: N-BK7
  - type: element
    surfaces:
      - type: spherical
        curvature: 40 mm
        diameter: 30 mm
      - type: spherical
        curvature: -55 mm
        diameter: 28 mm
    thickness: 4 mm
    material:
      n: 1.6
      v: 60
"#;

const ZMX_SOURCE: &str = r#"VERS 161019 507 33785
MODE SEQ
UNIT MM
WAVM 1 0.5875618 1
SURF 0
  TYPE STANDARD
  CURV 0.0
  DISZ INFINITY
SURF 1
  TYPE STANDARD
  CURV 0.02
  DISZ 4.0
  GLAS N-BK7
  DIAM 20.0
SURF 2
  TYPE STANDARD
  CURV -0.02
  DISZ 10.0
  DIAM 20.0
SURF 3
  TYPE STANDARD
  CURV 0.0
  DISZ 0.0
  DIAM 12.0
SURF 4
  TYPE STANDARD
  CURV 0.0
  DISZ 0.0
"#;

fn compound_project_json() -> String {
    json!({
        "optical_models": [
            {
                "model_id": "LENS",
                "model": {
                    "model_kind": "COMPOUND",
                    "members": [
                        {
                            "member_id": "L1",
                            "model_id": "L1",
                            "pose": {"position_mm": [0, 0, 0], "quaternion_wxyz": [1, 0, 0, 0]}
                        },
                        {
                            "member_id": "STOP",
                            "model_id": "STOP",
                            "pose": {"position_mm": [0, 0, 8], "quaternion_wxyz": [1, 0, 0, 0]}
                        },
                        {
                            "member_id": "L2",
                            "model_id": "L2",
                            "pose": {"position_mm": [0, 0, 15], "quaternion_wxyz": [1, 0, 0, 0]}
                        }
                    ]
                }
            },
            {
                "model_id": "L1",
                "model": {
                    "model_kind": "SURFACE_SEQUENCE",
                    "surfaces": [
                        {"vertex_z_mm": 0, "radius_mm": 100, "clear_radius_mm": 10},
                        {"vertex_z_mm": 5, "radius_mm": -100, "clear_radius_mm": 10}
                    ],
                    "media": ["M-1.5168-63.88"]
                }
            },
            {
                "model_id": "STOP",
                "model": {
                    "model_kind": "APERTURE_STOP",
                    "opening_radius_mm": 4,
                    "plane_z_mm": 0
                }
            },
            {
                "model_id": "L2",
                "model": {
                    "model_kind": "SURFACE_SEQUENCE",
                    "surfaces": [
                        {
                            "vertex_z_mm": 0,
                            "radius_mm": 80,
                            "clear_radius_mm": 8,
                            "aspheric_coefficients": [2.0e-6]
                        },
                        {"vertex_z_mm": 3, "radius_mm": -80, "clear_radius_mm": 8}
                    ],
                    "media": ["M-1.5168-63.88"]
                }
            }
        ],
        "model_materials": [{
            "material_id": "M-1.5168-63.88",
            "basis": "ND_VD_CAUCHY_SELLMEIER",
            "dispersion": {
                "kind": "SELLMEIER",
                "b": [0.501903921159, 0.768144625691, 0.528680894527],
                "c_um2": [0.0035, 0.0125, 90]
            },
            "valid_band_nm": {"min_nm": 400, "max_nm": 700}
        }]
    })
    .to_string()
}

fn separate_project_json() -> String {
    json!({
        "components": [
            {"instance_id": "SRC", "optical_role": "source"},
            {
                "instance_id": "A",
                "optical_role": "lens",
                "optical_model_id": "A",
                "nominal_pose": {
                    "position_mm": [0, 0, 0],
                    "quaternion_wxyz": [0.5, 0.5, 0.5, 0.5]
                }
            },
            {
                "instance_id": "B",
                "optical_role": "lens",
                "optical_model_id": "B",
                "nominal_pose": {
                    "position_mm": [10, 0, 0],
                    "quaternion_wxyz": [0.5, 0.5, 0.5, 0.5]
                }
            }
        ],
        "optical_models": [
            {
                "model_id": "A",
                "model": {
                    "model_kind": "SURFACE_SEQUENCE",
                    "surfaces": [
                        {"vertex_z_mm": 0, "radius_mm": 100, "clear_radius_mm": 10},
                        {"vertex_z_mm": 4, "radius_mm": -100, "clear_radius_mm": 10}
                    ],
                    "media": ["GLASS"]
                }
            },
            {
                "model_id": "B",
                "model": {
                    "model_kind": "SURFACE_SEQUENCE",
                    "surfaces": [
                        {
                            "vertex_z_mm": 0,
                            "radius_mm": 70,
                            "clear_radius_mm": 8,
                            "aspheric_coefficients": [2.0e-6]
                        },
                        {"vertex_z_mm": 3, "radius_mm": -90, "clear_radius_mm": 8}
                    ],
                    "media": ["GLASS"]
                }
            }
        ],
        "model_materials": [{
            "material_id": "GLASS",
            "dispersion": {"kind": "CONSTANT_INDEX", "refractive_index": 1.5}
        }]
    })
    .to_string()
}

#[test]
fn zmx_evenasphere_terms_use_zemax_r2_ordering() {
    let catalogue = presets();
    let parsed = parse_zmx_bytes(ZMX_EVENASPH.as_bytes(), &catalogue).expect("parse EVENASPH ZMX");
    let profile = parsed.system.surfaces[0]
        .surface
        .geometry
        .radial_profile()
        .expect("asphere profile");
    match profile {
        RadialProfile::Asphere(asphere) => {
            assert!((asphere.curvature - 0.02).abs() < 1e-12);
            assert_eq!(asphere.even_coefficients.len(), 2);
            assert!((asphere.even_coefficients[0] - 0.001).abs() < 1e-12);
            assert!((asphere.even_coefficients[1] - 2.0e-6).abs() < 1e-15);
            assert!(asphere.odd_coefficients.is_empty());
        }
        other => panic!("expected EVENASPH asphere, got {other:?}"),
    }
}

#[test]
fn zmx_extended_aspheres_keep_even_odd_and_higher_terms() {
    let catalogue = presets();
    let parsed = parse_zmx_bytes(ZMX_XOSPHERE.as_bytes(), &catalogue).expect("parse XOSPHERE ZMX");
    let profile = parsed.system.surfaces[0]
        .surface
        .geometry
        .radial_profile()
        .expect("asphere profile");
    match profile {
        RadialProfile::Asphere(asphere) => {
            assert!((asphere.curvature - 0.02).abs() < 1e-12);
            assert_eq!(asphere.even_coefficients.len(), 2);
            assert!((asphere.even_coefficients[0] - 0.001).abs() < 1e-12);
            assert!((asphere.even_coefficients[1] - 0.002).abs() < 1e-12);
            assert_eq!(asphere.odd_coefficients.len(), 2);
            assert!(asphere.odd_coefficients[0].abs() < 1e-15);
            assert!((asphere.odd_coefficients[1] - 0.001).abs() < 1e-12);
        }
        other => panic!("expected extended asphere, got {other:?}"),
    }

    let alias = parse_zmx_bytes(ZMX_XASPHERE_ALIAS.as_bytes(), &catalogue).expect("parse XASPHERE alias");
    match alias.system.surfaces[0].surface.geometry.radial_profile() {
        Some(RadialProfile::Asphere(asphere)) => {
            assert_eq!(asphere.even_coefficients.len(), 2);
            assert!((asphere.even_coefficients[0] - 0.001).abs() < 1e-12);
            assert!((asphere.even_coefficients[1] - 2.0e-6).abs() < 1e-15);
            assert!(asphere.odd_coefficients.is_empty());
        }
        other => panic!("expected aliased XASPHERE asphere, got {other:?}"),
    }
}

#[test]
fn real_corpus_lenslibrary_evenasphere_matches_its_stated_efl() {
    // `9201224a.txt` is a real LensLibrary prescription in the local corpus:
    // EVENASPH rows with explicit r²-first coefficient tables, and a stated
    // EFL of 19.95679 mm and BFL of -0.1511837 mm. The test skips when the
    // intentionally untracked local corpus is not present.
    let data_root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../literature/lens-designs");
    let text_path = data_root.join("sources/LensLibrary/prescription_files/9201224a.txt");
    if !text_path.is_file() {
        return;
    }
    let catalogue = load_catalogue(&data_root)
        .expect("load the local corpus catalogues")
        .library;
    let text = fs::read_to_string(&text_path).expect("read the real LensLibrary prescription");
    let parsed = parse_lenslibrary_txt(&text, &catalogue).expect("convert the real prescription");
    let reference = parsed.reference_wavelength_nm.unwrap_or(587.5618);
    let resolved = parsed.system.resolve().expect("resolve the real lens");
    let paraxial = ParaxialSystem::new(&resolved, reference).expect("paraxial model");
    // This prescription declares a finite object distance in its summary, so
    // its paraxial BFL is not the infinite-conjugate BFL in the report; the
    // EFL is directly comparable.
    let efl = paraxial.efl().expect("EFL");
    assert!((efl - 19.95679).abs() < 1e-3, "EFL {efl} vs stated 19.95679");
}

#[test]
fn real_corpus_repeated_blank_glasses_keep_their_own_models() {
    // `6744570a.zmx` (LensLibrary) has EVENASPH rows and several `___BLANK`
    // glasses with different n_d/V_d hints. Its LensLibrary report states EFL
    // 7.271731 mm. Before Task 3 the modelled cache keyed only by name, so all
    // blanks reused the first melt; the test skips when the local corpus is
    // absent.
    let data_root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../literature/lens-designs");
    let zmx = data_root.join("sources/LensLibrary/zemax_files/6744570a.zmx");
    if !zmx.is_file() {
        return;
    }
    let catalogue = load_catalogue(&data_root)
        .expect("load the local corpus catalogues")
        .library;
    let bytes = fs::read(&zmx).expect("read the real ZMX file");
    let parsed = parse_zmx_bytes(&bytes, &catalogue).expect("convert the real ZMX file");
    let reference = parsed.reference_wavelength_nm.unwrap_or(587.5618);
    let resolved = parsed.system.resolve().expect("resolve the real lens");
    let paraxial = ParaxialSystem::new(&resolved, reference).expect("paraxial model");
    let efl = paraxial.efl().expect("EFL");
    assert!((efl - 7.271731).abs() < 1e-3, "EFL {efl} vs stated 7.271731");
}

#[test]
fn optc_parses_catalogued_and_synthetic_glasses_with_spacing() {
    let catalogue = presets();
    let parsed = parse_optc(OPTC_TEXT, &catalogue).expect("parse optc");
    assert_eq!(parsed.system.surfaces.len(), 4);
    let thicknesses: Vec<f64> = parsed.system.surfaces.iter().map(|row| row.thickness_mm).collect();
    for (got, want) in thicknesses.iter().zip([10.0, 5.0, 4.0, 0.0]) {
        assert!((got - want).abs() < 1e-12, "{thicknesses:?}");
    }
    assert!((parsed.system.surfaces[0].medium_after.n(lines::D) - 1.5168).abs() < 0.002);
    assert!((parsed.system.surfaces[2].medium_after.n(lines::D) - 1.6).abs() < 0.002);
    assert!(
        parsed.system.surfaces[0].medium_after.name() == "N-BK7",
        "the catalogue's N-BK7 was selected, not a generic crown"
    );
    assert!(
        !parsed
            .findings
            .iter()
            .any(|finding| finding.contains("Common/Crown") || finding.contains("mapped to")),
        "{:?}",
        parsed.findings
    );
}

#[test]
fn optc_generic_material_names_are_not_mapped_by_nearest_or_hardcoded_glass() {
    for placeholder in ["Common/Crown", "Common/Water", "Materials/water"] {
        let text = OPTC_TEXT.replace("material: N-BK7", &format!("material: {placeholder}"));
        let error = parse_optc(&text, &presets()).expect_err("generic placeholder must not be guessed");
        assert!(error.to_string().contains("unknown glass"), "{placeholder}: {error}");
    }
}

#[test]
fn os_optics_materials_keep_their_declared_validity() {
    let mut material = os_sellmeier_material("VALIDITY-ONLY", F2_TERMS);
    material["valid_band_nm"] = json!({"min_nm": 420.0, "max_nm": 680.0});
    let project = os_single_lens_project(&material);
    let parsed = parse_os_optics(&project, None, &presets()).expect("parse os-optics material");
    let resolved = parsed.system.resolve().expect("resolve system");
    assert_eq!(resolved.surfaces()[0].medium_after.validity_nm(), Some((420.0, 680.0)));
}

#[test]
fn real_corpus_source_water_models_optc_water_and_leaves_crown_refused() {
    let data_root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../literature/lens-designs");
    let simple = data_root.join("sources/OpticsDatabase/Optics/Simple");
    if !simple.join("Sphere.optc").is_file() {
        return;
    }
    let loaded = load_catalogue(&data_root).expect("load the local corpus catalogues");
    assert!(loaded.mtrl_files >= 1);
    assert_eq!(loaded.mtrl_skipped, 0, "{:?}", loaded.mtrl_errors);
    assert!(loaded.mtrl_aliases >= 1);
    let common_water = loaded
        .library
        .get("Common/Water")
        .expect("Common/Water from Water.mtrl");
    let legacy_water = loaded
        .library
        .get("Materials/water")
        .expect("Materials/water alias from Water.mtrl");
    assert_eq!(common_water.name(), "Common/Water");
    assert_eq!(legacy_water.name(), "Materials/water");
    for water in [&common_water, &legacy_water] {
        assert_eq!(water.validity_nm(), Some((182.0, 1129.0)));
        assert!(
            (water.n(lines::D) - 1.3334).abs() < 2e-3,
            "water n_d = {}",
            water.n(lines::D)
        );
    }
    for (file, expected_name) in [("Capsule.optc", "Materials/water"), ("Sphere.optc", "Common/Water")] {
        let text = fs::read_to_string(simple.join(file)).expect("read .optc");
        let parsed = parse_optc(&text, &loaded.library).expect("convert .optc with sourced water");
        assert_eq!(parsed.system.surfaces[0].medium_after.name(), expected_name);
        assert!(
            (parsed.system.surfaces[0].medium_after.n(lines::D) - 1.3334).abs() < 2e-3,
            "{file}: n_d = {}",
            parsed.system.surfaces[0].medium_after.n(lines::D)
        );
    }
    let crown = fs::read_to_string(simple.join("Biconcave.optc")).expect("read crown .optc");
    let error = parse_optc(&crown, &loaded.library).expect_err("Common/Crown has no source definition");
    assert!(error.to_string().contains("unknown glass `Common/Crown`"), "{error}");
}

#[test]
fn lenslibrary_text_parses_summary_asphere_and_stop() {
    let catalogue = presets();
    let parsed = parse_lenslibrary_txt(&lenslibrary_text(), &catalogue).expect("parse LensLibrary txt");
    assert_eq!(parsed.system.surfaces.len(), 3);
    let reference = parsed.reference_wavelength_nm.expect("reference wavelength");
    assert!((reference - 587.5618).abs() < 1e-9, "{reference}");
    assert!((parsed.system.surfaces[0].thickness_mm - 5.0).abs() < 1e-12);
    assert!(
        (parsed.system.surfaces[0]
            .surface
            .geometry
            .radial_profile()
            .map(|profile| match profile {
                RadialProfile::Conic(conic) => conic.conic_constant,
                RadialProfile::Asphere(asphere) => asphere.conic_constant,
            })
            .unwrap_or(f64::NAN)
            + 0.5)
            .abs()
            < 1e-12
    );
    match parsed.system.surfaces[1].surface.geometry.radial_profile() {
        Some(RadialProfile::Asphere(asphere)) => {
            assert_eq!(asphere.even_coefficients.len(), 2);
            assert!(asphere.even_coefficients[0].abs() < 1e-15);
            assert!((asphere.even_coefficients[1] - 2.5e-6).abs() < 1e-15);
        }
        other => panic!("expected EVENASPH row, got {other:?}"),
    }
    assert_eq!(parsed.system.surfaces[2].role, SurfaceRole::Stop);
    assert!(parsed.system.surfaces[2].surface.aperture.is_some());
}

#[test]
fn lensed_json_parses_sphere_stop_asphere_and_models_glass() {
    let catalogue = presets();
    let parsed = parse_lensed(&lensed_json(), &catalogue).expect("parse lensed");
    assert_eq!(parsed.system.surfaces.len(), 4);
    assert_eq!(parsed.system.surfaces[1].role, SurfaceRole::Stop);
    match parsed.system.surfaces[0].surface.geometry.radial_profile() {
        Some(RadialProfile::Conic(conic)) => {
            assert!((conic.curvature - 0.01).abs() < 1e-12);
            assert!((conic.conic_constant + 0.5).abs() < 1e-12);
        }
        other => panic!("expected conic surface, got {other:?}"),
    }
    match parsed.system.surfaces[2].surface.geometry.radial_profile() {
        Some(RadialProfile::Asphere(asphere)) => {
            assert_eq!(asphere.even_coefficients.len(), 2);
            assert!(asphere.even_coefficients[0].abs() < 1e-15);
            assert!((asphere.even_coefficients[1] - 2.0e-6).abs() < 1e-15);
        }
        other => panic!("expected asphere surface, got {other:?}"),
    }
    let modelled = parsed.system.surfaces[2].medium_after.name().to_string();
    assert!(modelled.contains("glass(nd=1.600000"), "{modelled}");
    assert!(parse_lensed(&bad_lensed_json(), &catalogue).is_err());
}

#[test]
fn lensed_cylinder_and_biconic_parse_to_anamorphic_rows() {
    let catalogue = presets();
    let parsed = parse_lensed(&cylinder_lensed_json(), &catalogue).expect("parse anamorphic lensed");
    assert_eq!(parsed.system.surfaces.len(), 3);
    // Cylinder about x: power in x only (flat y meridian).
    let first = parsed.system.surfaces[0]
        .surface
        .geometry
        .biconic()
        .expect("cylinder built as a biconic");
    assert_eq!(first.radius_x(), 50.0);
    assert!(first.radius_y().is_infinite(), "flat in y");
    // Cylinder about y (axis π/2): the sections swap.
    let second = parsed.system.surfaces[1]
        .surface
        .geometry
        .biconic()
        .expect("cylinder built as a biconic");
    assert!(second.radius_x().is_infinite(), "flat in x");
    assert_eq!(second.radius_y(), -25.0);
    // Biconic sections pass through.
    let third = parsed.system.surfaces[2]
        .surface
        .geometry
        .biconic()
        .expect("biconic surface");
    assert_eq!(third.radius_x(), 40.0);
    assert_eq!(third.radius_y(), -80.0);
    assert_eq!(third.ky, -1.0);
}

#[test]
fn os_optics_compound_and_separate_models_build_sequences() {
    let catalogue = presets();
    let record = json!({"spectrum": {"primary_wavelength_nm": 587.5}}).to_string();
    let compound =
        parse_os_optics(&compound_project_json(), Some(&record), &catalogue).expect("parse compound os-optics project");
    assert_eq!(compound.system.surfaces.len(), 5);
    assert_eq!(compound.reference_wavelength_nm, Some(587.5));
    let thicknesses: Vec<f64> = compound.system.surfaces.iter().map(|row| row.thickness_mm).collect();
    for (got, want) in thicknesses.iter().zip([5.0, 3.0, 7.0, 3.0, 0.0]) {
        assert!((got - want).abs() < 1e-12, "{thicknesses:?}");
    }
    assert_eq!(compound.system.surfaces[2].role, SurfaceRole::Stop);
    let stop_aperture = compound.system.surfaces[2]
        .surface
        .aperture
        .as_ref()
        .expect("stop aperture");
    assert!((stop_aperture.max_radial_extent() - 4.0).abs() < 1e-12);
    let glass_index = compound.system.surfaces[0].medium_after.n(lines::D);
    assert!((glass_index - 1.5168).abs() < 0.002, "{glass_index}");
    match compound.system.surfaces[3].surface.geometry.radial_profile() {
        Some(RadialProfile::Asphere(asphere)) => {
            assert_eq!(asphere.even_coefficients.len(), 2);
            assert!(asphere.even_coefficients[0].abs() < 1e-15);
            assert!((asphere.even_coefficients[1] - 2.0e-6).abs() < 1e-15);
        }
        other => panic!("expected os-optics asphere, got {other:?}"),
    }

    let separate =
        parse_os_optics(&separate_project_json(), None, &catalogue).expect("parse separate os-optics project");
    assert_eq!(separate.system.surfaces.len(), 4);
    let thicknesses: Vec<f64> = separate.system.surfaces.iter().map(|row| row.thickness_mm).collect();
    for (got, want) in thicknesses.iter().zip([4.0, 6.0, 3.0, 0.0]) {
        assert!((got - want).abs() < 1e-12, "{thicknesses:?}");
    }
    assert!((separate.system.surfaces[0].medium_after.n(lines::D) - 1.5).abs() < 1e-12);
    match separate.system.surfaces[2].surface.geometry.radial_profile() {
        Some(RadialProfile::Asphere(asphere)) => {
            assert_eq!(asphere.even_coefficients.len(), 2);
            assert!(asphere.even_coefficients[0].abs() < 1e-15);
            assert!((asphere.even_coefficients[1] - 2.0e-6).abs() < 1e-15);
        }
        other => panic!("expected separate-model asphere, got {other:?}"),
    }
}

fn os_sellmeier_material(id: &str, terms: [(f64, f64); 3]) -> Value {
    json!({
        "material_id": id,
        "display_name": id,
        "dispersion": {
            "kind": "SELLMEIER",
            "b": [terms[0].0, terms[1].0, terms[2].0],
            "c_um2": [terms[0].1, terms[1].1, terms[2].1]
        },
        "valid_band_nm": {"min_nm": 400.0, "max_nm": 1000.0}
    })
}

fn os_single_lens_project(material: &Value) -> String {
    json!({
        "components": [{
            "instance_id": "L1",
            "optical_role": "lens",
            "optical_model_id": "L1",
            "nominal_pose": {
                "position_mm": [0, 0, 0],
                "quaternion_wxyz": [0.5, 0.5, 0.5, 0.5]
            }
        }],
        "optical_models": [{
            "model_id": "L1",
            "model": {
                "model_kind": "SURFACE_SEQUENCE",
                "surfaces": [
                    {"vertex_z_mm": 0, "radius_mm": 100, "clear_radius_mm": 10},
                    {"vertex_z_mm": 5, "radius_mm": -100, "clear_radius_mm": 10}
                ],
                "media": [material["material_id"].clone()]
            }
        }],
        "model_materials": [material]
    })
    .to_string()
}

const F2_TERMS: [(f64, f64); 3] = [
    (1.345_333_59, 0.009_977_438_71),
    (0.209_073_176, 0.047_045_076_7),
    (0.937_357_162, 111.886_764),
];

#[test]
fn converter_maps_vendor_prefixed_glass_and_exports_a_scoped_reference() {
    let target: Arc<dyn Material> =
        Arc::new(NavetteMaterial::new("J-MATCH", SellmeierN::f2()).with_validity(400.0, 1000.0));
    let mut catalogue = presets();
    catalogue.insert_in("NIKON_HIKARI_Opt", Arc::clone(&target));
    let material = os_sellmeier_material("HIKARI_J-MATCH", F2_TERMS);
    let project = os_single_lens_project(&material);
    let parsed = parse_os_optics(&project, None, &catalogue).expect("mapped source glass parses");
    assert_eq!(parsed.findings.len(), 1, "{:?}", parsed.findings);
    let finding = &parsed.findings[0];
    assert!(finding.contains("glass mapping accepted"), "{finding}");
    assert!(finding.contains("`HIKARI_J-MATCH` -> `J-MATCH`"), "{finding}");
    assert!(finding.contains("catalogue `NIKON_HIKARI_Opt`"), "{finding}");
    assert!(finding.contains("max |dn|"), "{finding}");
    let resolved = parsed.system.resolve().expect("resolves");
    assert!(Arc::ptr_eq(&resolved.surfaces()[0].medium_after, &target));

    let export = taffeta::format1::export_system(
        &parsed.system,
        &catalogue,
        &taffeta::format1::ExportOptions::new("mapped source glass"),
    )
    .expect("exports");
    let doc = export.component.as_ref().expect("one component");
    match doc.surfaces[0].medium_after.as_ref() {
        Some(MediumRef::ScopedRef {
            r#ref,
            catalogue: scope,
            fallback: Some(fallback),
            ..
        }) => {
            assert_eq!(r#ref, "J-MATCH");
            assert_eq!(scope, "NIKON_HIKARI_Opt");
            let nd = target.n(lines::D);
            assert!((fallback.nd - nd).abs() < 1e-9, "{} vs {nd}", fallback.nd);
            assert!(fallback.vd.is_some_and(|vd| (vd - 36.37).abs() < 0.2));
        }
        other => panic!("expected a scoped reference, got {other:?}"),
    }
}

#[test]
fn converter_rejects_a_vendor_mapping_when_dispersion_differs() {
    let target: Arc<dyn Material> = Arc::new(NavetteMaterial::new("J-WRONG", SellmeierN::n_sk16()));
    let mut catalogue = presets();
    catalogue.insert_in("NIKON_HIKARI_Opt", target);
    let material = os_sellmeier_material("HIKARI_J-WRONG", F2_TERMS);
    let project = os_single_lens_project(&material);
    let parsed = parse_os_optics(&project, None, &catalogue).expect("source model is kept");
    let finding = parsed
        .findings
        .iter()
        .find(|finding| finding.contains("glass mapping rejected"))
        .unwrap_or_else(|| panic!("missing rejection finding: {:?}", parsed.findings));
    assert!(finding.contains("max |dn| ="), "{finding}");
    assert!(finding.contains("kept as source glass"), "{finding}");
    let resolved = parsed.system.resolve().expect("resolves");
    assert_eq!(resolved.surfaces()[0].medium_after.name(), "HIKARI_J-WRONG");
    let export = taffeta::format1::export_system(
        &parsed.system,
        &catalogue,
        &taffeta::format1::ExportOptions::new("rejected mapping"),
    )
    .expect("exports");
    let doc = export.component.as_ref().expect("one component");
    assert!(matches!(
        doc.surfaces[0].medium_after.as_ref(),
        Some(MediumRef::Inline { inline, .. }) if inline.name == "HIKARI_J-WRONG"
    ));
}

#[test]
fn converter_placeholders_are_never_mapped_even_to_an_exact_same_name() {
    for id in ["___BLANK", "M-1.50000-50.00", "MODEL_F2", "glass(nd=1.620040,Vd=36.37)"] {
        let catalogued: Arc<dyn Material> = Arc::new(NavetteMaterial::new(id, SellmeierN::f2()));
        let mut catalogue = presets();
        catalogue.insert_in("vendor", catalogued);
        let material = os_sellmeier_material(id, F2_TERMS);
        let project = os_single_lens_project(&material);
        let parsed = parse_os_optics(&project, None, &catalogue).expect("placeholder source parses");
        assert!(
            parsed.findings.is_empty(),
            "{id}: a placeholder must not be mapped: {:?}",
            parsed.findings
        );
        let resolved = parsed.system.resolve().expect("resolves");
        assert_eq!(resolved.surfaces()[0].medium_after.name(), id);
        let export = taffeta::format1::export_system(
            &parsed.system,
            &catalogue,
            &taffeta::format1::ExportOptions::new("placeholder"),
        )
        .expect("exports");
        let doc = export.component.as_ref().expect("one component");
        assert!(matches!(
            doc.surfaces[0].medium_after.as_ref(),
            Some(MediumRef::Inline { inline, .. }) if inline.name == id
        ));
    }
}

#[test]
fn generator_detection_matches_a_designed_singlet_and_rejects_modified_ones() {
    use taffeta::lenses::{Singlet, SingletSpec};
    use taffeta_seq::builder::{Row, SystemBuilder};

    let catalogue = presets();
    let spec = SingletSpec {
        focal_length_mm: 100.0,
        bending: 0.0,
        glass: "N-BK7".to_string(),
        center_thickness_mm: 4.0,
        semi_diameter_mm: Some(12.0),
        image_plane: true,
    };
    let singlet = Singlet::design(&spec, &catalogue).expect("design singlet");
    let generated = singlet.build(&catalogue).expect("build singlet");
    let found = try_generate(&generated, &catalogue).expect("generator match");
    assert_eq!(found.generator.name, "Singlet");
    let focal = found.generator.detail["focal_length_mm"]
        .as_f64()
        .expect("focal length detail");
    assert!((focal - 100.0).abs() < 1e-6, "{focal}");

    let modified = SystemBuilder::new()
        .row(Row::new(100.0, 4.0).glass("N-BK7").semi_diameter(12.0))
        .row(Row::new(-100.0, 0.0).conic(0.2).semi_diameter(12.0))
        .build(&catalogue)
        .expect("modified singlet");
    assert!(try_generate(&modified, &catalogue).is_none());
}

#[test]
fn catalogue_loader_reads_extended_agf_formulas_and_skips_malformed_records() {
    let temp = TempDir::new("agf");
    let agf = [
        "NM TEST12 1.200000E+01 0 1.5 50",
        "CD 2.25 0 0 0 0 0 0 0 0 0",
        "LD 0.35 2.0",
        "",
        "NM TEST13 13 0 1.414 50",
        "CD 2.0 0 0 0 0 0 0 0 0 0",
        "",
        "NM BROKEN 13 0 0 0",
        "CD 1.0 _ 0 0 0 0 0 0 0 0",
    ]
    .join("\n");
    write_fixture(temp.path(), "sources/ZemaxSims/_Presets/AGF/test.agf", &agf);
    let loaded = load_catalogue(temp.path()).expect("load catalogue");
    assert_eq!(loaded.agf_files, 1);
    assert_eq!(loaded.agf_glasses, 2);
    assert_eq!(loaded.agf_skipped, 1);
    assert!(loaded.agf_errors.is_empty(), "{:?}", loaded.agf_errors);
    let test12 = loaded.library.get("TEST12").expect("formula 12 glass");
    assert!((test12.n(lines::D) - 1.5).abs() < 1e-12);
    assert_eq!(test12.validity_nm(), Some((350.0, 2000.0)));
    let test13 = loaded.library.get("TEST13").expect("formula 13 glass");
    assert!((test13.n(lines::D) - std::f64::consts::SQRT_2).abs() < 1e-12);
    assert!(loaded.library.get("BROKEN").is_none());
}

#[test]
fn overview_conversion_writes_schema_outputs_and_counts() {
    let temp = TempDir::new("overview");
    let root = temp.path();
    write_fixture(
        root,
        "sources/LensLibrary/prescription_files/e2e.txt",
        &lenslibrary_text(),
    );
    write_fixture(root, "sources/lensed/lenses/e2e.json", &lensed_json());
    write_fixture(root, "sources/lensed/lenses/bad.json", &bad_lensed_json());
    write_fixture(root, "sources/OpticsDatabase/Optics/Simple/e2e.optc", OPTC_TEXT);
    write_fixture(
        root,
        "sources/os-optics-lens/records/00/e2e/project.json",
        &compound_project_json(),
    );
    write_fixture(root, "sources/ZemaxSims/Test/e2e.zmx", ZMX_SOURCE);

    let overview = json!({
        "schema": "taffeta.literature-overview/test",
        "designs": [
            {
                "id": "LensLibrary:e2e",
                "source": "LensLibrary",
                "format": "txt",
                "name": "LensLibrary e2e",
                "zmx_files": [],
                "prescription_files": ["sources/LensLibrary/prescription_files/e2e.txt"],
                "patent_refs": [{"raw": "US 1,234,567"}],
                "primary_patent": "US1234567"
            },
            {
                "id": "lensed:e2e",
                "source": "lensed",
                "format": "lensed-rig-json",
                "name": "lensed e2e",
                "file": "sources/lensed/lenses/e2e.json",
                "patent_refs": [],
                "primary_patent": null
            },
            {
                "id": "lensed:bad",
                "source": "lensed",
                "format": "lensed-rig-json",
                "name": "bad lensed e2e",
                "file": "sources/lensed/lenses/bad.json"
            },
            {
                "id": "OpticsDatabase:e2e.optc",
                "source": "OpticsDatabase",
                "format": "optc",
                "name": "OpticsDatabase e2e",
                "file": "sources/OpticsDatabase/Optics/Simple/e2e.optc"
            },
            {
                "id": "os-optics-lens:e2e",
                "source": "os-optics-lens",
                "format": "opensci-json",
                "name": "os-optics e2e",
                "project_file": "sources/os-optics-lens/records/00/e2e/project.json"
            },
            {
                "id": "ZemaxSims:e2e",
                "source": "ZemaxSims",
                "format": "zmx",
                "name": "ZemaxSims e2e",
                "zmx_files": ["sources/ZemaxSims/Test/e2e.zmx"]
            },
            {
                "id": "LensLibrary:skipped",
                "source": "LensLibrary",
                "format": "properties-only",
                "name": "skipped",
                "zmx_files": [],
                "prescription_files": []
            }
        ]
    });
    write_fixture(root, "overview.json", &overview.to_string());

    let out_root = root.join("format1");
    let options = ConvertOptions {
        data_root: root.to_path_buf(),
        out_root: out_root.clone(),
    };
    let summary = convert_overview(&options).expect("convert overview");
    assert_eq!(summary.counts.total_designs, 7);
    assert_eq!(summary.counts.converted, 5);
    assert_eq!(summary.counts.failed, 1);
    assert_eq!(summary.counts.skipped, 1);
    assert_eq!(summary.counts.outputs, 5);
    assert_eq!(
        summary.counts.failed + summary.counts.converted + summary.counts.skipped,
        7
    );
    assert_eq!(summary.sources["LensLibrary"].total, 2);
    assert_eq!(summary.sources["LensLibrary"].converted, 1);
    assert_eq!(summary.sources["LensLibrary"].skipped, 1);
    assert_eq!(summary.sources["lensed"].failed, 1);
    assert_eq!(summary.sources["ZemaxSims"].converted, 1);

    let index_path = out_root.join("index.json");
    assert_eq!(summary.index_path, index_path);
    let index: Value =
        serde_json::from_str(&fs::read_to_string(&index_path).expect("read index")).expect("parse index");
    assert_eq!(index["schema"], "taffeta.literature-index/1");
    assert_eq!(index["summary"]["total_designs"], 7);
    assert_eq!(index["summary"]["converted"], 5);
    assert_eq!(index["summary"]["failed"], 1);
    assert_eq!(index["summary"]["skipped"], 1);
    assert_eq!(index["summary"]["outputs"], 5);
    assert!(index["summary"]["generator_counts"].is_object());
    assert_eq!(index["sources"]["LensLibrary"]["converted"], 1);
    assert_eq!(index["sources"]["lensed"]["failed"], 1);
    assert_eq!(index["catalog"]["agf_files"], 0);

    let designs = index["designs"].as_array().expect("designs array");
    assert_eq!(designs.len(), 7);
    let by_id = |id: &str| {
        designs
            .iter()
            .find(|design| design["id"].as_str() == Some(id))
            .unwrap_or_else(|| panic!("missing design {id}"))
    };

    let lenslibrary = by_id("LensLibrary:e2e");
    assert_eq!(lenslibrary["status"], "converted");
    assert_eq!(lenslibrary["patent_refs"][0], "US 1,234,567");
    assert_eq!(lenslibrary["primary_patent"], "US1234567");
    let directory = PathBuf::from(lenslibrary["directory"].as_str().expect("directory"));
    assert!(out_root.join(&directory).is_dir(), "{directory:?}");
    let outputs = lenslibrary["outputs"].as_array().expect("outputs");
    assert_eq!(outputs.len(), 1);
    assert_eq!(outputs[0]["kind"], "assembly");
    assert_eq!(outputs[0]["component_count"], 2);
    assert!(
        outputs[0]["findings"]
            .as_array()
            .is_some_and(|findings| !findings.is_empty())
    );
    let files = outputs[0]["files"].as_array().expect("files");
    assert_eq!(files.len(), 3);
    for file in files {
        let relative = file.as_str().expect("file path");
        assert!(out_root.join(relative).is_file(), "missing output {relative}");
    }
    let assembly_path = out_root.join(outputs[0]["path"].as_str().expect("primary path"));
    let assembly: Value =
        serde_json::from_str(&fs::read_to_string(assembly_path).expect("read assembly")).expect("parse assembly");
    assert_eq!(assembly["format"], "taffeta.assembly/1");

    let skipped = by_id("LensLibrary:skipped");
    assert_eq!(skipped["status"], "skipped");
    assert!(
        skipped["reason"]
            .as_str()
            .is_some_and(|reason| reason.contains("no machine-readable prescription"))
    );
    assert_eq!(skipped["outputs"], json!([]));

    let failed = by_id("lensed:bad");
    assert_eq!(failed["status"], "failed");
    assert!(failed["reason"].as_str().is_some_and(|reason| reason.contains("toric")));
    assert_eq!(failed["outputs"], json!([]));

    for id in [
        "lensed:e2e",
        "OpticsDatabase:e2e.optc",
        "os-optics-lens:e2e",
        "ZemaxSims:e2e",
    ] {
        let design = by_id(id);
        assert_eq!(design["status"], "converted", "{id}: {design}");
        assert!(design["directory"].as_str().is_some(), "{id}");
        assert!(!design["outputs"].as_array().expect("outputs").is_empty(), "{id}");
    }

    let zmx = by_id("ZemaxSims:e2e");
    let zmx_output = &zmx["outputs"][0];
    assert_eq!(zmx_output["kind"], "assembly");
    let component_path = out_root.join(zmx_output["files"][1].as_str().expect("component file"));
    let component: Value =
        serde_json::from_str(&fs::read_to_string(component_path).expect("read component")).expect("parse component");
    assert_eq!(component["format"], "taffeta.component/1");
    assert_eq!(component["kind"], "stack");
}
