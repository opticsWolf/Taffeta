// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! `.zmx` → sequential system: what each fixture imports to.
//!
//! The reference numbers come from two independent places: the file itself
//! (read by the test's own handful of lines of paraxial tracing, never the
//! conversion's) and `taffeta-seq`'s presets, whose prescriptions are *not* the
//! fixtures' — so the comparison against a preset is a documented difference in
//! design, not a precision check. Precision is checked against the test's own
//! trace of the same file.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use taffeta::Error;
use taffeta::import::{self, ImportedSystem, ImportWarningKind};
use taffeta_core::material::{MaterialLibrary, lines};
use taffeta_io::model::FormatOpticalSystem;
use taffeta_materials::{ModelGlass, NavetteMaterial, presets};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::{presets as seq_presets, Field};

/// The directory the `taffeta-io` fixtures live in.
fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../taffeta-io/tests/fixtures")
}

/// A fixture's path.
fn fixture(name: &str) -> PathBuf {
    fixtures().join(name)
}

/// A fixture of this crate's own, for what `taffeta-io` has no file for.
fn own_fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures").join(name)
}

/// A model glass, the way a catalogue would hold it.
fn model_glass(name: &str, nd: f64, vd: f64) -> Arc<NavetteMaterial<ModelGlass>> {
    Arc::new(NavetteMaterial::new(
        name,
        ModelGlass::new(nd, vd).expect("a model glass from catalog numbers"),
    ))
}

/// The built-in presets: enough for the Cooke triplet fixture, the plano-convex
/// one, the unit fixtures and the ISO-8859-1 asphere.
fn presets_catalogue() -> MaterialLibrary {
    presets()
}

/// The presets plus the glasses the other fixtures name, at their catalog
/// `n_d`/`V_d`.
///
/// The fixtures give no index hint for these, so without an entry the import has
/// to refuse them — which is what
/// [`a_glass_the_catalogue_lacks_is_named`] checks. The numbers are the
/// manufacturers' published ones, so a design imported through this catalogue is
/// the design at the `d` line whatever the model-glass fit does away from it.
fn extended_catalogue() -> MaterialLibrary {
    let mut library = presets();
    // The Double Gauss fixture's crown, light crown and flint.
    for (name, nd, vd) in [
        ("N-SSK2", 1.62229, 53.27),
        ("N-SK2", 1.60738, 56.65),
        ("F5", 1.60342, 38.03),
        // `lens2.zmx` and `circular_aperture_example_with_aperture.zmx`, whose
        // first records for these two glasses carry no usable hint at all.
        ("L-BAL35", 1.58913, 61.14),
        ("N-SK4", 1.61272, 58.63),
        ("SF1", 1.71736, 29.51),
    ] {
        library.insert(model_glass(name, nd, vd));
    }
    library
}

/// The relative difference between two numbers, or an infinity when one is zero.
fn relative(actual: f64, expected: f64) -> f64 {
    let scale = expected.abs().max(actual.abs());
    if scale == 0.0 {
        0.0
    } else {
        (actual - expected).abs() / scale
    }
}

/// Asserts two lengths agree to a relative `tolerance`.
#[track_caller]
fn assert_relative(actual: f64, expected: f64, tolerance: f64, what: &str) {
    assert!(
        relative(actual, expected) <= tolerance,
        "{what}: {actual} and {expected} differ by more than {tolerance} relative"
    );
}

/// The real index the file's glass has at a wavelength, from a catalogue.
fn file_index(
    surface: &taffeta_io::FormatSurface,
    catalogue: &MaterialLibrary,
    wavelength_nm: f64,
) -> f64 {
    match &surface.glass {
        Some(glass) => catalogue
            .get(&glass.name)
            .map_or(f64::NAN, |material| material.n(wavelength_nm)),
        None => 1.0,
    }
}

/// The effective focal length of the *file's* prescription, from a y–nu trace
/// written out here, so the import is compared against something that shares no
/// code with it.
///
/// The launch is a ray parallel to the axis at unit height; after the last
/// surface its slope is `u` and the focal length is `−1/u`.
fn reference_efl(
    model: &FormatOpticalSystem,
    catalogue: &MaterialLibrary,
    wavelength_nm: f64,
) -> f64 {
    let mut height = 1.0;
    let mut slope = 0.0;
    let mut n_before = 1.0;
    for surface in &model.surfaces[1..] {
        let mirror = surface.is_mirror();
        let n_after = if mirror { n_before } else { file_index(surface, catalogue, wavelength_nm) };
        let curvature = surface.curvature_per_mm;
        let power = if mirror {
            -2.0 * n_before * curvature
        } else {
            (n_after - n_before) * curvature
        };
        slope = (n_before * slope - height * power) / n_after;
        height += surface.thickness_mm * slope;
        n_before = n_after;
    }
    -1.0 / slope
}

/// The paraxial focal length of an imported system at a wavelength.
fn imported_efl(imported: &ImportedSystem, wavelength_nm: f64) -> f64 {
    let resolved = imported.system.resolve().expect("the imported system resolves");
    ParaxialSystem::new(&resolved, wavelength_nm)
        .expect("the paraxial model builds")
        .efl()
        .expect("the imported design has a focus")
}

#[test]
fn the_cooke_triplet_fixture_imports_to_its_own_prescription() {
    let catalogue = presets_catalogue();
    let imported = import::from_zmx_file(fixture("cooke_triplet_f4_5.zmx"), &catalogue)
        .unwrap_or_else(|error| panic!("the Cooke triplet imports: {error}"));

    assert_eq!(imported.name, "Cooke Triplet F/4.5");
    // SURF 1 to SURF 7: six optical surfaces and the image plane.
    assert_eq!(imported.system.len(), 7);
    assert_eq!(imported.system.stop_index(), Some(3), "SURF 4 is the stop");
    assert_eq!(imported.aperture.stop_index, Some(3));
    assert_eq!(imported.aperture.entrance_pupil_diameter_mm, Some(10.0));
    assert_eq!(imported.aperture.f_number, Some(4.5));
    // The image plane the file writes is a row with the image role.
    assert_eq!(imported.system.image_index(), Some(6));
    // The fields are the file's `YFLD 0 14 20`, as angles.
    assert_eq!(imported.fields.len(), 3);
    assert_eq!(imported.fields.fields()[0], Field::angle(0.0, 0.0));
    assert_eq!(imported.fields.fields()[1], Field::angle(0.0, 14.0));
    assert_eq!(imported.fields.fields()[2], Field::angle(0.0, 20.0));
    // `PWAV 2` is the second wavelength, so index 1.
    assert_eq!(imported.primary_wavelength_index, 1);
    assert_relative(imported.primary_wavelength_nm().expect("a primary wavelength"), 587.5618, 1e-9, "primary");
    assert_eq!(imported.wavelengths.len(), 3);

    // The entrance pupil diameter overrides the stop's own `DIAM 4.5`, which is
    // what defines the pupil in a Zemax file, and says so.
    assert!(
        imported
            .report
            .warnings
            .iter()
            // Warnings name the file's own surface number, `SURF 4`.
            .any(|warning| warning.kind == ImportWarningKind::Aperture && warning.surface == Some(4)),
        "the pupil override is reported: {}",
        imported.report
    );

    // Precision: the import traces the same prescription its own reference
    // trace does, to a part in a billion.
    let efl = imported_efl(&imported, lines::D);
    let reference = reference_efl(
        &taffeta_io::zmx::read(&std::fs::read_to_string(fixture("cooke_triplet_f4_5.zmx")).expect("utf-8 fixture"))
            .expect("the fixture reads"),
        &catalogue,
        lines::D,
    );
    assert_relative(efl, reference, 1e-9, "Cooke triplet EFL");
    assert!((efl - 50.02135050591799).abs() < 1e-9, "EFL {efl}");

    // Against `taffeta-seq`'s own Cooke triplet: the same 50 mm f/4.5 triplet
    // topology, a different prescription (OpticsLab's preset against Optiland's
    // tutorial), so the focal lengths agree to 0.04 % and not to 1e-9. Both
    // glasses — SK16 and F2 — are the same two, so the difference is the radii
    // and thicknesses, not the catalogue.
    let preset = seq_presets::cooke_triplet_50mm(&catalogue).expect("the preset builds");
    let preset_resolved = preset.resolve().expect("the preset resolves");
    let preset_efl = ParaxialSystem::new(&preset_resolved, lines::D)
        .expect("the preset paraxial model")
        .efl()
        .expect("the preset focuses");
    // 50.001377893984 mm is the number `MILESTONE.md` records for the preset,
    // traced with SK16 pinned to its d-line index; the presets ship the
    // dispersive N-SK16 fit, so the same design lands 8 nm away.
    assert_relative(preset_efl, 50.00138590456503, 1e-12, "the preset's EFL");
    assert!(
        relative(efl, preset_efl) < 1e-3,
        "the fixture is OpticsLab's f/4.5 Cooke and the preset Optiland's tutorial one, so 0.04 % \
         apart, not a part in a billion: {efl} against {preset_efl}"
    );
    assert!(
        relative(efl, preset_efl) > 1e-9,
        "if these agreed to 1e-9 the comparison would be vacuous"
    );
}

#[test]
fn the_double_gauss_fixture_imports_to_its_own_prescription() {
    let catalogue = extended_catalogue();
    let imported = import::from_zmx_file(fixture("double_gauss_f2_0.zmx"), &catalogue)
        .unwrap_or_else(|error| panic!("the Double Gauss imports: {error}"));

    assert_eq!(imported.name, "Double Gauss F/2.0");
    // SURF 1 to SURF 12.
    assert_eq!(imported.system.len(), 12);
    assert_eq!(imported.system.stop_index(), Some(5), "SURF 6 is the stop");
    assert_eq!(imported.system.image_index(), Some(11));
    assert_eq!(imported.aperture.entrance_pupil_diameter_mm, Some(25.0));

    let efl = imported_efl(&imported, lines::D);
    let text = taffeta_io::text::decode(&std::fs::read(fixture("double_gauss_f2_0.zmx")).expect("read"))
        .expect("decode");
    let reference = reference_efl(&taffeta_io::zmx::read(&text).expect("read"), &catalogue, lines::D);
    assert_relative(efl, reference, 1e-9, "Double Gauss EFL");
    assert!((efl - 50.002162605980374).abs() < 1e-9, "EFL {efl}");

    // Against `taffeta-seq`'s Double Gauss: that preset is the 100.2 mm f/1.7
    // Lautenbacher design in S-LAM3, S-BAH11 and N-SF5, while the fixture is a
    // 50 mm f/2.0 design in N-SSK2, N-SK2, F5 and N-SK16. Different prescription,
    // different glasses, different focal length — the difference is the design,
    // so the fixture lands at half the preset's focal length.
    let preset = seq_presets::double_gauss_100mm(&catalogue).expect("the preset builds");
    let preset_resolved = preset.resolve().expect("the preset resolves");
    let preset_efl = ParaxialSystem::new(&preset_resolved, lines::D)
        .expect("the preset paraxial model")
        .efl()
        .expect("the preset focuses");
    assert!((preset_efl - 100.207237).abs() < 1e-3, "preset EFL {preset_efl}");
    assert!(
        (0.49..0.51).contains(&(efl / preset_efl)),
        "the fixture is the 50 mm f/2 Double Gauss and the preset the 100.2 mm f/1.7 one, so the \
         ratio is a half: {} against {preset_efl}",
        efl
    );
}

#[test]
fn the_plano_convex_fixture_is_a_hundred_millimetres() {
    let catalogue = presets_catalogue();
    let imported = import::from_zmx_file(fixture("plano_convex_100mm.zmx"), &catalogue)
        .unwrap_or_else(|error| panic!("the plano-convex singlet imports: {error}"));
    assert_eq!(imported.system.len(), 3, "the two glass surfaces and the image");
    // This fixture flags no stop, so the entrance pupil diameter it declares has
    // nowhere to go; the import says so instead of inventing a stop.
    assert_eq!(imported.aperture.stop_index, None);
    assert!(
        imported
            .report
            .warnings
            .iter()
            .any(|warning| warning.kind == ImportWarningKind::Aperture),
        "the unattached pupil is reported: {}",
        imported.report
    );
    let efl = imported_efl(&imported, imported.primary_wavelength_nm().expect("a wavelength"));
    assert_relative(efl, 99.9999943641899, 1e-9, "EFL");
    assert!((efl - 100.0).abs() < 0.01, "EFL {efl} is 100 mm");
}

#[test]
fn the_unit_fixtures_import_to_one_system() {
    let catalogue = presets_catalogue();
    let millimetres = import::from_zmx_file(fixture("unit_mm.zmx"), &catalogue)
        .unwrap_or_else(|error| panic!("unit_mm imports: {error}"));
    for name in ["unit_cm.zmx", "unit_in.zmx", "unit_m.zmx"] {
        let other = import::from_zmx_file(fixture(name), &catalogue)
            .unwrap_or_else(|error| panic!("{name} imports: {error}"));
        assert_eq!(other.system.len(), millimetres.system.len(), "{name}");
        let left = other.system.resolve().expect("resolves");
        let right = millimetres.system.resolve().expect("resolves");
        for (a, b) in left.surfaces().iter().zip(right.surfaces()) {
            assert_relative(
                a.surface.geometry.paraxial_curvature(),
                b.surface.geometry.paraxial_curvature(),
                1e-12,
                name,
            );
            assert_relative(a.thickness_mm, b.thickness_mm, 1e-12, name);
            // The even-asphere terms land in the sag, so comparing sags compares
            // the coefficients without reaching into the geometry.
            for height in [0.5, 2.0, 5.0] {
                let sag_a = a.surface.geometry.sag(height, 0.0).expect("a sag");
                let sag_b = b.surface.geometry.sag(height, 0.0).expect("a sag");
                assert_relative(sag_a, sag_b, 1e-12, name);
            }
        }
        assert_relative(
            imported_efl(&other, lines::D),
            imported_efl(&millimetres, lines::D),
            1e-12,
            name,
        );
    }
}

#[test]
fn an_even_asphere_imports_its_terms() {
    let catalogue = presets_catalogue();
    let imported = import::from_zmx_file(fixture("unit_mm.zmx"), &catalogue)
        .unwrap_or_else(|error| panic!("unit_mm imports: {error}"));
    let resolved = imported.system.resolve().expect("resolves");
    let geometry = &resolved.surfaces()[0].surface.geometry;
    assert!(geometry.is_rotationally_symmetric());
    // The file's surface 1 is `CURV 0.02`, `CONI -0.5`, `PARM 1 1.5e-05`,
    // `PARM 2 -2.25e-08`: z = c·r²/(1 + √(1 − (1+k)c²r²)) + A₄r⁴ + A₆r⁶.
    let (c, k, a4, a6) = (0.02_f64, -0.5_f64, 1.5e-5, -2.25e-8);
    for height in [1.0, 3.0, 5.0] {
        let r2 = height * height;
        let root = (1.0 - (1.0 + k) * c * c * r2).sqrt();
        let expected = c * r2 / (1.0 + root) + a4 * r2 * r2 + a6 * r2 * r2 * r2;
        let sag = geometry.sag(height, 0.0).expect("a sag");
        assert_relative(sag, expected, 1e-12, "the asphere's sag");
    }
    // The second surface is a plain sphere.
    assert_relative(
        resolved.surfaces()[1].surface.geometry.paraxial_curvature(),
        -0.01,
        1e-12,
        "the flat-to-concave back",
    );
}

#[test]
fn a_fold_mirror_and_its_break_fold_the_axis() {
    let catalogue = presets_catalogue();
    let imported = import::from_zmx_file(own_fixture("fold_mirror_90deg.zmx"), &catalogue)
        .unwrap_or_else(|error| panic!("the fold fixture imports: {error}"));
    // The `COORDBRK` surface becomes the mirror's break, not a row.
    assert_eq!(imported.system.len(), 2, "the mirror and the image plane");
    assert!(imported.report.is_empty(), "nothing was approximated: {}", imported.report);

    let resolved = imported.system.resolve().expect("resolves");
    let mirror = &resolved.surfaces()[0];
    assert!(mirror.is_reflective(), "SURF 2 is `GLAS MIRROR`");
    let image = &resolved.surfaces()[1];
    // A 45° break about x turns the axis from +z to +y, so the image plane 20 mm
    // behind the mirror sits at (0, 20, 0) in global coordinates.
    assert_relative(image.vertex().y, 20.0, 1e-12, "the folded image height");
    assert!(image.vertex().z.abs() < 1e-12, "no axial travel: {:?}", image.vertex());
    assert_eq!(resolved.image_index(), Some(1));
}

#[test]
fn a_glass_the_catalogue_lacks_is_named() {
    // `lens2.zmx` names L-BAL35 and gives no index hint, so the presets cannot
    // model it: the import refuses instead of tracing another system.
    match import::from_zmx_file(fixture("lens2.zmx"), &presets_catalogue()) {
        Err(Error::UnknownGlass { name, suggestion, .. }) => {
            assert_eq!(name, "L-BAL35");
            assert!(suggestion.is_none() || suggestion.as_deref() != Some("L-BAL35"));
        }
        other => panic!("expected an unknown glass, got {other:?}"),
    }
    // With the glass in the catalogue the same file imports.
    let imported = import::from_zmx_file(fixture("lens2.zmx"), &extended_catalogue())
        .expect("lens2 imports with its glass in the catalogue");
    assert!(imported.system.len() > 1);
}

#[test]
fn a_glass_modelled_from_the_files_hints_is_reported() {
    // `lens1.zmx` names N-SF2 with `n_d`/`V_d` on the record and N-SK16 by name.
    let imported = import::from_zmx_file(fixture("lens1.zmx"), &presets_catalogue())
        .unwrap_or_else(|error| panic!("lens1 imports: {error}"));
    let modelled: Vec<&str> = imported
        .report
        .warnings
        .iter()
        .filter(|warning| warning.kind == ImportWarningKind::GlassModelled)
        .map(|warning| warning.detail.as_str())
        .collect();
    assert_eq!(modelled.len(), 2, "{modelled:?}");
    for (detail, glass) in modelled.iter().zip(["N-SF2", "N-LAK9"]) {
        assert!(detail.contains(glass), "{detail}");
        assert!(detail.contains("n_d"), "{detail}");
    }
}

#[test]
fn the_readers_findings_reach_the_import_report() {
    // The ISO-8859-1 asphere is laid out like a catalogue dump: solves, `MIRR`,
    // `SLAB`, `POPS` and 23 inactive wavelengths, none of them interpreted.
    let bytes = std::fs::read(fixture("asphere_iso_8859_1.zmx")).expect("the fixture reads");
    let imported =
        import::from_zmx_bytes(&bytes, &presets_catalogue()).expect("the asphere catalogue dump imports");
    let kinds: Vec<ImportWarningKind> = imported.report.warnings.iter().map(|w| w.kind).collect();
    for kind in [
        ImportWarningKind::SolveNotApplied,
        ImportWarningKind::IgnoredData,
    ] {
        assert!(kinds.contains(&kind), "expected a {kind} finding in {}", imported.report);
    }
    assert!(
        imported.report.warnings.iter().all(|warning| warning.line.is_some() || warning.surface.is_some()),
        "every finding names a line or a surface: {}",
        imported.report
    );
    // The floating apertures became footprint-solve rows.
    assert!(
        imported
            .system
            .surfaces
            .iter()
            .any(|surface| surface.clear_aperture.is_solved()),
        "FLAP marks rows for the solve"
    );
}

#[test]
fn every_fixture_imports_or_fails_with_a_named_reason() {
    let catalogue = extended_catalogue();
    let mut paths: Vec<PathBuf> = std::fs::read_dir(fixtures())
        .expect("the fixture directory lists")
        .map(|entry| entry.expect("a directory entry").path())
        .filter(|path| path.extension().is_some_and(|extension| extension == "zmx"))
        .collect();
    paths.sort();
    assert!(paths.len() >= 17, "expected the whole fixture set, found {}", paths.len());

    let mut imported = Vec::new();
    let mut refused = Vec::new();
    for path in &paths {
        let name = path
            .file_name()
            .map_or_else(String::new, |file| file.to_string_lossy().to_string());
        match import::from_zmx_file(path, &catalogue) {
            Ok(system) => {
                // An imported design is traceable: it has surfaces, a
                // wavelength and a field.
                assert!(!system.system.is_empty(), "{name} has surfaces");
                assert!(!system.wavelengths.is_empty(), "{name} has a wavelength");
                assert!(!system.fields.is_empty(), "{name} has a field");
                system.system.resolve().unwrap_or_else(|error| {
                    panic!("{name} resolves: {error}");
                });
                imported.push(name);
            }
            Err(error) => {
                let message = error.to_string();
                assert!(
                    message.len() > 40,
                    "{name} fails with a message that says what is wrong: {message}"
                );
                refused.push((name, message));
            }
        }
    }

    // The two mirror files are double-pass layouts — a return path with a
    // negative thickness — which the sequential model does not have, and the
    // grating file is a surface type the reader refuses. Everything else
    // imports.
    let refused_names: Vec<&str> = refused.iter().map(|(name, _)| name.as_str()).collect();
    assert_eq!(
        refused_names,
        [
            "flat_transmission_grating.zmx",
            "one_mirror_up_45deg.zmx",
            "simple_fold_mirror_up.zmx"
        ]
    );
    for (name, message) in &refused {
        match name.as_str() {
            "flat_transmission_grating.zmx" => assert!(message.contains("DGRATING"), "{message}"),
            _ => assert!(message.contains("negative"), "{message}"),
        }
    }
    assert_eq!(imported.len() + refused.len(), paths.len());
}

#[test]
fn a_design_with_nothing_after_the_object_is_refused() {
    let text = "MODE SEQ\nUNIT MM\nWAVM 1 0.5875618 1\nSURF 0\n  CURV 0\n  DISZ INFINITY\n";
    let model = taffeta_io::zmx::read(text).expect("the file reads");
    match import::from_model(&model, &presets_catalogue()) {
        Err(Error::InvalidParameter(message)) => {
            assert!(message.contains("object surface"), "{message}");
        }
        other => panic!("expected a refusal, got {other:?}"),
    }
}

#[test]
fn a_design_with_no_wavelength_is_refused() {
    let text = "MODE SEQ\nUNIT MM\nSURF 0\n  CURV 0\n  DISZ INFINITY\nSURF 1\n  CURV 0.02\n  DISZ 5\n  GLAS N-BK7\n";
    let model = taffeta_io::zmx::read(text).expect("the file reads");
    match import::from_model(&model, &presets_catalogue()) {
        Err(Error::InvalidParameter(message)) => {
            assert!(message.contains("wavelength"), "{message}");
        }
        other => panic!("expected a refusal, got {other:?}"),
    }
}

#[test]
fn a_coordinate_break_decenters_the_next_surface() {
    // `PARM 1`/`PARM 2` of a `COORDBRK` surface are a decenter in mm, which the
    // row model applies at the next surface's vertex.
    let text = "\
MODE SEQ
UNIT MM
WAVM 1 0.5875618 1
SURF 0
  TYPE STANDARD
  CURV 0
  DISZ INFINITY
SURF 1
  TYPE COORDBRK
  PARM 1 2.5
  PARM 2 -1.5
  PARM 3 0
  PARM 4 0
  PARM 5 0
  PARM 6 0
  DISZ 0
SURF 2
  TYPE STANDARD
  CURV 0
  DISZ 10
  DIAM 10
SURF 3
  TYPE STANDARD
  CURV 0
  DISZ 0
  DIAM 10
";
    let model = taffeta_io::zmx::read(text).expect("the file reads");
    let imported = import::from_model(&model, &presets_catalogue()).expect("the offset system imports");
    let resolved = imported.system.resolve().expect("resolves");
    // The break moves the surface after it, and the image keeps the offset.
    assert_relative(resolved.surfaces()[0].vertex().x, 2.5, 1e-12, "the decenter x");
    assert_relative(resolved.surfaces()[0].vertex().y, -1.5, 1e-12, "the decenter y");
    assert_relative(resolved.surfaces()[1].vertex().x, 2.5, 1e-12, "the offset image x");
    assert_relative(resolved.surfaces()[1].vertex().y, -1.5, 1e-12, "the offset image y");
    assert_relative(resolved.surfaces()[1].vertex().z, 10.0, 1e-12, "the axial gap");
}

#[test]
fn a_glass_name_is_case_insensitive_and_its_aliases_resolve() {
    // `n-bk7` is the presets' N-BK7 in lower case and `BK7` is its alias: both
    // have to reach the catalogue rather than become a modelled glass.
    let design = |glass: &str| {
        format!(
            "MODE SEQ\nUNIT MM\nWAVM 1 0.5875618 1\nSURF 0\n  CURV 0\n  DISZ INFINITY\nSURF 1\n  \
             CURV 0.02\n  DISZ 5\n  GLAS {glass}\n  DIAM 10\nSURF 2\n  CURV 0\n  DISZ 0\n  DIAM 10\n"
        )
    };
    let catalogue = presets_catalogue();
    let mut indices = Vec::new();
    for glass in ["N-BK7", "n-bk7", "BK7", "bk7"] {
        let imported = import::from_zmx(&design(glass), &catalogue)
            .unwrap_or_else(|error| panic!("`{glass}` imports: {error}"));
        assert!(
            !imported
                .report
                .warnings
                .iter()
                .any(|warning| warning.kind == ImportWarningKind::GlassModelled),
            "`{glass}` is in the catalogue: {}",
            imported.report
        );
        let resolved = imported.system.resolve().expect("resolves");
        indices.push(resolved.surfaces()[0].medium_after.n(lines::D));
    }
    assert!(indices.windows(2).all(|pair| (pair[0] - pair[1]).abs() < 1e-15), "{indices:?}");
    assert!((indices[0] - 1.5168).abs() < 1e-3, "N-BK7's d-line index: {}", indices[0]);
}
