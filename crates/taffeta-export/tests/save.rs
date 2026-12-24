//! Files: the format by its ending, no silent replacement, and the program.

mod common;

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use common::{AnyError, TestResult, doublet, folded};
use taffeta_export::{Error, Format, Model, Options, save, save_solids};

/// A new, empty folder for one test.
fn folder(name: &str) -> Result<PathBuf, AnyError> {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    if folder.exists() {
        std::fs::remove_dir_all(&folder)?;
    }
    std::fs::create_dir_all(&folder)?;
    Ok(folder)
}

fn starts(format: Format) -> &'static [u8] {
    match format {
        Format::Glb => b"glTF",
        Format::Gltf => b"{",
        Format::Svg => b"<?xml",
        Format::Png => b"\x89PNG",
        Format::Pdf => b"%PDF",
        Format::Dxf => b"999",
        Format::Step => b"ISO-10303-21;",
        Format::Stl => b"Taffeta binary STL",
    }
}

#[test]
fn the_ending_names_the_format_and_nothing_is_replaced() -> TestResult {
    let folder = folder("save")?;
    let model = Model::from_system("Doublet", &doublet()?)?;
    let options = Options::default();
    for (ending, format) in Format::ALL {
        let path = folder.join(format!("a b.{}", ending.to_uppercase()));
        let saved = save(&path, &model, &options, false);
        if !format.is_available() {
            assert!(matches!(saved, Err(Error::MissingFeature { .. })));
            assert!(!path.exists());
            continue;
        }
        saved?;
        let written = std::fs::read(&path)?;
        assert!(written.starts_with(starts(format)), "{ending}");
        // A second time only when asked.
        std::fs::write(&path, "mine")?;
        assert!(matches!(save(&path, &model, &options, false), Err(Error::Exists(p)) if p == path));
        assert_eq!(std::fs::read(&path)?, b"mine");
        save(&path, &model, &options, true)?;
        assert!(std::fs::read(&path)? == written, "{ending}");
    }
    save(&folder.join("a.stp"), &model, &options, false)?;
    assert!(std::fs::read(folder.join("a.stp"))? == std::fs::read(folder.join("a b.STEP"))?);
    // The buffer of a .gltf is guarded too, and nothing is half written.
    let text = std::fs::read_to_string(folder.join("a b.GLTF"))?;
    assert!(text.contains("\"uri\": \"a%20b.bin\""));
    std::fs::write(folder.join("c.bin"), "mine")?;
    let refused = save(&folder.join("c.gltf"), &model, &options, false);
    assert!(matches!(refused, Err(Error::Exists(p)) if p.ends_with("c.bin")));
    assert!(!folder.join("c.gltf").exists());
    assert_eq!(std::fs::read(folder.join("c.bin"))?, b"mine");
    for name in ["x.iges", "x", ".svg"] {
        let refused = save(&folder.join(name), &model, &options, false);
        assert!(matches!(refused, Err(Error::Invalid(_))), "{name}");
    }
    Ok(())
}

#[test]
fn each_solid_gets_a_file_of_its_own() -> TestResult {
    let folder = folder("solids")?;
    let model = Model::from_system("Doublet", &doublet()?)?;
    let options = Options::default();
    let path = folder.join("doublet.stl");
    let (files, _) = save_solids(&path, &model, &options, false)?;
    assert_eq!(
        files,
        [folder.join("doublet-lens-1.stl"), folder.join("doublet-lens-2.stl")]
    );
    assert!(!path.exists());
    // Together they hold the triangles of the one file, in its order.
    save(&path, &model, &options, false)?;
    let mut joined = Vec::new();
    for file in &files {
        joined.extend_from_slice(&std::fs::read(file)?[84..]);
    }
    assert!(joined == std::fs::read(&path)?[84..]);

    // One file in the way stops them all.
    std::fs::remove_file(&files[0])?;
    std::fs::write(&files[1], "mine")?;
    assert!(matches!(save_solids(&path, &model, &options, false), Err(Error::Exists(p)) if p == files[1]));
    assert!(!files[0].exists());
    save_solids(&path, &model, &options, true)?;
    assert!(files[0].exists() && std::fs::read(&files[1])? != b"mine");

    // Two solids of one name, and a name that is no file name.
    let mut twins = model.clone();
    for item in &mut twins.items {
        item.element.name = "a/b: C".into();
    }
    let (files, _) = save_solids(&folder.join("t.stl"), &twins, &options, false)?;
    assert_eq!(files, [folder.join("t-a-b-c.stl"), folder.join("t-a-b-c-2.stl")]);

    let only = Options {
        solid: Some("Lens 2".into()),
        ..Options::default()
    };
    let (files, _) = save_solids(&folder.join("o.stl"), &model, &only, false)?;
    assert_eq!(files, [folder.join("o-lens-2.stl")]);

    let (files, left_out) = save_solids(
        &folder.join("f.stl"),
        &Model::from_system("Folded", &folded()?)?,
        &options,
        false,
    )?;
    assert_eq!(files.len(), 1);
    assert!(left_out.iter().any(|note| note.contains("mirror")), "{left_out:?}");
    let refused = save_solids(&folder.join("x.glb"), &model, &options, false);
    assert!(matches!(refused, Err(Error::Invalid(_))));
    Ok(())
}

fn program(args: &[&str]) -> Result<Output, AnyError> {
    Ok(Command::new(env!("CARGO_BIN_EXE_taffeta-export")).args(args).output()?)
}

#[test]
fn the_program_writes_documents() -> TestResult {
    let folder = folder("program")?;
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("../taffeta-io/tests/data");
    let at = |file: &str| folder.join(file).to_string_lossy().into_owned();
    let input = |file: &str| data.join(file).to_string_lossy().into_owned();
    let assembly = input("example-doublet.assembly.json");
    let component = input("example-achromat.component.json");

    let out = program(&[&assembly, &at("d.svg"), "--image-mm", "90", "--fields", "0,1"])?;
    assert!(out.status.success(), "{out:?}");
    let text = std::fs::read_to_string(at("d.svg"))?;
    assert!(text.contains("<title>L1</title>") && text.contains("<title>L2</title>"));
    assert_eq!(text.matches("<title>Ray, ").count(), 18);

    let out = program(&["--rays", "0", "--plane", "xz", &component, &at("c.dxf")])?;
    assert!(out.status.success(), "{out:?}");
    let out = program(&[&component, &at("c.stl"), "--tolerance-mm", "0.05"])?;
    assert!(out.status.success(), "{out:?}");

    let again = program(&[&component, &at("c.stl")])?;
    assert_eq!(again.status.code(), Some(1));
    assert!(String::from_utf8(again.stderr)?.contains("exists"));
    assert!(program(&[&component, &at("c.stl"), "--overwrite"])?.status.success());

    let out = program(&[&assembly, &at("s.stl"), "--separate"])?;
    assert!(out.status.success(), "{out:?}");
    assert!(String::from_utf8(out.stderr)?.contains("s-l1.stl"));
    assert!(folder.join("s-l1.stl").exists() && folder.join("s-l2.stl").exists());
    assert!(!folder.join("s.stl").exists());
    let wrong = program(&[&assembly, &at("s.glb"), "--separate"])?;
    assert!(String::from_utf8(wrong.stderr)?.contains("--separate"));

    for (args, message) in [
        (vec![component.as_str()], "one OUTPUT"),
        (vec![component.as_str(), "x.svg", "--plane", "ab"], "--plane"),
        (vec![component.as_str(), "x.svg", "--colour"], "unknown option"),
        (vec![component.as_str(), "x.svg", "--rays"], "needs a value"),
    ] {
        let out = program(&args)?;
        assert_eq!(out.status.code(), Some(2), "{args:?}");
        assert!(String::from_utf8(out.stderr)?.contains(message), "{args:?}");
    }
    let wrong = program(&[&input("nothing.json"), &at("n.svg")])?;
    assert!(String::from_utf8(wrong.stderr)?.contains("nothing.json"));
    Ok(())
}
