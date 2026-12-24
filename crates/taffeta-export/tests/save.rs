//! Files: the format by its ending, no silent replacement, and the program.

mod common;

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use common::{AnyError, TestResult, doublet};
use taffeta_export::{Error, Format, Model, Options, save};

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
        let missing =
            (format == Format::Png && !cfg!(feature = "png")) || (format == Format::Pdf && !cfg!(feature = "pdf"));
        if missing {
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
    // The buffer of a .gltf is guarded too, and nothing is half written.
    let text = std::fs::read_to_string(folder.join("a b.GLTF"))?;
    assert!(text.contains("\"uri\": \"a%20b.bin\""));
    std::fs::write(folder.join("c.bin"), "mine")?;
    let refused = save(&folder.join("c.gltf"), &model, &options, false);
    assert!(matches!(refused, Err(Error::Exists(p)) if p.ends_with("c.bin")));
    assert!(!folder.join("c.gltf").exists());
    assert_eq!(std::fs::read(folder.join("c.bin"))?, b"mine");
    for name in ["x.step", "x", ".svg"] {
        let refused = save(&folder.join(name), &model, &options, false);
        assert!(matches!(refused, Err(Error::Invalid(_))), "{name}");
    }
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
