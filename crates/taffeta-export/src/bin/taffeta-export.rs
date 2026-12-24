//! Reads a Format 1 document and writes it in the format that the output's file
//! ending names.

use std::path::PathBuf;
use std::process::ExitCode;

use taffeta_export::document::Document;
use taffeta_export::layout::Plane;
use taffeta_export::rays::RaySet;
use taffeta_export::{Error, Format, Options, Result, save, save_solids};
use taffeta_seq::analysis::FanAxis;

const USAGE: &str = "\
Usage: taffeta-export [OPTIONS] INPUT OUTPUT

Reads a taffeta.component/1 or taffeta.assembly/1 document and writes it as
.glb, .gltf (with a .bin beside it), .svg, .png, .pdf, .dxf, .step or .stl.

Options:
  --overwrite            replace OUTPUT when it exists
  --tolerance-mm X       distance of a mesh from its surface (default 0.01)
  --curve-tolerance-mm X distance of a sampled 2-D curve (default 0.001)
  --plane yz|xz          section plane of the 2-D formats (default yz)
  --image-mm X           add an image plane X mm after the last surface
  --rays N               rays of each fan, 2 or more, or 0 for none (default 9)
  --fields A,B,..        field angles in degrees, or object heights in mm
                         for an object at a finite distance (default 0)
  --wavelengths A,B,..   in nm (default 587.5618)
  --pixels N             longer side of a PNG (default 1600)
  --solid NAME           write only this part as STEP or STL
  --separate             write each solid as an STL of its own, named after
                         OUTPUT and the solid, such as doublet-lens-1.stl
  --no-labels            no names in the 2-D formats
  -h, --help             show this text
";

struct Args {
    files: Vec<PathBuf>,
    options: Options,
    overwrite: bool,
    separate: bool,
    axis: FanAxis,
    image_mm: Option<f64>,
    rays: usize,
    fields: Vec<f64>,
    wavelengths: Vec<f64>,
}

fn parse(mut words: impl Iterator<Item = std::ffi::OsString>) -> core::result::Result<Option<Args>, String> {
    let mut args = Args {
        files: Vec::new(),
        options: Options::default(),
        overwrite: false,
        separate: false,
        axis: FanAxis::Tangential,
        image_mm: None,
        rays: 9,
        fields: vec![0.0],
        wavelengths: vec![taffeta_core::material::lines::D],
    };
    let mut only_files = false;
    while let Some(word) = words.next() {
        let name = word.to_string_lossy().into_owned();
        if only_files || !name.starts_with('-') {
            args.files.push(word.into());
            continue;
        }
        let mut value = || -> core::result::Result<String, String> {
            let value = words.next().ok_or(format!("{name} needs a value"))?;
            value
                .into_string()
                .map_err(|_| format!("{name}: the value is not Unicode"))
        };
        let bad = |text: &str| format!("{name}: {text:?} is not a usable value");
        let number = |text: &str| {
            text.trim()
                .parse::<f64>()
                .ok()
                .filter(|v| v.is_finite())
                .ok_or(bad(text))
        };
        let count = |text: &str| text.trim().parse::<u32>().map_err(|_| bad(text));
        let numbers = |text: &str| text.split(',').map(number).collect::<core::result::Result<Vec<_>, _>>();
        match name.as_str() {
            "--" => only_files = true,
            "-h" | "--help" => return Ok(None),
            "--overwrite" => args.overwrite = true,
            "--separate" => args.separate = true,
            "--no-labels" => args.options.layout.labels = false,
            "--tolerance-mm" => args.options.tolerance_mm = number(&value()?)?,
            "--curve-tolerance-mm" => args.options.layout.curve_tolerance_mm = number(&value()?)?,
            "--image-mm" => args.image_mm = Some(number(&value()?)?),
            "--rays" => args.rays = count(&value()?)? as usize,
            "--pixels" => args.options.pixels = count(&value()?)?,
            "--fields" => args.fields = numbers(&value()?)?,
            "--wavelengths" => args.wavelengths = numbers(&value()?)?,
            "--solid" => args.options.solid = Some(value()?),
            "--plane" => {
                let text = value()?;
                (args.options.layout.plane, args.axis) = match text.to_ascii_lowercase().as_str() {
                    "yz" => (Plane::yz(), FanAxis::Tangential),
                    "xz" => (Plane::xz(), FanAxis::Sagittal),
                    _ => return Err(bad(&text)),
                };
            }
            _ => return Err(format!("unknown option {name}")),
        }
    }
    if args.files.len() != 2 {
        return Err("name one INPUT and one OUTPUT".into());
    }
    Ok(Some(args))
}

fn run(args: &Args) -> Result<Vec<String>> {
    let [input, output] = args.files.as_slice() else {
        return Ok(Vec::new());
    };
    // A wrong ending should not cost a trace.
    let format = Format::from_path(output)?;
    if args.separate && format != Format::Stl {
        return Err(Error::Invalid("--separate needs an OUTPUT that ends in .stl".into()));
    }
    let mut document = Document::read(input, &taffeta::materials::presets())?;
    if let Some(distance) = args.image_mm {
        document = document.with_image_plane(distance)?;
    }
    let mut model = document.model()?;
    if args.rays > 0 && format.shows_rays() {
        let rays = RaySet::through(document.system(), &args.fields, &args.wavelengths, args.axis, args.rays).map_err(
            |error| match error {
                Error::Invalid(why) => Error::Invalid(format!("{why}; --rays 0 leaves them out")),
                other => other,
            },
        )?;
        model = model.with_rays(rays);
    }
    let mut notes = document.findings;
    if args.separate {
        let (files, left_out) = save_solids(output, &model, &args.options, args.overwrite)?;
        notes.extend(files.iter().map(|file| format!("wrote {}", file.display())));
        notes.extend(left_out);
    } else {
        notes.extend(save(output, &model, &args.options, args.overwrite)?);
    }
    Ok(notes)
}

fn main() -> ExitCode {
    let args = match parse(std::env::args_os().skip(1)) {
        Ok(Some(args)) => args,
        Ok(None) => {
            print!("{USAGE}");
            return ExitCode::SUCCESS;
        }
        Err(message) => {
            eprintln!("taffeta-export: {message}\n\n{USAGE}");
            return ExitCode::from(2);
        }
    };
    match run(&args) {
        Ok(notes) => {
            for note in notes {
                eprintln!("note: {note}");
            }
            ExitCode::SUCCESS
        }
        Err(error) => {
            eprintln!("taffeta-export: {error}");
            ExitCode::FAILURE
        }
    }
}
