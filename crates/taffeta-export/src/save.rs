//! One call for every format.
//!
//! [`encode`] gives the bytes, and [`save`] writes the format that the file
//! ending names. [`save`] refuses to replace a file unless it is told to.

use std::io::{ErrorKind, Write as _};
use std::path::{Path, PathBuf};

use crate::error::{Error, Result};
use crate::layout::{Layout, LayoutOptions};
use crate::model::Model;
use crate::render::{DEFAULT_PIXELS, to_pdf, to_png};
use crate::step::Step;
use crate::stl::Stl;
use crate::{dxf, gltf, svg};

/// The distance in mm between a mesh and its surface, when the caller names
/// none.
pub const DEFAULT_TOLERANCE_MM: f64 = 0.01;

/// What can be written.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    /// glTF 2.0 in one binary file.
    Glb,
    /// glTF 2.0 as text, with its vertices in a `.bin` file beside it.
    Gltf,
    /// The 2-D section as SVG.
    Svg,
    /// The 2-D section as a picture; needs the feature `png`.
    Png,
    /// The 2-D section as a PDF page; needs the feature `pdf`.
    Pdf,
    /// The 2-D section for a CAD program.
    Dxf,
    /// The solids and mirrors for a CAD program, with exact or smooth faces.
    Step,
    /// The solids for mechanical work, as triangles.
    Stl,
}

impl Format {
    /// Every format, with its file ending.
    pub const ALL: [(&'static str, Self); 8] = [
        ("glb", Self::Glb),
        ("gltf", Self::Gltf),
        ("svg", Self::Svg),
        ("png", Self::Png),
        ("pdf", Self::Pdf),
        ("dxf", Self::Dxf),
        ("step", Self::Step),
        ("stl", Self::Stl),
    ];

    /// The format of a name such as `glb`, in any case. `stp` is `step`.
    ///
    /// # Errors
    /// [`Error::Invalid`] for a name that is not in [`Format::ALL`].
    pub fn from_name(name: &str) -> Result<Self> {
        if name.eq_ignore_ascii_case("stp") {
            return Ok(Self::Step);
        }
        Self::ALL
            .iter()
            .find(|(ending, _)| ending.eq_ignore_ascii_case(name))
            .map(|&(_, format)| format)
            .ok_or_else(|| {
                let known: Vec<&str> = Self::ALL.iter().map(|(ending, _)| *ending).collect();
                Error::Invalid(format!(
                    "unknown format {name:?}; it must be one of {}",
                    known.join(", ")
                ))
            })
    }

    /// The format that a file ending names.
    ///
    /// # Errors
    /// As [`Format::from_name`].
    pub fn from_path(path: &Path) -> Result<Self> {
        Self::from_name(path.extension().and_then(|ending| ending.to_str()).unwrap_or(""))
    }

    /// Whether this build has its writer. Only PNG and PDF may be missing.
    #[must_use]
    pub fn is_available(self) -> bool {
        const PNG: bool = cfg!(feature = "png");
        const PDF: bool = cfg!(feature = "pdf");
        (PNG || self != Self::Png) && (PDF || self != Self::Pdf)
    }

    /// Whether it shows rays. STEP and STL hold parts only.
    #[must_use]
    pub fn shows_rays(self) -> bool {
        !matches!(self, Self::Step | Self::Stl)
    }

    /// Whether it is a 2-D section.
    #[must_use]
    pub fn is_section(self) -> bool {
        matches!(self, Self::Svg | Self::Png | Self::Pdf | Self::Dxf)
    }
}

/// The settings of all formats. Each format reads the ones that concern it.
#[derive(Debug, Clone, PartialEq)]
pub struct Options {
    /// The largest distance in mm between a mesh and its surface: glTF and STL.
    pub tolerance_mm: f64,
    /// The plane, the curve tolerance and the labels of a section.
    pub layout: LayoutOptions,
    /// The longer side of a PNG in pixels.
    pub pixels: u32,
    /// The only part to write as STEP or STL, by its name.
    pub solid: Option<String>,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            tolerance_mm: DEFAULT_TOLERANCE_MM,
            layout: LayoutOptions::default(),
            pixels: DEFAULT_PIXELS,
            solid: None,
        }
    }
}

/// An encoded system.
#[derive(Debug, Clone)]
pub struct Encoded {
    /// The file.
    pub bytes: Vec<u8>,
    /// The `.bin` file of [`Format::Gltf`].
    pub buffer: Option<Vec<u8>>,
    /// What the file leaves out, in words.
    pub notes: Vec<String>,
}

/// Encodes a model.
///
/// `buffer_name` is the name of the `.bin` file that a [`Format::Gltf`] document
/// refers to; the other formats ignore it.
///
/// # Errors
/// The errors of the writer: a mesh that cannot reach the tolerance, a plane
/// that cuts nothing, no solid, or a format that this build cannot write.
pub fn encode(model: &Model, format: Format, options: &Options, buffer_name: &str) -> Result<Encoded> {
    let plain = |bytes| Encoded {
        bytes,
        buffer: None,
        notes: Vec::new(),
    };
    if format.is_section() {
        let layout = Layout::new(model, &options.layout)?;
        let bytes = match format {
            Format::Png => to_png(&layout, options.pixels)?,
            Format::Pdf => to_pdf(&layout)?,
            Format::Dxf => dxf::to_dxf(&layout, options.layout.curve_tolerance_mm).into_bytes(),
            _ => svg::to_svg(&layout).into_bytes(),
        };
        return Ok(Encoded {
            notes: layout.notes,
            ..plain(bytes)
        });
    }
    if format == Format::Step {
        // Its faces do not come from a mesh.
        let step = Step::new(model, options.solid.as_deref())?;
        return Ok(Encoded {
            notes: left_out("STEP", &step.skipped),
            ..plain(step.text.into_bytes())
        });
    }
    let model = model.within(options.tolerance_mm)?;
    if format == Format::Stl {
        let stl = Stl::new(&model, options.solid.as_deref())?;
        return Ok(Encoded {
            notes: left_out("STL", &stl.skipped),
            ..plain(stl.bytes)
        });
    }
    let gltf = gltf::Gltf::new(&model)?;
    if format == Format::Glb {
        return Ok(plain(gltf.glb()?));
    }
    Ok(Encoded {
        bytes: gltf.json(buffer_name).into_bytes(),
        buffer: Some(gltf.bin),
        notes: Vec::new(),
    })
}

/// Writes a model to a file, in the format that its ending names. A `.gltf` file
/// gets a `.bin` file of the same name beside it.
///
/// Returns what the file leaves out, in words. Nothing is written unless the
/// whole system could be encoded.
///
/// # Errors
/// [`Error::Exists`] when a file is there and `overwrite` is false,
/// [`Error::Io`] when it cannot be written, and the errors of [`encode`].
pub fn save(path: &Path, model: &Model, options: &Options, overwrite: bool) -> Result<Vec<String>> {
    let format = Format::from_path(path)?;
    let beside = (format == Format::Gltf).then(|| path.with_extension("bin"));
    let taken = |path: &PathBuf| !overwrite && path.symlink_metadata().is_ok();
    for target in [Some(path.to_owned()), beside.clone()].into_iter().flatten() {
        if taken(&target) {
            return Err(Error::Exists(target));
        }
    }
    let name = beside.as_ref().and_then(|p| p.file_name()).map(|n| n.to_string_lossy());
    if name.as_ref().is_some_and(|n| n.contains('\u{fffd}')) {
        return Err(Error::Invalid(format!(
            "{}: the file name is not Unicode",
            path.display()
        )));
    }
    let encoded = encode(model, format, options, name.as_deref().unwrap_or(""))?;
    if let (Some(beside), Some(buffer)) = (&beside, &encoded.buffer) {
        write(beside, buffer, overwrite)?;
    }
    write(path, &encoded.bytes, overwrite)?;
    Ok(encoded.notes)
}

/// Writes each solid of a model to an STL file of its own.
///
/// STL has no names and no bodies, so a CAD program reads two cemented lenses in
/// one file as one object. From `doublet.stl` this makes `doublet-lens-1.stl`
/// and `doublet-lens-2.stl`: the name of the solid in lower case, with a number
/// behind it when two solids would share a file. [`Options::solid`] limits it to
/// the solids of that name.
///
/// Returns the files, and what they leave out, in words. Nothing is written
/// unless every solid could be encoded.
///
/// # Errors
/// [`Error::Invalid`] when the path does not end in `.stl` or there is no solid,
/// and the errors of [`save`].
pub fn save_solids(
    path: &Path,
    model: &Model,
    options: &Options,
    overwrite: bool,
) -> Result<(Vec<PathBuf>, Vec<String>)> {
    if Format::from_path(path)? != Format::Stl {
        return Err(Error::Invalid(format!(
            "{}: only STL is written as one file for each solid",
            path.display()
        )));
    }
    let model = model.within(options.tolerance_mm)?;
    let all = Stl::new(&model, options.solid.as_deref())?;
    let mut files: Vec<(PathBuf, Vec<u8>)> = Vec::new();
    for item in model.items.iter().filter(|item| Model::is_part(item)) {
        let name = &item.element.name;
        if options.solid.as_ref().is_some_and(|only| only != name) {
            continue;
        }
        let single = Model {
            items: vec![item.clone()],
            ..model.clone()
        };
        let mut target = beside(path, &file_part(name));
        let mut number = 2;
        while files.iter().any(|(taken, _)| *taken == target) {
            target = beside(path, &format!("{}-{number}", file_part(name)));
            number += 1;
        }
        files.push((target, Stl::new(&single, None)?.bytes));
    }
    if !overwrite && let Some((there, _)) = files.iter().find(|(file, _)| file.symlink_metadata().is_ok()) {
        return Err(Error::Exists(there.clone()));
    }
    for (file, bytes) in &files {
        write(file, bytes, overwrite)?;
    }
    Ok((
        files.into_iter().map(|(file, _)| file).collect(),
        left_out("STL", &all.skipped),
    ))
}

/// `folder/a.stl` and `lens-1` as `folder/a-lens-1.stl`.
fn beside(path: &Path, part: &str) -> PathBuf {
    let mut name = path.file_stem().unwrap_or_default().to_owned();
    name.push(format!("-{part}."));
    name.push(path.extension().unwrap_or_default());
    path.with_file_name(name)
}

/// The name of a solid as a part of a file name.
fn file_part(name: &str) -> String {
    let words: Vec<String> = name
        .split(|c: char| !c.is_alphanumeric())
        .filter(|word| !word.is_empty())
        .map(str::to_lowercase)
        .collect();
    if words.is_empty() {
        "solid".into()
    } else {
        words.join("-")
    }
}

fn left_out(format: &str, skipped: &[(String, String)]) -> Vec<String> {
    skipped
        .iter()
        .map(|(name, reason)| format!("Not in the {format}: {name} ({reason})."))
        .collect()
}

fn write(path: &Path, bytes: &[u8], overwrite: bool) -> Result<()> {
    let mut options = std::fs::OpenOptions::new();
    options.write(true);
    if overwrite {
        options.create(true).truncate(true);
    } else {
        options.create_new(true);
    }
    let failed = |source: std::io::Error| match source.kind() {
        ErrorKind::AlreadyExists => Error::Exists(path.to_owned()),
        _ => Error::Io {
            path: path.to_owned(),
            source,
        },
    };
    let mut file = options.open(path).map_err(failed)?;
    file.write_all(bytes).map_err(failed)
}
