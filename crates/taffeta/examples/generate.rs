//! Generates lenses from requirements and prints what they do.
//!
//! ```sh
//! cargo run --release --example generate -- camera f=35 n=2.8 format=full-frame for=reflex
//! cargo run --release --example generate -- zoom short=24 long=70 n=4 format=full-frame
//! cargo run --release --example generate -- eyepiece f=20 field=30 pupil=4 relief=15
//! cargo run --release --example generate -- achromat f=100 n=5 vendors=OHARA,CDGM
//! cargo run --release --example generate -- apochromat f=500 n=7 cemented=no
//! cargo run --release --example generate -- telescope kind=ritchey-chretien d=200 n=8 mag=80
//! cargo run --release --example generate -- endoscope length=300 d=5 field=35 n=6
//! cargo run --release --example generate -- projection throw=1.5 width=2000 n=2.4 panel=14x8 shift=0.5
//! cargo run --release --example generate -- anamorphic f=50 squeeze=1.33 n=2.8 format=super35
//! ```
//!
//! Every option has a default. `out=<directory>` also writes each design as a lens file, and
//! `patents=any` or `patents=modern` allows lenses whose patents may still be in force; `modern` takes only
//! designs first patented in 2002 or later.

use std::collections::BTreeMap;
use std::path::Path;

use taffeta::generators::{
    AnamorphicSpec, CameraSpec, Design, DesignLibrary, EndoscopeKind, EndoscopeSpec, Eyepiece, EyepieceSpec, Format,
    ObjectiveKind, ObjectiveSpec, Patents, ProjectionSpec, Purpose, Selection, TelescopeKind, TelescopeSpec, Viewing,
    ZoomSpec, anamorphic_lenses, endoscope, eyepieces, objectives, projection_lenses, select, telescope, zoom_lenses,
};

type Failure = Box<dyn std::error::Error>;

/// The `key=value` options, each marked once it is read.
struct Options(BTreeMap<String, String>);

impl Options {
    fn text(&mut self, key: &str) -> Option<String> {
        self.0.remove(key)
    }

    fn number(&mut self, key: &str, default: f64) -> Result<f64, Failure> {
        match self.text(key) {
            Some(value) => value.parse().map_err(|_| format!("{key}={value} is no number").into()),
            None => Ok(default),
        }
    }

    fn optional(&mut self, key: &str) -> Result<Option<f64>, Failure> {
        Ok(Some(self.number(key, f64::NAN)?).filter(|value| !value.is_nan()))
    }

    fn yes(&mut self, key: &str, default: bool) -> bool {
        self.text(key).map_or(default, |value| value == "yes")
    }

    fn list(&mut self, key: &str) -> Vec<String> {
        self.text(key)
            .map(|value| value.split(',').map(str::to_string).collect())
            .unwrap_or_default()
    }

    fn format(&mut self, key: &str, default: Format) -> Result<Format, Failure> {
        let Some(name) = self.text(key) else {
            return Ok(default);
        };
        Ok(match name.as_str() {
            "full-frame" => Format::FullFrame,
            "aps-c" => Format::ApsC,
            "mft" => Format::MicroFourThirds,
            "super35" => Format::Super35,
            "medium" => Format::MediumFormat,
            "6x6" => Format::SixBySix,
            "1in" => Format::OneInch,
            "2/3in" => Format::TwoThirds,
            "compact" => Format::Compact,
            size => {
                let (width, height) = size.split_once('x').ok_or_else(|| format!("unknown format {size}"))?;
                Format::Size {
                    width_mm: width.parse()?,
                    height_mm: height.parse()?,
                }
            }
        })
    }

    fn purpose(&mut self) -> Result<Purpose, Failure> {
        let magnification = self.number("m", 1.0)?;
        Ok(match self.text("for").as_deref() {
            None | Some("general") => Purpose::General,
            Some("mirrorless") => Purpose::Mirrorless,
            Some("reflex") => Purpose::Reflex,
            Some("telephoto") => Purpose::Telephoto,
            Some("fisheye") => Purpose::Fisheye,
            Some("macro") => Purpose::Macro { magnification },
            Some("phone") => Purpose::Phone,
            Some("machine-vision") => Purpose::MachineVision,
            Some("cine") => Purpose::Cine,
            Some("simple") => Purpose::Simple,
            Some(other) => return Err(format!("unknown purpose {other}").into()),
        })
    }
}

struct Printer<'a> {
    library: &'a DesignLibrary,
    out: Option<String>,
    written: usize,
}

impl Printer<'_> {
    fn design(&mut self, design: &Design) -> Result<(), Failure> {
        let performance = &design.performance;
        println!("\n{}", design.name);
        println!(
            "  {}, f/{:.2}, {} elements, length {:.2} mm, widest {:.2} mm, {:.2} mm behind the last lens",
            if design.efl_mm.is_finite() {
                format!("f = {:.3} mm", design.efl_mm)
            } else {
                "no focal length (parallel in, parallel out)".to_string()
            },
            design.f_number,
            design.elements,
            design.length_mm,
            design.diameter_mm,
            design.rear_space_mm()
        );
        let spots: Vec<String> = performance
            .fields
            .iter()
            .map(|field| format!("{:.2}", 1000.0 * field.rms_spot_mm))
            .collect();
        println!(
            "  blur {:.2} µm rms (fields: {}), distortion {:.2} %, chief ray {:.1}°, light at the edge {:.0} %",
            1000.0 * performance.mean_spot_mm(),
            spots.join(", "),
            performance.distortion_percent(),
            performance.chief_angle_deg(),
            100.0 * performance.transmitted()
        );
        if let Some(origin) = &design.origin {
            println!(
                "  from {} x {:.4}, {}",
                origin.file,
                origin.scale,
                origin
                    .patents
                    .iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
                    .join(", ")
            );
        }
        for note in &design.notes {
            println!("  note: {note}");
        }
        if let Some(out) = &self.out {
            self.written += 1;
            let path = Path::new(out).join(format!("design-{:02}.json", self.written));
            let document = design.document(&self.library.materials)?;
            std::fs::create_dir_all(out)?;
            std::fs::write(&path, serde_json::to_string_pretty(&document)?)?;
            println!("  written to {}", path.display());
        }
        Ok(())
    }

    fn selection(&mut self, found: &Selection) -> Result<(), Failure> {
        for design in &found.designs {
            self.design(design)?;
        }
        left_out(&found.rejected);
        if let Some(nearest) = &found.nearest {
            println!("nothing found: {nearest}");
        }
        Ok(())
    }

    fn eyepiece(&mut self, eyepiece: &Eyepiece) -> Result<(), Failure> {
        self.design(&eyepiece.design)?;
        println!(
            "  eye relief {:.1} mm, blur {:.1} arcmin rms",
            eyepiece.eye_relief_mm,
            eyepiece.blur_arcmin()
        );
        Ok(())
    }
}

fn left_out(rejected: &BTreeMap<String, usize>) {
    println!("\nleft out:");
    for (reason, count) in rejected {
        println!("  {count:>5}  {reason}");
    }
}

fn main() -> Result<(), Failure> {
    let mut arguments = std::env::args().skip(1);
    let what = arguments.next().unwrap_or_else(|| "camera".to_string());
    let mut options = Options(
        arguments
            .map(|argument| {
                let (key, value) = argument
                    .split_once('=')
                    .ok_or_else(|| format!("expected key=value, got {argument}"))?;
                Ok((key.to_string(), value.to_string()))
            })
            .collect::<Result<_, String>>()?,
    );
    let repository = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let library = DesignLibrary::open(
        &repository.join("data/lenses"),
        &repository.join("crates/taffeta-materials/data/glass"),
    )?;
    let patents = match options.text("patents").as_deref() {
        None | Some("expired") => Patents::Expired,
        Some("any") => Patents::Any,
        Some("modern") => Patents::Modern,
        Some(other) => return Err(format!("unknown patents {other}").into()),
    };
    let count = options.number("count", 3.0)? as usize;
    let mut print = Printer {
        library: &library,
        out: options.text("out"),
        written: 0,
    };

    match what.as_str() {
        "camera" => {
            let spec = CameraSpec {
                focal_length_mm: options.number("f", 50.0)?,
                f_number: options.number("n", 2.0)?,
                format: options.format("format", Format::FullFrame)?,
                purpose: options.purpose()?,
                patents,
            };
            let mut wanted = spec.requirements();
            wanted.count = count;
            wanted.max_elements = options
                .optional("elements")?
                .map(|n| n as usize)
                .or(wanted.max_elements);
            wanted.max_length_mm = options.optional("length")?.or(wanted.max_length_mm);
            wanted.aspheres = options.yes("aspheres", wanted.aspheres);
            print.selection(&select(&library, &wanted)?)?;
        }
        "zoom" => {
            let n = options.number("n", 4.0)?;
            let spec = ZoomSpec {
                short_mm: options.number("short", 24.0)?,
                long_mm: options.number("long", 70.0)?,
                f_numbers: [n, options.number("n-long", n)?],
                format: options.format("format", Format::FullFrame)?,
                patents,
                max_length_mm: options.optional("length")?,
                preferred_glasses: true,
                count,
            };
            let zooms = zoom_lenses(&library, &spec)?;
            println!("{} zooms", zooms.designs.len());
            left_out(&zooms.rejected);
            for zoom in &zooms.designs {
                println!(
                    "\n== {} positions, mean blur {:.2} µm",
                    zoom.positions.len(),
                    1000.0 * zoom.mean_spot_mm()
                );
                for position in &zoom.positions {
                    print.design(position)?;
                }
            }
        }
        "eyepiece" => {
            let mut spec = EyepieceSpec::new(
                options.number("f", 20.0)?,
                options.number("field", 25.0)?,
                options.number("pupil", 3.0)?,
            );
            spec.min_eye_relief_mm = options.optional("relief")?;
            spec.outer_image = options.yes("outer-image", false);
            spec.patents = patents;
            spec.count = count;
            for eyepiece in eyepieces(&library, &spec)? {
                print.eyepiece(&eyepiece)?;
            }
        }
        "achromat" | "apochromat" => {
            let kind = match (what.as_str(), options.yes("cemented", true)) {
                ("achromat", true) => ObjectiveKind::CementedAchromat,
                ("achromat", false) => ObjectiveKind::AirSpacedAchromat,
                (_, true) => ObjectiveKind::CementedApochromat,
                (_, false) => ObjectiveKind::AirSpacedApochromat,
            };
            let mut spec = ObjectiveSpec::new(options.number("f", 100.0)?, options.number("n", 5.0)?, kind);
            spec.half_field_deg = options.number("field", spec.half_field_deg)?;
            spec.vendors = options.list("vendors");
            spec.crystals = options.yes("crystals", false);
            spec.glasses = options
                .list("glasses")
                .iter()
                .map(|glass| {
                    let (vendor, name) = glass.split_once(':').ok_or("write glasses as MAKER:NAME")?;
                    Ok((vendor.to_string(), name.to_string()))
                })
                .collect::<Result<_, &str>>()?;
            spec.count = count;
            for design in objectives(&library, &spec)? {
                print.design(&design)?;
            }
        }
        "telescope" => {
            let kind = match options.text("kind").as_deref() {
                None | Some("achromat") => TelescopeKind::Achromat(ObjectiveKind::CementedAchromat),
                Some("apochromat") => TelescopeKind::Achromat(ObjectiveKind::AirSpacedApochromat),
                Some("newtonian") => TelescopeKind::Newtonian,
                Some("cassegrain") => TelescopeKind::Cassegrain,
                Some("ritchey-chretien") => TelescopeKind::RitcheyChretien,
                Some("schmidt-cassegrain") => TelescopeKind::SchmidtCassegrain,
                Some("maksutov") => TelescopeKind::MaksutovCassegrain,
                Some(other) => return Err(format!("unknown telescope {other}").into()),
            };
            let mut spec = TelescopeSpec::new(kind, options.number("d", 100.0)?, options.number("n", 10.0)?);
            spec.half_field_deg = options.number("field", spec.half_field_deg)?;
            if let Some(magnification) = options.optional("mag")? {
                spec.viewing = Some(Viewing {
                    magnification,
                    half_field_deg: options.number("apparent", 25.0)?,
                });
            }
            let made = telescope(&library, &spec)?;
            for objective in made.objectives.iter().take(count) {
                print.design(objective)?;
            }
            for eyepiece in made.eyepieces.iter().take(count) {
                print.eyepiece(eyepiece)?;
            }
        }
        "endoscope" => {
            let kind = match options.optional("chip")? {
                Some(image_radius_mm) => EndoscopeKind::ChipOnTip { image_radius_mm },
                None => EndoscopeKind::Rigid {
                    working_length_mm: options.number("length", 300.0)?,
                    ocular_half_field_deg: options.optional("apparent")?,
                },
            };
            let made = endoscope(
                &library,
                &EndoscopeSpec {
                    half_field_deg: options.number("field", 35.0)?,
                    f_number: options.number("n", 6.0)?,
                    diameter_mm: options.number("d", 5.0)?,
                    kind,
                    patents,
                    vendors: options.list("vendors"),
                    count,
                },
            )?;
            print.selection(&made.objectives)?;
            if let Some(relay) = &made.relay {
                println!("\n== relay, used {} times", made.relay_count);
                print.design(&relay.design)?;
            }
            if let Some(train) = &made.train {
                println!("\n== objective and relays together");
                print.design(train)?;
            }
            for eyepiece in made.eyepieces.iter().take(count) {
                print.eyepiece(eyepiece)?;
            }
        }
        "projection" => {
            let spec = ProjectionSpec {
                panel: options.format(
                    "panel",
                    Format::Size {
                        width_mm: 14.0,
                        height_mm: 8.0,
                    },
                )?,
                throw_ratio: options.number("throw", 1.5)?,
                screen_width_mm: options.number("width", 2000.0)?,
                f_number: options.number("n", 2.4)?,
                shift: options.number("shift", 0.0)?,
                prism_mm: options.number("prism", 0.0)?,
                max_chief_angle_deg: options.optional("telecentric")?,
                patents,
                count,
            };
            print.selection(&projection_lenses(&library, &spec)?)?;
        }
        "anamorphic" => {
            let made = anamorphic_lenses(
                &library,
                &AnamorphicSpec {
                    focal_length_mm: options.number("f", 50.0)?,
                    squeeze: options.number("squeeze", 1.33)?,
                    f_number: options.number("n", 2.8)?,
                    format: options.format("format", Format::Super35)?,
                    patents,
                    count,
                },
            )?;
            println!("== scaled anamorphic lenses: {}", made.integrated.len());
            left_out(&made.rejected);
            for design in &made.integrated {
                print.design(design)?;
            }
            println!(
                "\n== cylinder attachments: {}, from {} camera lenses",
                made.attached.len(),
                made.primes
            );
            for design in &made.attached {
                print.design(design)?;
            }
        }
        other => return Err(format!("unknown generator {other}; see the head of this example").into()),
    }
    if let Some(unknown) = options.0.keys().next() {
        eprintln!("option {unknown} was not used");
    }
    Ok(())
}
