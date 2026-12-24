//! STEP files read back as text: every reference exists, every shell is closed
//! and wound one way, and the shapes are written as what they are.
//!
//! `scripts/step-check.py` reads the same bodies with OpenCASCADE and compares
//! their volumes. Set `STEP_OUT` to a folder to have the files written there.

mod common;

use std::collections::HashMap;
use std::sync::Arc;

use common::{AnyError, TestResult, assembly, doublet, folded, gallery};
use taffeta_core::geometry::{
    AcylindricalRoof, Asphere, Axicon, Biconic, ForbesQbfs, ForbesQcon, SagDelta, Toroidal, XyPolynomial, XyTerm,
    Zernike,
};
use taffeta_core::interaction::{Reflective, Refractive};
use taffeta_core::{Aperture, Conic, Frame, Geometry, Surface, Vec3};
use taffeta_export::step::Step;
use taffeta_export::{Error, Model};
use taffeta_seq::builder::{Row, SystemBuilder};

/// The entities of a file by number: the keyword and the arguments.
struct Read {
    entities: HashMap<usize, (String, String)>,
}

fn references(text: &str) -> Vec<usize> {
    // Names in quotes may hold anything.
    let mut out = Vec::new();
    for (k, part) in text.split('\'').enumerate() {
        if k % 2 == 0 {
            for piece in part.split('#').skip(1) {
                let digits: String = piece.chars().take_while(char::is_ascii_digit).collect();
                out.extend(digits.parse::<usize>());
            }
        }
    }
    out
}

impl Read {
    fn new(text: &str) -> Result<Self, AnyError> {
        assert!(text.is_ascii());
        assert!(text.starts_with("ISO-10303-21;\nHEADER;\n") && text.ends_with("ENDSEC;\nEND-ISO-10303-21;\n"));
        let data = text.split("\nDATA;\n").nth(1).ok_or("no data")?;
        let mut entities = HashMap::new();
        for line in data.lines().take_while(|line| line.starts_with('#')) {
            let (id, rest) = line[1..].split_once('=').ok_or("no number")?;
            let rest = rest.strip_suffix(';').ok_or("no end")?;
            let at = rest.find('(').ok_or("no arguments")?;
            entities.insert(id.parse()?, (rest[..at].to_owned(), rest[at..].to_owned()));
        }
        let read = Self { entities };
        for (id, (kind, arguments)) in &read.entities {
            for to in references(arguments) {
                assert!(read.entities.contains_key(&to), "#{id} {kind} refers to #{to}");
            }
        }
        Ok(read)
    }

    fn count(&self, kind: &str) -> usize {
        self.entities.values().filter(|(k, _)| k == kind).count()
    }

    /// Follows references of these kinds, one after the other.
    fn below(&self, id: usize, kinds: &[&str]) -> Vec<usize> {
        let mut ids = vec![id];
        for kind in kinds {
            ids = ids
                .iter()
                .flat_map(|id| references(&self.entities[id].1))
                .filter(|id| self.entities[id].0.ends_with(kind))
                .collect();
        }
        ids
    }

    /// Checks that each edge of a closed shell is used once each way, and that
    /// each loop runs from vertex to vertex.
    fn check_shells(&self) {
        for (&id, (kind, _)) in &self.entities {
            if kind != "CLOSED_SHELL" {
                continue;
            }
            let mut uses = HashMap::<usize, Vec<bool>>::new();
            for around in self.below(id, &["ADVANCED_FACE", "BOUND", "EDGE_LOOP"]) {
                let mut ends = Vec::new();
                for oriented in self.below(around, &["ORIENTED_EDGE"]) {
                    let edge = self.below(oriented, &["EDGE_CURVE"])[0];
                    let forwards = self.entities[&oriented].1.ends_with(".T.)");
                    uses.entry(edge).or_default().push(forwards);
                    let mut vertices = references(&self.entities[&edge].1)[..2].to_vec();
                    if !forwards {
                        vertices.reverse();
                    }
                    ends.push(vertices);
                }
                for (k, end) in ends.iter().enumerate() {
                    assert_eq!(end[1], ends[(k + 1) % ends.len()][0], "loop #{around} is broken");
                }
            }
            for (edge, mut how) in uses {
                how.sort_unstable();
                assert_eq!(how, [false, true], "edge #{edge} of shell #{id}");
            }
        }
    }
}

fn keep(name: &str, text: &str) -> TestResult {
    if let Some(folder) = std::env::var_os("STEP_OUT") {
        std::fs::write(std::path::Path::new(&folder).join(format!("{name}.step")), text)?;
    }
    Ok(())
}

/// Writes a lens, with its volume and points of its true surfaces beside it.
fn keep_lens(name: &str, text: &str, faces: &[Surface; 2], volume: f64, allowed: f64) -> TestResult {
    keep(name, text)?;
    let Some(folder) = std::env::var_os("STEP_OUT") else {
        return Ok(());
    };
    let mut out = format!("{volume:?} {allowed:?}\n");
    for face in faces {
        let aperture = face.aperture.as_ref().ok_or("aperture")?;
        for k in 0..60 {
            // Points on a spiral, all over the aperture.
            let turn = 2.4 * f64::from(k);
            let r = 6.0 * (f64::from(k) / 60.0).sqrt();
            let (x, y) = (
                r * turn.cos() + aperture.decenter_x_mm,
                r * turn.sin() + aperture.decenter_y_mm,
            );
            if !aperture.contains(x, y) {
                continue;
            }
            let z = face.geometry.sag(x, y).ok_or("sag")?;
            let p = face.frame.to_global_point(Vec3::new(x, y, z));
            out.push_str(&format!("{:?} {:?} {:?}\n", p.x, p.y, p.z));
        }
    }
    std::fs::write(std::path::Path::new(&folder).join(format!("{name}.txt")), out)?;
    Ok(())
}

/// The volume between a front face and a plane 12 mm behind its vertex, over a
/// disc of 5 mm. Gauss points in the radius, even steps around.
fn lens_volume(front: &Surface) -> Result<f64, AnyError> {
    const NODES: [(f64, f64); 5] = [
        (0.0, 128.0 / 225.0),
        (0.538_469_310_105_683, 0.478_628_670_499_366_47),
        (-0.538_469_310_105_683, 0.478_628_670_499_366_47),
        (0.906_179_845_938_664, 0.236_926_885_056_189_08),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_08),
    ];
    const RINGS: usize = 200;
    const AROUND: usize = 720;
    let mut volume = 0.0;
    let half = 2.5 / RINGS as f64;
    for ring in 0..RINGS {
        for (node, weight) in NODES {
            let r = half * (2.0 * ring as f64 + 1.0 + node);
            for k in 0..AROUND {
                let (sin, cos) = (std::f64::consts::TAU * k as f64 / AROUND as f64).sin_cos();
                let sag = front.geometry.sag(r * cos, r * sin).ok_or("sag")?;
                volume += (12.0 - sag) * r * weight * half * std::f64::consts::TAU / AROUND as f64;
            }
        }
    }
    Ok(volume)
}

fn surface(geometry: impl Geometry + 'static, aperture: Aperture, frame: Frame) -> Surface {
    Surface::new(Arc::new(geometry), Arc::new(Refractive { branching: false }))
        .with_aperture(aperture)
        .with_frame(frame)
}

/// A model of one lens between two faces, or of one mirror.
fn model(name: &str, faces: Vec<Surface>) -> Result<Model, AnyError> {
    let mut model = Model::from_system(name, &if faces.len() == 2 { doublet()? } else { folded()? })?;
    let role = if faces.len() == 2 { "Lens 1" } else { "Surface 3" };
    model.items.retain(|item| item.element.name == role);
    let element = &mut model.items[0].element;
    element.name = name.into();
    element.mesh = match faces.as_slice() {
        [front, back] => taffeta_export::mesh::lens_solid(front, back)?,
        [only] => taffeta_export::mesh::tessellate(only)?,
        _ => return Err("one or two faces".into()),
    };
    for (view, face) in element.surfaces.iter_mut().zip(faces) {
        view.surface = face;
    }
    Ok(model)
}

#[test]
fn a_doublet_is_two_named_parts_of_exact_faces() -> TestResult {
    let step = Step::new(&Model::from_system("Doublet", &doublet()?)?, None)?;
    keep("doublet", &step.text)?;
    assert_eq!(step.parts, ["Lens 1", "Lens 2"]);
    assert!(step.skipped.iter().any(|(name, _)| name == "Image plane"));
    let read = Read::new(&step.text)?;
    read.check_shells();
    for (kind, count) in [
        ("MANIFOLD_SOLID_BREP", 2),
        ("SPHERICAL_SURFACE", 4),
        ("CYLINDRICAL_SURFACE", 2),
        ("CIRCLE", 4),
        ("NEXT_ASSEMBLY_USAGE_OCCURRENCE", 2),
        ("PRODUCT", 3),
    ] {
        assert_eq!(read.count(kind), count, "{kind}");
    }
    assert!(!step.text.contains("B_SPLINE"));
    assert!(step.text.contains("PRODUCT('Lens 2','Lens 2'"));
    let only = Step::new(&Model::from_system("Doublet", &doublet()?)?, Some("Lens 2"))?;
    assert_eq!(only.parts, ["Lens 2"]);
    Ok(())
}

#[test]
fn a_mirror_is_a_surface_and_every_system_is_sound() -> TestResult {
    let mut models = gallery()?;
    let build = assembly("example-doublet.assembly.json")?;
    models.push(("assembly", Model::from_assembly("Assembly", &build)?));
    for (name, model) in models {
        let step = Step::new(&model, None)?;
        keep(name, &step.text)?;
        println!("{name}: {:?}, without {:?}", step.parts, step.skipped);
        assert_eq!(step.parts.len() + step.skipped.len(), model.items.len(), "{name}");
        let read = Read::new(&step.text)?;
        read.check_shells();
        assert_eq!(
            read.count("CLOSED_SHELL"),
            model.items.iter().filter(|item| Model::is_part(item)).count(),
            "{name}"
        );
        if name == "folded" {
            assert_eq!(step.parts, ["Lens 1", "Surface 3"]);
            assert_eq!(read.count("OPEN_SHELL"), 1);
        }
    }
    Ok(())
}

fn tilted() -> Result<Frame, AnyError> {
    Ok(Frame::from_tilts_deg(Vec3::new(3.0, -2.0, 7.0), 20.0, -35.0, 50.0)?)
}

/// Every shape as the front of a lens with a plane back.
fn shapes() -> Result<Vec<(&'static str, Surface, &'static str)>, AnyError> {
    const TURNED: &str = "SURFACE_OF_REVOLUTION";
    const PATCH: &str = "B_SPLINE_SURFACE_WITH_KNOTS";
    let disc = Aperture::circular(5.0);
    let term = |x_power, y_power, coefficient| XyTerm {
        x_power,
        y_power,
        coefficient,
    };
    let xy = vec![term(1, 1, 4e-3), term(3, 0, 6e-4), term(2, 2, -1e-4), term(0, 5, 2e-5)];
    let even = Asphere::from_radius(24.0, -0.5, vec![2e-5, -1e-6, 3e-8])?;
    let zernike = vec![(5, 0.05), (8, -0.03), (14, 0.02), (22, 0.01)];
    let delta = SagDelta::new(
        Arc::new(Conic::from_radius(24.0, 0.0)?),
        Zernike::delta(5.0, vec![(6, 0.02), (10, 0.015)])?,
    )
    .with_decenter([0.4, -0.3]);
    let on = |geometry: Arc<dyn Geometry>| -> Result<Surface, AnyError> {
        Ok(Surface::new(geometry, Arc::new(Refractive { branching: false }))
            .with_aperture(disc.clone())
            .with_frame(tilted()?))
    };
    Ok(vec![
        ("paraboloid", on(Arc::new(Conic::from_radius(12.0, -1.0)?))?, TURNED),
        ("asphere", on(Arc::new(even))?, TURNED),
        (
            "qcon",
            on(Arc::new(ForbesQcon::from_radius(
                18.0,
                -0.8,
                5.2,
                vec![0.12, -0.05, 0.02],
            )?))?,
            TURNED,
        ),
        (
            "qbfs",
            on(Arc::new(ForbesQbfs::from_radius(18.0, 5.2, vec![0.05, -0.02, 0.01])?))?,
            TURNED,
        ),
        ("axicon", on(Arc::new(Axicon::from_base_angle_deg(20.0)?))?, TURNED),
        (
            "biconic",
            on(Arc::new(Biconic::from_radii(20.0, -0.4, -35.0, 0.3)?))?,
            PATCH,
        ),
        // The aperture reaches 62 % of the radius, and its corners 88 %.
        (
            "cylinder",
            on(Arc::new(Biconic::from_radii(f64::INFINITY, 0.0, 8.0, 0.0)?))?,
            PATCH,
        ),
        ("toroid", on(Arc::new(Toroidal::from_radii(40.0, 12.0, -0.5)?))?, PATCH),
        ("xy", on(Arc::new(XyPolynomial::from_radius(50.0, 0.0, xy)?))?, PATCH),
        (
            "zernike",
            on(Arc::new(Zernike::from_radius(40.0, 0.0, 5.0, zernike)?))?,
            PATCH,
        ),
        ("zernike-departure", on(Arc::new(delta))?, PATCH),
        (
            "powell",
            on(Arc::new(AcylindricalRoof::from_curvature(1.2, -2.0, 0.6)?))?,
            PATCH,
        ),
    ])
}

#[test]
fn every_shape_makes_a_closed_lens() -> TestResult {
    for (name, front, kind) in shapes()? {
        // Thick enough for the steepest face.
        let step = Frame::translation(Vec3::z() * 12.0)?;
        let back = surface(Conic::plane(), Aperture::circular(5.0), front.frame.then(&step));
        let faces = [front, back];
        let step = Step::new(&model(name, faces.to_vec())?, None)?;
        // The even steps of the integral cross the ridge of a roof.
        let allowed = if name == "powell" { 1e-6 } else { 1e-7 };
        keep_lens(
            &format!("lens-{name}"),
            &step.text,
            &faces,
            lens_volume(&faces[0])?,
            allowed,
        )?;
        println!("{name}: {} bytes", step.text.len());
        let read = Read::new(&step.text)?;
        read.check_shells();
        // The ridge parts a roof, and with it the wall.
        let faces = if name == "powell" { 2 } else { 1 };
        assert_eq!(read.count(kind), faces, "{name}");
        assert_eq!(read.count("CYLINDRICAL_SURFACE"), faces, "{name}");
    }
    Ok(())
}

#[test]
fn every_rim_and_direction_makes_a_closed_lens() -> TestResult {
    let polygon = || Aperture::polygon(vec![(-3.0, -2.0), (3.0, -2.0), (3.0, 2.0), (0.0, 4.0), (-3.0, 2.0)]);
    let pairs = [
        ("cone", Aperture::circular(5.0), Aperture::circular(3.5)),
        (
            "frustum",
            Aperture::rectangular(5.0, 3.0),
            Aperture::rectangular(4.0, 3.0),
        ),
        ("ring", Aperture::annular(2.0, 5.0), Aperture::annular(1.5, 4.5)),
        (
            "ellipse",
            Aperture::elliptical(5.0, 3.0),
            Aperture::elliptical(5.0, 3.0),
        ),
        ("polygon", polygon(), polygon()),
        ("mixed", Aperture::rectangular(5.0, 3.0), Aperture::circular(4.0)),
        ("mixed-back", Aperture::circular(4.0), Aperture::rectangular(5.0, 3.0)),
        (
            "beside",
            Aperture::circular(3.0).decentered(1.0, 0.5),
            Aperture::circular(3.0).decentered(1.0, 0.5),
        ),
    ];
    for (name, a, b) in pairs {
        for (way, gap, roll) in [("", 4.0, 0.0), ("-turned", -4.0, 0.0), ("-rolled", 4.0, 90.0)] {
            for (kind, front) in [
                (
                    "asphere",
                    Arc::new(Asphere::from_radius(24.0, -0.5, vec![2e-5, -1e-6])?) as Arc<dyn Geometry>,
                ),
                ("sphere", Arc::new(Conic::from_radius(-20.0, 0.0)?)),
            ] {
                let front = Surface::new(front, Arc::new(Refractive { branching: false }))
                    .with_aperture(a.clone())
                    .with_frame(tilted()?);
                let step = Frame::from_tilts_deg(Vec3::z() * gap, 0.0, 0.0, roll)?;
                let back = surface(Conic::plane(), b.clone(), tilted()?.then(&step));
                let id = format!("rim-{name}{way}-{kind}");
                let faces = [front, back];
                let step = Step::new(&model(&id, faces.to_vec())?, None)?;
                // Between rims of different shape or turn there is more than one
                // wall, and the mesh takes another than the file.
                let unlike = name.starts_with("mixed") || way == "-rolled";
                let allowed = if unlike { 0.08 } else { 2e-3 };
                let mesh = taffeta_export::refine::lens_solid_within(&faces[0], &faces[1], 0.002)?;
                keep_lens(&id, &step.text, &faces, mesh.signed_volume_mm3(), allowed)?;
                Read::new(&step.text)?.check_shells();
            }
        }
    }
    // Roofs with their ridge along, across and beside the axis, on a rectangle
    // and on both faces.
    let roof = |aperture: Aperture, z: f64, roll: f64| -> Result<Surface, AnyError> {
        let frame = Frame::from_tilts_deg(Vec3::z() * z, 0.0, 0.0, roll)?;
        Ok(surface(
            AcylindricalRoof::from_curvature(0.1, -1.5, 0.4)?,
            aperture,
            frame,
        ))
    };
    let flat = |aperture: Aperture| -> Result<Surface, AnyError> {
        Ok(surface(Conic::plane(), aperture, Frame::translation(Vec3::z() * 9.0)?))
    };
    let beside = Aperture::circular(4.0).decentered(0.5, 1.5);
    let box_ = Aperture::rectangular(4.0, 3.0);
    for (id, front, back) in [
        ("roof-beside", roof(beside.clone(), 0.0, 0.0)?, flat(beside)?),
        ("roof-box", roof(box_.clone(), 0.0, 0.0)?, flat(box_.clone())?),
        (
            "roof-one-side",
            roof(box_.clone().decentered(0.0, 5.0), 0.0, 0.0)?,
            flat(box_.decentered(0.0, 5.0))?,
        ),
        (
            "roof-crossed",
            roof(Aperture::circular(3.0), 0.0, 0.0)?,
            roof(Aperture::circular(3.0), 9.0, 90.0)?,
        ),
    ] {
        let faces = [front, back];
        let step = Step::new(&model(id, faces.to_vec())?, None)?;
        let mesh = taffeta_export::refine::lens_solid_within(&faces[0], &faces[1], 0.002)?;
        keep_lens(&format!("rim-{id}"), &step.text, &faces, mesh.signed_volume_mm3(), 2e-3)?;
        Read::new(&step.text)?.check_shells();
    }
    // A wedge: the back face leans, so its rim is no circle about the axis.
    let front = surface(
        Conic::from_radius(30.0, 0.0)?,
        Aperture::circular(5.0),
        Frame::identity(),
    );
    let lean = Frame::from_tilts_deg(Vec3::z() * 5.0, 6.0, 0.0, 0.0)?;
    let back = surface(Conic::from_radius(-30.0, 0.0)?, Aperture::circular(5.0), lean);
    let step = Step::new(&model("wedge", vec![front, back])?, None)?;
    keep("rim-wedge", &step.text)?;
    Read::new(&step.text)?.check_shells();
    // A knife edge: both faces end on one rim, without a wall.
    let sag = 20.0 - (400.0_f64 - 25.0).sqrt();
    let sphere = |radius: f64, z: f64| -> Result<Surface, AnyError> {
        let frame = Frame::translation(Vec3::z() * z)?;
        Ok(surface(
            Conic::from_radius(radius, 0.0)?,
            Aperture::circular(5.0),
            frame,
        ))
    };
    let step = Step::new(
        &model("knife", vec![sphere(20.0, 0.0)?, sphere(-20.0, 2.0 * sag)?])?,
        None,
    )?;
    keep("rim-knife", &step.text)?;
    let read = Read::new(&step.text)?;
    read.check_shells();
    assert_eq!(read.count("ADVANCED_FACE"), 2);
    Ok(())
}

/// The primary mirror of a telescope is its stop too, and metres across.
#[test]
fn a_large_mirror_that_is_the_stop_is_there() -> TestResult {
    let system = SystemBuilder::new()
        .row(
            Row::new(-12_000.0, -4_500.0)
                .conic(-1.07)
                .semi_diameter(1750.0)
                .mirror()
                .stop(),
        )
        .row(Row::new(-4_200.0, 6_000.0).conic(-3.2).semi_diameter(500.0).mirror())
        .build(&taffeta::materials::presets())?;
    let model = Model::from_system("telescope", &system)?;
    let step = Step::new(&model, None)?;
    keep("telescope", &step.text)?;
    assert_eq!(step.parts, ["Surface 1", "Surface 2"]);
    assert_eq!(step.skipped.len(), 1);
    assert_eq!(Read::new(&step.text)?.count("SURFACE_OF_REVOLUTION"), 2);
    Ok(())
}

#[test]
fn what_cannot_be_written_is_named() -> TestResult {
    let frame = Frame::identity();
    // The tip of a cone off the centre of the aperture is no smooth surface.
    let axicon = Surface::new(
        Arc::new(Axicon::from_base_angle_deg(20.0)?),
        Arc::new(Reflective { branching: false }),
    )
    .with_aperture(Aperture::circular(3.0).decentered(1.1, 0.7))
    .with_frame(frame);
    let refused = Step::new(&model("cone", vec![axicon.clone()])?, None);
    assert!(matches!(&refused, Err(Error::Invalid(why)) if why.contains("cone: a smooth surface")));
    // Beside a part that can be written, it is a note.
    let mut both = Model::from_system("Doublet", &doublet()?)?;
    both.items.extend(model("cone", vec![axicon])?.items);
    let step = Step::new(&both, None)?;
    assert_eq!(step.parts, ["Lens 1", "Lens 2"]);
    assert!(
        step.skipped
            .iter()
            .any(|(name, why)| name == "cone" && why.contains("not found"))
    );
    Read::new(&step.text)?.check_shells();

    let refused = Step::new(&both, Some("Lens 9"));
    assert!(matches!(refused, Err(Error::Invalid(_))));
    Ok(())
}

#[test]
fn names_stay_apart_and_keep_their_letters() -> TestResult {
    let mut twins = Model::from_system("Größe 'A'", &doublet()?)?;
    for item in &mut twins.items {
        item.element.name = "Linse α".into();
    }
    let text = Step::new(&twins, None)?.text;
    assert!(text.contains("PRODUCT('Linse \\X2\\03B1\\X0\\','Linse \\X2\\03B1\\X0\\'"));
    assert!(text.contains("PRODUCT('Linse \\X2\\03B1\\X0\\ (2)'"));
    assert!(text.contains("PRODUCT('Gr\\X2\\00F6\\X0\\\\X2\\00DF\\X0\\e ''A'''"));
    Read::new(&text)?;
    Ok(())
}
