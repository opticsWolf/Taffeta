//! The 2-D section, read back from SVG and DXF.

mod common;

use std::sync::Arc;

use common::{AnyError, TestResult, cooke, doublet, folded, gallery, singlet};
use taffeta_core::geometry::{Asphere, Axicon, Biconic, ForbesQbfs, SagDelta, Toroidal, Zernike};
use taffeta_core::interaction::Refractive;
use taffeta_core::{Aperture, Conic, Frame, Geometry, Surface, Vec2, Vec3};
use taffeta_export::curve::Curve;
use taffeta_export::layout::{Kind, Layout, LayoutOptions, Plane};
use taffeta_export::scene::{Role, ViewSurface};
use taffeta_export::{Error, Model, dxf, render, svg};
use taffeta_seq::SequentialSystem;

/// Half of the last written digit, with room for the rounding of the addition.
const DIGIT: f64 = 5.1e-10;

fn options(plane: Plane) -> LayoutOptions {
    LayoutOptions {
        plane,
        ..LayoutOptions::default()
    }
}

/// The radii in mm of a system's curved surfaces, in order.
fn radii(system: &SequentialSystem) -> Result<Vec<f64>, AnyError> {
    let rows = system.resolve()?;
    Ok(rows
        .surfaces()
        .iter()
        .filter_map(|row| row.surface.geometry.base_conic())
        .map(|conic| conic.radius().abs())
        .filter(|radius| radius.is_finite())
        .collect())
}

/// An arc as a reader of the file gets it.
#[derive(Debug, Clone, Copy)]
struct Arc2 {
    center: Vec2,
    radius: f64,
    ends: [Vec2; 2],
}

/// The arcs of the paths in an SVG file, with the second axis up again. The
/// centre follows from the end points, the radius and the flags, as in SVG 1.1
/// appendix F.6.5.
fn svg_arcs(text: &str) -> Result<Vec<Arc2>, AnyError> {
    let mut arcs = Vec::new();
    for path in text.split(" d=\"").skip(1) {
        let path = path.split('"').next().unwrap_or("");
        let mut at = Vec2::zeros();
        let spaced = path
            .replace(['M', 'L'], " P ")
            .replace('A', " A ")
            .replace('Q', " Q ")
            .replace('Z', "");
        let mut words = spaced.split_whitespace().peekable();
        let mut kind = "P";
        while let Some(&word) = words.peek() {
            if matches!(word, "P" | "A" | "Q") {
                kind = word;
                words.next();
            }
            let mut take = || -> Result<f64, AnyError> { Ok(words.next().ok_or("a number is missing")?.parse()?) };
            if kind == "A" {
                let (rx, ry, _, large, sweep) = (take()?, take()?, take()?, take()?, take()?);
                let to = Vec2::new(take()?, -take()?);
                assert_eq!(large, 0.0);
                if rx == ry {
                    let half = (to - at) * 0.5;
                    let height = (rx * rx - half.norm_squared()).max(0.0).sqrt();
                    // Sweep 0 is counter-clockwise once the axis points up.
                    let side = if sweep == 0.0 { 1.0 } else { -1.0 };
                    let left = Vec2::new(-half.y, half.x).normalize();
                    arcs.push(Arc2 {
                        center: (at + to) * 0.5 + left * (height * side),
                        radius: rx,
                        ends: [at, to],
                    });
                }
                at = to;
            } else {
                if kind == "Q" {
                    take()?;
                    take()?;
                }
                at = Vec2::new(take()?, -take()?);
            }
        }
    }
    Ok(arcs)
}

/// A DXF entity: its name and its tags by group code.
type Entity = (String, Vec<(u16, String)>);

/// The entities of a DXF file.
fn dxf_entities(text: &str) -> Result<Vec<Entity>, AnyError> {
    let lines: Vec<&str> = text.split("\r\n").collect();
    let mut entities: Vec<Entity> = Vec::new();
    let mut inside = false;
    for [code, value] in lines.as_chunks::<2>().0 {
        let (code, value) = (code.trim().parse::<u16>()?, *value);
        if (code, value) == (2, "ENTITIES") {
            inside = true;
        } else if inside && code == 0 {
            entities.push((value.to_owned(), Vec::new()));
        } else if let (true, Some((_, tags))) = (inside, entities.last_mut()) {
            tags.push((code, value.to_owned()));
        }
    }
    Ok(entities)
}

fn dxf_arcs(text: &str) -> Result<Vec<Arc2>, AnyError> {
    let mut arcs = Vec::new();
    for (_, tags) in dxf_entities(text)?.iter().filter(|(name, _)| name == "ARC") {
        let number = |code: u16| -> Result<f64, AnyError> {
            let tag = tags.iter().find(|(c, _)| *c == code).ok_or("a tag is missing")?;
            Ok(tag.1.parse()?)
        };
        let center = Vec2::new(number(10)?, number(20)?);
        let radius = number(40)?;
        let (from, to) = (number(50)?.to_radians(), number(51)?.to_radians());
        // Counter-clockwise, and never more than half a turn.
        assert!((to - from).rem_euclid(std::f64::consts::TAU) < std::f64::consts::PI + 1e-9);
        arcs.push(Arc2 {
            center,
            radius,
            ends: [from, to].map(|a| center + Vec2::new(a.cos(), a.sin()) * radius),
        });
    }
    Ok(arcs)
}

/// Every sphere of the prescription is an arc with its radius and its centre of
/// curvature, in both formats, straight, folded and mirrored.
#[test]
fn arcs_have_the_radii_and_centres_of_the_prescription() -> TestResult {
    let down = Plane::new(Vec3::zeros(), Vec3::z(), -Vec3::y())?;
    let back = Plane::new(Vec3::new(0.0, 1.5, -4.0), -Vec3::z(), Vec3::y())?;
    for (name, system) in [
        ("singlet", singlet()?),
        ("doublet", doublet()?),
        ("cooke", cooke()?),
        ("folded", folded()?),
    ] {
        let wanted = radii(&system)?;
        let rows = system.resolve()?;
        let model = Model::from_system(name, &system)?;
        for plane in [Plane::yz(), down, back] {
            let layout = Layout::new(&model, &options(plane))?;
            let mut ends = Vec::new();
            for shape in &layout.shapes {
                let mut from = shape.start;
                for piece in &shape.pieces {
                    let to = piece.curve.to(from);
                    if matches!(piece.curve, Curve::Arc { .. }) {
                        ends.extend([from, to]);
                    }
                    from = to;
                }
            }
            for (format, arcs) in [
                ("SVG", svg_arcs(&svg::to_svg(&layout))?),
                ("DXF", dxf_arcs(&dxf::to_dxf(&layout, 1e-3))?),
            ] {
                let mut worst = [0.0_f64; 2];
                let mut found = vec![false; wanted.len()];
                for arc in &arcs {
                    let off = wanted.iter().map(|r| (r - arc.radius).abs());
                    worst[0] = worst[0].max(off.fold(f64::INFINITY, f64::min));
                    for (found, r) in found.iter_mut().zip(&wanted) {
                        *found |= (r - arc.radius).abs() <= DIGIT;
                    }
                    for end in arc.ends {
                        assert!(ends.iter().any(|p| (p - end).norm() < 2e-9), "{name} {format}: {end}");
                    }
                    let center = rows
                        .surfaces()
                        .iter()
                        .filter_map(|row| Some((row, row.surface.geometry.base_conic()?.radius())))
                        .filter(|(_, r)| r.is_finite())
                        .map(|(row, r)| plane.project(row.surface.frame.to_global_point(Vec3::z() * r)))
                        .map(|c| (c - arc.center).norm())
                        .fold(f64::INFINITY, f64::min);
                    worst[1] = worst[1].max(center);
                }
                println!(
                    "{name} {format}: {} arcs, radius off by {:.1e} mm, centre by {:.1e} mm",
                    arcs.len(),
                    worst[0],
                    worst[1]
                );
                assert!(found.iter().all(|&f| f), "{name} {format}");
                assert!(worst[0] <= DIGIT, "{name} {format}");
                // The centre of an SVG arc is worked out from its rounded end
                // points, which a flat arc multiplies by radius / semi-diameter.
                assert!(worst[1] <= 1e-7, "{name} {format}: {}", worst[1]);
            }
        }
    }
    Ok(())
}

/// One surface as a model of its own.
fn alone(surface: Surface, role: Role) -> Result<Model, AnyError> {
    let mut model = Model::from_system("One surface", &singlet()?)?;
    model.items.truncate(1);
    model.axis.clear();
    let element = &mut model.items[0].element;
    element.name = "Face".into();
    element.role = role;
    element.mesh = taffeta_export::mesh::tessellate(&surface)?;
    let first = element.surfaces[0].clone();
    element.surfaces = vec![ViewSurface { surface, ..first }];
    Ok(model)
}

fn face(geometry: Arc<dyn Geometry>, aperture: Aperture, frame: Frame) -> Surface {
    Surface::new(geometry, Arc::new(Refractive { branching: false }))
        .with_aperture(aperture)
        .with_frame(frame)
}

/// Curves of every kind lie on their surface: exact ones to rounding, sampled
/// ones within the tolerance.
#[test]
fn every_curve_lies_on_its_surface() -> TestResult {
    let zernike = Zernike::delta(5.0, vec![(6, 0.02), (10, 0.015)])?;
    let shapes: Vec<(&str, Arc<dyn Geometry>, bool)> = vec![
        ("plane", Arc::new(Conic::plane()), true),
        ("sphere", Arc::new(Conic::from_radius(-24.0, 0.0)?), true),
        ("hemisphere", Arc::new(Conic::from_radius(5.0, 0.0)?), true),
        ("ellipsoid", Arc::new(Conic::from_radius(9.0, -0.6)?), true),
        ("oblate", Arc::new(Conic::from_radius(-9.0, 1.2)?), true),
        ("paraboloid", Arc::new(Conic::from_radius(6.0, -1.0)?), true),
        ("hyperboloid", Arc::new(Conic::from_radius(-6.0, -3.0)?), true),
        ("biconic", Arc::new(Biconic::from_radii(20.0, -0.4, -35.0, 0.3)?), true),
        (
            "asphere",
            Arc::new(Asphere::from_radius(20.0, 0.0, vec![0.0, -2.5e-3, 6e-5])?),
            false,
        ),
        (
            "Forbes",
            Arc::new(ForbesQbfs::from_radius(18.0, 5.2, vec![0.05, -0.02, 0.01])?),
            false,
        ),
        ("toroid", Arc::new(Toroidal::from_radii(40.0, 12.0, -0.5)?), false),
        ("axicon", Arc::new(Axicon::from_base_angle_deg(20.0)?), false),
        (
            "Zernike departure",
            Arc::new(SagDelta::new(Arc::new(Conic::from_radius(24.0, 0.0)?), zernike)),
            false,
        ),
    ];
    for tolerance in [1e-2, 1e-4] {
        for (name, geometry, exact) in &shapes {
            for (at, tilt) in [([0.0, 0.0, 3.0], 0.0), ([0.0, 2.0, -1.0], 25.0), ([0.0; 3], 180.0)] {
                let frame = Frame::from_tilts_deg(at.into(), tilt, 0.0, 0.0)?;
                let surface = face(Arc::clone(geometry), Aperture::circular(5.0), frame);
                let model = alone(surface.clone(), Role::Interface)?;
                let settings = LayoutOptions {
                    curve_tolerance_mm: tolerance,
                    ..LayoutOptions::default()
                };
                let layout = Layout::new(&model, &settings)?;
                assert_eq!(layout.sampled_error_mm(), (!exact).then_some(tolerance), "{name}");
                assert!(layout.notes.is_empty(), "{name}: {:?}", layout.notes);
                // The distance to the surface, from the sag and its slope.
                let off = |p: Vec2| -> Result<f64, AnyError> {
                    let local = frame.to_local_point(layout.plane.lift(p));
                    let (x, y) = (local.x, local.y);
                    let sag = surface.geometry.sag(x, y).or_else(|| {
                        let inside = 1.0 - 1e-13;
                        surface.geometry.sag(x * inside, y * inside)
                    });
                    let z = sag.ok_or("outside")?;
                    let slope = surface.geometry.sag_gradient(x, y).map_or(0.0, |(a, b)| a.hypot(b));
                    Ok((z - local.z).abs() / 1.0_f64.hypot(slope))
                };
                let points = layout.shapes[0].flattened(1e-3);
                let mut worst = 0.0_f64;
                for pair in points.windows(2) {
                    let steps = if *exact { 1 } else { 16 };
                    for i in 0..steps {
                        worst = worst.max(off(pair[0] + (pair[1] - pair[0]) * (f64::from(i) / f64::from(steps)))?);
                    }
                }
                // At the rim of a hemisphere the sag changes by √ε for ε.
                let limit = match *name {
                    "hemisphere" => 1e-6,
                    _ if *exact => 1e-11,
                    _ => tolerance,
                };
                if tilt == 25.0 {
                    println!("{name} at {tolerance} mm: {worst:.1e} mm, {} points", points.len());
                }
                assert!(worst <= limit, "{name}: {worst:e}");
            }
        }
    }
    Ok(())
}

/// The SVG says how each conic is written: circles and ellipses as arcs, a
/// parabola as one curve on each side of the axis, a hyperbola as several.
#[test]
fn conics_have_their_own_commands() -> TestResult {
    for (k, command, count) in [(0.0, " A", 1), (-0.6, " A", 2), (-1.0, " Q", 2), (-3.0, " Q", 3)] {
        let surface = face(
            Arc::new(Conic::from_radius(9.0, k)?),
            Aperture::circular(5.0),
            Frame::identity(),
        );
        let text = svg::to_svg(&Layout::new(&alone(surface, Role::Mirror)?, &LayoutOptions::default())?);
        let path = text
            .split(" d=\"")
            .nth(1)
            .and_then(|p| p.split('"').next())
            .ok_or("no path")?;
        let found = path.matches(command).count();
        assert!(found == count || (k == -3.0 && found > 2), "k {k}: {path}");
        assert!(!path.contains(" L"), "{path}");
    }
    Ok(())
}

/// What the plane does not cut, or cuts in a way that a reader could take for
/// something else, is named in the notes and in both files.
#[test]
fn the_plane_marks_what_it_leaves_out() -> TestResult {
    let sphere: Arc<dyn Geometry> = Arc::new(Conic::from_radius(20.0, 0.0)?);
    let flat: Arc<dyn Geometry> = Arc::new(Conic::plane());
    let disc = Aperture::circular(5.0);
    // Beside the vertex: a smaller circle, and a note.
    let beside = Frame::from_tilts_deg([3.0, 0.0, 0.0].into(), 0.0, 0.0, 0.0)?;
    let layout = Layout::new(
        &alone(face(sphere.clone(), disc.clone(), beside), Role::Mirror)?,
        &LayoutOptions::default(),
    )?;
    let Curve::Arc { radius, .. } = layout.shapes[0].pieces[0].curve else {
        return Err("no arc".into());
    };
    assert!((radius - (400.0_f64 - 9.0).sqrt()).abs() < 1e-12);
    let half = layout.shapes[0].start.y.abs();
    assert!((half - 4.0).abs() < 1e-12, "{half}");
    assert!(
        layout.notes[0].starts_with("Cut beside the vertex"),
        "{:?}",
        layout.notes
    );

    // One face is cut and the other is not, for each reason.
    let turned = Frame::from_tilts_deg([0.0; 3].into(), 0.0, 10.0, 0.0)?;
    let far = Frame::translation(Vec3::x() * 6.0)?;
    let along = Frame::from_tilts_deg([0.0; 3].into(), 0.0, 90.0, 0.0)?;
    for (surface, start) in [
        (face(sphere, disc.clone(), turned), "Curved with an axis"),
        (face(flat.clone(), disc.clone(), far), "Not cut"),
        (face(flat.clone(), disc.clone(), along), "Parallel"),
    ] {
        let mut model = alone(face(flat.clone(), disc.clone(), Frame::identity()), Role::Mirror)?;
        let mut second = alone(surface, Role::Mirror)?.items.remove(0);
        second.element.name = "The <other> one".into();
        model.items.push(second);
        let layout = Layout::new(&model, &LayoutOptions::default())?;
        assert_eq!(layout.shapes.len(), 1);
        assert!(layout.notes[0].starts_with(start), "{:?}", layout.notes);
        assert!(svg::to_svg(&layout).contains("The &lt;other&gt; one"));
        assert!(dxf::to_dxf(&layout, 1e-3).contains("<other>"));
        // Alone, there is nothing to draw, which is an error.
        model.items.remove(0);
        let nothing = Layout::new(&model, &LayoutOptions::default());
        assert!(matches!(nothing, Err(Error::Invalid(_))));
    }
    // A flat mirror turned out of the plane is still cut in a line.
    let cut = alone(face(flat.clone(), disc, turned), Role::Mirror)?;
    let layout = Layout::new(&cut, &LayoutOptions::default())?;
    assert!(layout.notes.is_empty());
    assert!((layout.shapes[0].start.y.abs() - 5.0).abs() < 1e-14);
    // No aperture.
    let open = Surface::new(flat, Arc::new(Refractive { branching: false }));
    let layout = Layout::new(&alone(open, Role::Mirror)?, &LayoutOptions::default())?;
    assert!(layout.notes[0].starts_with("No aperture"));
    Ok(())
}

/// Rays that leave the plane are counted and not projected.
#[test]
fn rays_outside_the_plane_are_counted() -> TestResult {
    let (_, model) = gallery()?.remove(1);
    let in_plane = Layout::new(&model, &options(Plane::yz()))?;
    let count = |layout: &Layout| layout.shapes.iter().filter(|s| s.kind == Kind::Ray).count();
    assert_eq!(count(&in_plane), 27);
    assert!(in_plane.notes.is_empty());
    let across = Layout::new(&model, &options(Plane::xz()))?;
    // Only the ray along the axis lies in both planes, once for each colour.
    assert_eq!(count(&across), 3);
    assert_eq!(
        across.notes,
        ["24 of 27 rays leave the section plane and are not drawn."]
    );
    Ok(())
}

/// An annular lens is cut in two pieces, both closed.
#[test]
fn a_ring_gives_two_outlines() -> TestResult {
    let mut model = Model::from_system("Ring", &singlet()?)?;
    let solid = &mut model.items[0].element;
    for face in &mut solid.surfaces {
        face.surface.aperture = Some(Aperture::annular(3.0, 10.0));
    }
    let layout = Layout::new(&model, &LayoutOptions::default())?;
    let outlines: Vec<_> = layout.shapes.iter().filter(|s| s.closed).collect();
    assert_eq!(outlines.len(), 2);
    for outline in outlines {
        let points = outline.flattened(1e-3);
        assert_eq!(points.first(), points.last());
        let heights: Vec<f64> = points.iter().map(|p| p.y.abs()).collect();
        assert!(heights.iter().all(|&h| (3.0 - 1e-9..=10.0 + 1e-9).contains(&h)));
    }
    Ok(())
}

#[test]
fn hostile_names_stay_text() -> TestResult {
    let name = "</title><script>x</script> & \"q\" 'a'\n\u{1} Ø §";
    let mut model = Model::from_system(name, &doublet()?)?;
    model.items[0].element.name = format!("{name} \\U+0041 100%%c 50% \u{1f52d}\r\n  0\r\nEOF");
    let layout = Layout::new(&model, &LayoutOptions::default())?;
    let text = svg::to_svg(&layout);
    assert!(!text.contains("<script"));
    assert!(
        text.contains("&lt;/title&gt;&lt;script&gt;x&lt;/script&gt; &amp; &quot;q&quot; &apos;a&apos; \u{fffd} Ø §")
    );
    let text = dxf::to_dxf(&layout, 1e-3);
    assert!(text.is_ascii());
    // Every value stays on its line: the file ends once.
    let ends = text.split("\r\n").filter(|line| *line == "EOF").count();
    assert_eq!(ends, 1);
    assert_eq!(text.matches('\n').count(), text.matches("\r\n").count());
    assert!(text.contains("\\U+00D8 \\U+00A7"));
    assert!(text.contains("\\U+005CU+0041 100%%%%%%c 50% ?"));
    assert_eq!(dxf_entities(&text)?.last().map(|(name, _)| name.as_str()), Some("EOF"));
    Ok(())
}

/// The layers that the DXF promises, each with what belongs on it.
#[test]
fn dxf_layers_hold_their_entities() -> TestResult {
    let (_, model) = gallery()?.remove(2);
    let text = dxf::to_dxf(&Layout::new(&model, &LayoutOptions::default())?, 1e-3);
    let entities = dxf_entities(&text)?;
    let count = |layer: &str, name: &str| {
        let on = |tags: &[(u16, String)]| tags.iter().any(|(code, value)| *code == 8 && value == layer);
        entities.iter().filter(|(n, tags)| n == name && on(tags)).count()
    };
    assert_eq!(count("AXIS", "LINE"), 1);
    // Six faces, of which none is flat, two edges for each lens, and the image.
    assert_eq!(count("ELEMENTS", "ARC"), 6);
    assert_eq!(count("ELEMENTS", "LINE"), 7);
    assert_eq!(count("APERTURES", "LINE"), 2);
    assert_eq!(count("LABELS", "TEXT"), 5);
    assert!(count("RAYS", "POLYLINE") + count("RAYS", "LINE") == 81);
    Ok(())
}

/// The same system gives the same bytes, without a date.
#[test]
fn output_repeats() -> TestResult {
    let write = || -> Result<Vec<Vec<u8>>, AnyError> {
        let mut files = Vec::new();
        for (_, model) in gallery()? {
            let layout = Layout::new(&model, &options(Plane::xz()))?;
            files.push(svg::to_svg(&layout).into_bytes());
            files.push(dxf::to_dxf(&layout, 1e-3).into_bytes());
            if cfg!(feature = "png") {
                files.push(render::to_png(&layout, 400)?);
            }
            if cfg!(feature = "pdf") {
                files.push(render::to_pdf(&layout)?);
            }
        }
        Ok(files)
    };
    let files = write()?;
    assert!(files == write()?);
    for file in &files {
        assert!(!String::from_utf8_lossy(file).contains("Date"));
    }
    Ok(())
}

#[cfg(feature = "png")]
#[test]
fn a_png_has_the_asked_size_and_shows_the_glass() -> TestResult {
    let layout = Layout::new(&Model::from_system("Doublet", &doublet()?)?, &LayoutOptions::default())?;
    let png = render::to_png(&layout, 800)?;
    let picture = resvg::tiny_skia::Pixmap::decode_png(&png)?;
    assert_eq!(picture.width().max(picture.height()), 800);
    let glass = picture
        .pixels()
        .iter()
        .filter(|p| (p.red(), p.green(), p.blue()) == (0xdc, 0xeb, 0xf7))
        .count();
    assert!(glass > 1000, "{glass}");
    assert!(matches!(render::to_png(&layout, 3), Err(Error::Invalid(_))));
    Ok(())
}

#[cfg(not(any(feature = "png", feature = "pdf")))]
#[test]
fn a_missing_writer_says_how_to_get_it() -> TestResult {
    let layout = Layout::new(&Model::from_system("Doublet", &doublet()?)?, &LayoutOptions::default())?;
    for (result, feature) in [
        (render::to_png(&layout, 800), "`png` feature"),
        (render::to_pdf(&layout), "`pdf` feature"),
    ] {
        let message = result.err().ok_or("no error")?.to_string();
        assert!(message.contains(feature), "{message}");
    }
    Ok(())
}
