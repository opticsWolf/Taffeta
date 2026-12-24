//! STL files read back from their bytes.

mod common;

use std::collections::HashMap;
use std::f64::consts::PI;

use common::{AnyError, TestResult, assembly, doublet, gallery, singlet, waveguide_model};
use taffeta_core::Vec3;
use taffeta_export::stl::Stl;
use taffeta_export::{Error, Model};
use taffeta_seq::builder::{Row, SystemBuilder};

/// A triangle of the file: its normal and its corners.
type Facet = (Vec3, [Vec3; 3]);

fn read(bytes: &[u8]) -> Result<Vec<Facet>, AnyError> {
    assert!(!bytes.starts_with(b"solid"));
    let count = u32::from_le_bytes(bytes[80..84].try_into()?) as usize;
    assert_eq!(bytes.len(), 84 + 50 * count);
    let facets = bytes[84..].as_chunks::<50>().0.iter().map(|facet| {
        let number = |i: usize| {
            let at = 4 * i;
            f64::from(f32::from_le_bytes([
                facet[at],
                facet[at + 1],
                facet[at + 2],
                facet[at + 3],
            ]))
        };
        let point = |i: usize| Vec3::new(number(3 * i), number(3 * i + 1), number(3 * i + 2));
        (point(0), [point(1), point(2), point(3)])
    });
    Ok(facets.collect())
}

/// Checks that every edge is shared by two triangles in opposite directions and
/// that the normals follow the winding. Returns the enclosed volume in mm³.
fn volume(facets: &[Facet]) -> f64 {
    let mut edges = HashMap::<[[u64; 3]; 2], i32>::new();
    let key = |p: Vec3| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()];
    let mut volume = 0.0;
    for (normal, [a, b, c]) in facets {
        for (from, to) in [(a, b), (b, c), (c, a)] {
            assert!(
                edges.insert([key(*from), key(*to)], 1).is_none(),
                "an edge runs twice one way"
            );
        }
        let cross = (b - a).cross(&(c - a));
        assert!(cross.norm() == 0.0 || (normal - cross.normalize()).norm() < 1e-6);
        volume += a.dot(&b.cross(c)) / 6.0;
    }
    for [from, to] in edges.keys() {
        assert!(edges.contains_key(&[*to, *from]), "an open edge");
    }
    volume
}

/// The volume of a lens with spherical faces of one semi-diameter.
fn exact(r1: f64, r2: f64, thickness: f64, h: f64) -> f64 {
    let sag = |r: f64| r.signum() * (r.abs() - (r * r - h * h).sqrt());
    let cap = |s: f64| PI * s * (3.0 * h * h + s * s) / 6.0;
    PI * h * h * (thickness - sag(r1) + sag(r2)) + cap(sag(r1)) - cap(sag(r2))
}

#[test]
fn a_spherical_lens_has_its_analytic_volume() -> TestResult {
    let system = singlet()?;
    let rows = system.resolve()?;
    let radius = |i: usize| -> Result<f64, AnyError> {
        let conic = rows.surfaces()[i].surface.geometry.base_conic();
        Ok(conic.ok_or("no conic")?.radius())
    };
    let wanted = exact(radius(0)?, radius(1)?, 5.0, 10.0);
    let model = Model::from_system("Singlet", &system)?;
    let mut before = f64::INFINITY;
    for tolerance in [0.02, 0.005, 0.001] {
        let stl = Stl::new(&model.within(tolerance)?, None)?;
        assert_eq!(stl.solids, ["Lens 1"]);
        assert_eq!(stl.skipped.len(), 1);
        let facets = read(&stl.bytes)?;
        let error = volume(&facets) / wanted - 1.0;
        println!(
            "tolerance {tolerance} mm: {} triangles, {wanted:.4} mm3, relative error {error:.2e}",
            facets.len()
        );
        // The mesh is off by less than the tolerance over the whole skin, which
        // is some 850 mm² around 1260 mm³.
        assert!(error.abs() < 0.8 * tolerance);
        assert!(error.abs() < before);
        before = error.abs();
    }
    Ok(())
}

/// Every solid of the test systems is a closed shell wound outwards, and the
/// surfaces that belong to none are named.
#[test]
fn solids_are_closed_and_surfaces_are_named() -> TestResult {
    let mut models = gallery()?;
    let build = assembly("example-doublet.assembly.json")?;
    models.push(("assembly", Model::from_assembly("Assembly", &build)?));
    for (name, model) in models {
        let model = model.within(0.01)?;
        let stl = Stl::new(&model, None)?;
        assert_eq!(stl.solids.len() + stl.skipped.len(), model.items.len(), "{name}");
        println!("{name}: {:?}, without {:?}", stl.solids, stl.skipped);
        for solid in &stl.solids {
            let one = Stl::new(&model, Some(solid))?;
            assert_eq!(one.solids, std::slice::from_ref(solid));
            assert!(volume(&read(&one.bytes)?) > 0.0, "{name} {solid}");
        }
    }
    Ok(())
}

#[test]
fn a_plate_has_the_volume_of_its_box() -> TestResult {
    let stl = Stl::new(&waveguide_model()?, None)?;
    assert_eq!(stl.solids, ["array"]);
    // Half widths of 14 and 5 mm, 1.5 mm thick.
    let error = volume(&read(&stl.bytes)?) / (28.0 * 10.0 * 1.5) - 1.0;
    assert!(error.abs() < 1e-6, "{error}");
    Ok(())
}

#[test]
fn what_is_no_solid_is_refused() -> TestResult {
    let model = Model::from_system("Doublet", &doublet()?)?;
    let message = |result: Result<Stl, Error>| result.err().map(|e| e.to_string()).unwrap_or_default();
    assert!(message(Stl::new(&model, Some("Lens 9"))).contains("Lens 9"));
    let mut mirrors = model.clone();
    mirrors.items.retain(|item| !item.element.is_solid());
    assert!(message(Stl::new(&mirrors, None)).contains("no solid"));
    // 1 mm thick in the middle and 2.7 mm of sag at the edge.
    let crossing = SystemBuilder::new()
        .row(Row::new(20.0, 1.0).glass("N-BK7").semi_diameter(7.0).stop())
        .row(Row::new(-20.0, 30.0).semi_diameter(7.0))
        .build(&taffeta::materials::presets())?;
    let crossing = Model::from_system("Crossing", &crossing)?;
    let refused = message(Stl::new(&crossing, None));
    assert!(refused.contains("Lens 1") && refused.contains("cross"), "{refused}");
    // A steep front face with the larger rim ends behind the rim of the back
    // face, and the lens is sound.
    let meniscus = SystemBuilder::new()
        .row(Row::new(12.0, 3.0).glass("N-BK7").semi_diameter(10.0).stop())
        .row(Row::new(25.0, 30.0).semi_diameter(6.0))
        .build(&taffeta::materials::presets())?;
    let stl = Stl::new(&Model::from_system("Meniscus", &meniscus)?.within(0.01)?, None)?;
    // A spherical cap, less the cap and the cone frustum behind it.
    let cap = |r: f64, h: f64| {
        let s = r - (r * r - h * h).sqrt();
        (s, PI * s * (3.0 * h * h + s * s) / 6.0)
    };
    let ((s1, front), (s2, back)) = (cap(12.0, 10.0), cap(25.0, 6.0));
    let frustum = (s1 - 3.0 - s2) * PI * (100.0 + 60.0 + 36.0) / 3.0;
    let wanted = front - frustum - back;
    assert!(s1 > 3.0 + s2);
    let error = volume(&read(&stl.bytes)?) / wanted - 1.0;
    assert!(error.abs() < 0.01, "{error}");
    Ok(())
}

/// The achromat states its cement as a medium of 5 µm between two glasses.
#[test]
fn cement_is_named_and_is_no_solid() -> TestResult {
    let folder = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../taffeta-io/tests/data");
    let text = std::fs::read_to_string(folder.join("example-achromat.component.json"))?;
    let document: taffeta::io::document::ComponentDocument = serde_json::from_str(&text)?;
    let catalogue = taffeta::materials::presets();
    let build = taffeta::component_rows(&document, &catalogue)?;
    let system = build.builder().build(&build.catalogue(&catalogue))?;
    let model = Model::from_system("achromat", &system)?;
    let names: Vec<_> = model.items.iter().map(|item| item.element.name.as_str()).collect();
    assert_eq!(names[..3], ["Lens 1", "Cement", "Lens 2"]);
    let stl = Stl::new(&model, None)?;
    assert_eq!(stl.solids, ["Lens 1", "Lens 2"]);
    let reason = "a layer of cement between two lenses";
    assert!(stl.skipped.iter().any(|(name, why)| name == "Cement" && why == reason));
    assert!(Stl::new(&model, Some("Cement")).is_err());
    volume(&read(&stl.bytes)?);
    Ok(())
}

/// Between two glasses only a thin layer is cement, and a thin lens in air is
/// a lens.
#[test]
fn a_thick_middle_glass_and_a_thin_lens_are_solids() -> TestResult {
    let catalogue = taffeta::materials::presets();
    for (middle, solids) in [(0.05, 2), (0.1, 2), (0.2, 3)] {
        let system = SystemBuilder::new()
            .row(Row::new(60.0, 5.0).glass("N-BK7").semi_diameter(8.0).stop())
            .row(Row::new(-50.0, middle).glass("N-SF5").semi_diameter(8.0))
            .row(Row::new(-50.0, 3.0).glass("N-BK7").semi_diameter(8.0))
            .row(Row::new(-90.0, 0.0).semi_diameter(8.0))
            .build(&catalogue)?;
        let stl = Stl::new(&Model::from_system("triplet", &system)?, None)?;
        assert_eq!(stl.solids.len(), solids, "{middle} mm");
    }
    let system = SystemBuilder::new()
        .row(Row::new(0.0, 0.05).glass("N-BK7").semi_diameter(8.0).stop())
        .row(Row::new(0.0, 0.0).semi_diameter(8.0))
        .build(&catalogue)?;
    assert_eq!(
        Stl::new(&Model::from_system("sheet", &system)?, None)?.solids,
        ["Lens 1"]
    );
    Ok(())
}
