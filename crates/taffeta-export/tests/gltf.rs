//! Reads the written files back through the `gltf` crate.

mod common;

use common::{AnyError, TestResult};
use gltf::mesh::Mode;
use nalgebra::{Isometry3, Quaternion, Translation3, UnitQuaternion};
use taffeta::io::document::AssemblyDocument;
use taffeta_core::material::lines;
use taffeta_core::{Frame, Vec3};
use taffeta_export::Model;
use taffeta_export::gltf::Gltf;

fn read(model: &Model) -> Result<gltf::Gltf, AnyError> {
    Ok(gltf::Gltf::from_slice(&Gltf::new(model)?.glb()?)?)
}

fn transform(node: &gltf::Node<'_>) -> Isometry3<f64> {
    let (t, [x, y, z, w], scale) = node.transform().decomposed();
    assert_eq!(scale, [1.0; 3]);
    let [x, y, z, w] = [x, y, z, w].map(f64::from);
    Isometry3::from_parts(
        Translation3::from(Vec3::from(t.map(f64::from)) * 1000.0),
        UnitQuaternion::from_quaternion(Quaternion::new(w, x, y, z)),
    )
}

/// The largest difference of a node transform from a frame: mm at the origin,
/// and in the rotation matrix.
fn difference(transform: &Isometry3<f64>, frame: &Frame) -> (f64, f64) {
    let turn = transform.rotation.to_rotation_matrix().into_inner() - frame.rotation_matrix();
    ((transform.translation.vector - frame.origin()).norm(), turn.abs().max())
}

fn walk<'a>(node: gltf::Node<'a>, parent: Isometry3<f64>, out: &mut Vec<(gltf::Node<'a>, Isometry3<f64>)>) {
    let here = parent * transform(&node);
    for child in node.children() {
        walk(child, here, out);
    }
    out.push((node, here));
}

fn nodes(file: &gltf::Gltf) -> Result<Vec<(gltf::Node<'_>, Isometry3<f64>)>, AnyError> {
    let mut out = Vec::new();
    for node in file.default_scene().ok_or("no scene")?.nodes() {
        walk(node, Isometry3::identity(), &mut out);
    }
    Ok(out)
}

fn positions(primitive: &gltf::Primitive<'_>, blob: &[u8]) -> Result<Vec<Vec3>, AnyError> {
    let reader = primitive.reader(|_| Some(blob));
    let points = reader.read_positions().ok_or("no positions")?;
    Ok(points.map(|p| Vec3::from(p.map(f64::from)) * 1000.0).collect())
}

#[test]
fn elements_come_back_with_their_vertices_index_and_frame() -> TestResult {
    for (name, model) in common::gallery()? {
        let model = model.within(0.05)?;
        let file = read(&model)?;
        let blob = file.blob.as_deref().ok_or("no buffer")?;
        let nodes = nodes(&file)?;
        for item in &model.items {
            let element = &item.element;
            let (node, world) = nodes
                .iter()
                .find(|(node, _)| node.name() == Some(&element.name))
                .ok_or("missing node")?;
            let (shift, turn) = difference(world, &element.surfaces[0].surface.frame);
            assert!(shift < 1e-5 && turn < 1e-6, "{name}: {shift} mm, {turn}");
            let mesh = node.mesh().ok_or("no mesh")?;
            let primitive = mesh.primitives().next().ok_or("no primitive")?;
            assert_eq!(primitive.mode(), Mode::Triangles);

            // Every sample is there, then three vertices for each wall triangle.
            let points = positions(&primitive, blob)?;
            let wall = element.mesh.triangles.len() - element.mesh.wall_start.unwrap_or(element.mesh.triangles.len());
            assert_eq!(points.len(), element.mesh.vertices.len() + 3 * wall);
            let reader = primitive.reader(|_| Some(blob));
            let indices = reader.read_indices().ok_or("no indices")?.into_u32();
            assert_eq!(indices.count(), 3 * element.mesh.triangles.len());
            for (point, vertex) in points.iter().zip(&element.mesh.vertices) {
                let placed = world.transform_point(&(*point).into()).coords;
                assert!((placed - vertex.position).norm() < 2e-5, "{name}: vertex moved");
            }

            let material = primitive.material();
            assert_eq!(material.transmission().is_some(), element.is_solid());
            if element.is_solid() {
                let index = element.surfaces[0].material.n(lines::D);
                let ior = material.ior().ok_or("no index")?;
                assert_eq!(ior, index as f32);
                println!("{name}: {} n_d {ior}", element.name);
            }
        }
    }
    Ok(())
}

#[test]
fn normals_point_out_of_the_solids_and_agree_with_the_winding() -> TestResult {
    let model = Model::from_system("Doublet", &common::doublet()?)?.within(0.05)?;
    let file = read(&model)?;
    let blob = file.blob.as_deref().ok_or("no buffer")?;
    for primitive in file.meshes().flat_map(|mesh| mesh.primitives()) {
        let points = positions(&primitive, blob)?;
        let reader = primitive.reader(|_| Some(blob));
        let normals: Vec<_> = reader.read_normals().ok_or("no normals")?.collect();
        let indices: Vec<_> = reader.read_indices().ok_or("no indices")?.into_u32().collect();
        for t in indices.as_chunks::<3>().0 {
            let [a, b, c] = t.map(|i| points[i as usize]);
            let face = (b - a).cross(&(c - a)).normalize();
            for &i in t {
                let normal = Vec3::from(normals[i as usize].map(f64::from));
                assert!((normal.norm() - 1.0).abs() < 1e-6);
                assert!(normal.dot(&face) > 0.8, "normal {normal:?} on a face towards {face:?}");
            }
        }
    }
    Ok(())
}

#[test]
fn rays_come_back_as_coloured_lines() -> TestResult {
    let (_, model) = common::gallery()?.swap_remove(2);
    let file = read(&model)?;
    let blob = file.blob.as_deref().ok_or("no buffer")?;
    let lines: Vec<_> = file
        .meshes()
        .filter(|mesh| mesh.primitives().all(|p| p.mode() == Mode::Lines))
        .collect();
    // Three fields at three wavelengths.
    assert_eq!(lines.len(), 9);
    let mut colors = std::collections::BTreeSet::new();
    for (mesh, group) in lines.iter().zip(&model.rays.groups) {
        let primitive = mesh.primitives().next().ok_or("no primitive")?;
        let points = positions(&primitive, blob)?;
        let expected: Vec<Vec3> = group
            .paths
            .iter()
            .flat_map(|path| path.points.windows(2))
            .filter(|pair| pair[0] != pair[1])
            .flat_map(|pair| [pair[0], pair[1]])
            .collect();
        assert_eq!(points.len(), expected.len());
        for (point, expected) in points.iter().zip(&expected) {
            assert!((point - expected).norm() < 1e-5);
        }
        let reader = primitive.reader(|_| Some(blob));
        let read: Vec<_> = reader.read_colors(0).ok_or("no colours")?.into_rgb_f32().collect();
        assert_eq!(read.len(), points.len());
        colors.insert(read[0].map(f32::to_bits));
        assert!(primitive.material().unlit());
    }
    assert_eq!(colors.len(), 3, "one colour for each wavelength");
    Ok(())
}

/// The nodes of an assembly carry the placements of its document.
fn check_assembly(name: &str, build: &taffeta::AssemblyBuild) -> TestResult {
    let model = Model::from_assembly(name, build)?;
    let file = read(&model)?;
    let nodes = nodes(&file)?;
    assert_eq!(model.parts.len(), build.placements.len());
    for (id, spec) in &build.placements {
        let part = nodes
            .iter()
            .map(|(node, _)| node)
            .find(|node| node.name() == Some(id) && node.children().next().is_some())
            .ok_or("missing part")?;
        let [x, y, z] = spec.tilt_deg;
        let frame = Frame::from_tilts_deg(spec.decenter_mm.into(), x, y, z)?;
        let (shift, turn) = difference(&transform(part), &frame);
        println!("{name}: {id} off by {shift:.1e} mm and {turn:.1e}");
        assert!(shift < 1e-5 && turn < 1e-6, "{name}: {id}");
    }
    // The elements land where the light meets them.
    let system = build.system.resolve()?;
    for item in &model.items {
        let (_, world) = nodes
            .iter()
            .find(|(node, _)| node.mesh().is_some() && node.name() == Some(&item.element.name))
            .ok_or("missing element")?;
        let row = &system.surfaces()[item.element.surfaces[0].source_index];
        let (shift, turn) = difference(world, row.frame());
        assert!(shift < 2e-5 && turn < 1e-6, "{name}: {}", item.element.name);
    }
    Ok(())
}

#[test]
fn an_assembly_becomes_a_tree_of_its_placements() -> TestResult {
    check_assembly("doublet", &common::assembly("example-doublet.assembly.json")?)?;
    check_assembly("airspace", &common::assembly("example-airspace.assembly.json")?)?;

    let folder = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../taffeta-io/tests/data");
    let text = std::fs::read_to_string(folder.join("example-airspace.assembly.json"))?;
    for (name, first, second) in [
        // A plain stack that does not start at the origin.
        ("shifted", [0.0, 0.0, 12.0, 0.0, 0.0], [0.0, 0.0, 27.0, 0.0, 0.0]),
        // A decentred and tilted part, placed in space.
        ("tilted", [0.0, 0.0, 12.0, 0.0, 0.0], [0.5, -1.0, 27.0, 3.0, -2.0]),
    ] {
        let mut document: AssemblyDocument = serde_json::from_str(&text)?;
        for (instance, [x, y, z, a, b]) in document.instances.iter_mut().zip([first, second]) {
            instance.relations.clear();
            instance.frame = Some(serde_json::from_value(
                serde_json::json!({ "decenter_mm": [x, y, z], "tilt_deg": [a, b, 0.0] }),
            )?);
        }
        check_assembly(name, &common::build(&document, folder.clone())?)?;
    }
    Ok(())
}

#[test]
fn cement_is_a_joint_and_not_a_part() -> TestResult {
    let model = Model::from_assembly("doublet", &common::assembly("example-doublet.assembly.json")?)?;
    let names: Vec<_> = model
        .items
        .iter()
        .map(|item| (item.element.name.as_str(), item.joint, item.part.is_some()))
        .collect();
    assert_eq!(names[..2], [("L1", false, true), ("Joint L1-L2", true, false)]);
    Ok(())
}

#[test]
fn text_and_buffer_files_match_the_binary_one_and_repeat() -> TestResult {
    let (_, model) = common::gallery()?.swap_remove(1);
    let one = Gltf::new(&model)?;
    let two = Gltf::new(&model.clone())?;
    assert_eq!(one.glb()?, two.glb()?);
    let text = one.json("a lens.bin");
    assert!(text.contains("a%20lens.bin"));
    let parsed: serde_json::Value = serde_json::from_str(&text)?;
    assert_eq!(parsed["buffers"][0]["byteLength"], one.bin.len());
    Ok(())
}
