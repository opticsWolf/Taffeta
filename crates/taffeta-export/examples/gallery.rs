//! Writes the test systems into a folder, for a look and for other tools:
//!
//! ```text
//! cargo run -p taffeta-export --features png,pdf --example gallery -- target/gallery
//! ```

#[path = "../tests/common/mod.rs"]
mod common;

use taffeta_export::layout::{Layout, LayoutOptions, Plane};
use taffeta_export::step::Step;
use taffeta_export::stl::Stl;
use taffeta_export::{dxf, render, svg};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let folder = std::env::args().nth(1).ok_or("name a folder to write to")?;
    let folder = std::path::Path::new(&folder);
    std::fs::create_dir_all(folder)?;
    let mut models = common::gallery()?;
    let build = common::assembly("example-doublet.assembly.json")?;
    models.push(("assembly", taffeta_export::Model::from_assembly("Assembly", &build)?));
    for (file, model) in models {
        let gltf = taffeta_export::gltf::Gltf::new(&model.within(0.01)?)?;
        std::fs::write(folder.join(file).with_extension("glb"), gltf.glb()?)?;
        std::fs::write(
            folder.join(file).with_extension("gltf"),
            gltf.json(&format!("{file}.bin")),
        )?;
        std::fs::write(folder.join(file).with_extension("bin"), &gltf.bin)?;
        std::fs::write(
            folder.join(file).with_extension("stl"),
            Stl::new(&model.within(0.01)?, None)?.bytes,
        )?;
        std::fs::write(folder.join(file).with_extension("step"), Step::new(&model, None)?.text)?;
        let mut options = LayoutOptions::default();
        if file == "waveguide" {
            options.plane = Plane::xz();
        }
        let layout = Layout::new(&model, &options)?;
        std::fs::write(folder.join(file).with_extension("svg"), svg::to_svg(&layout))?;
        std::fs::write(folder.join(file).with_extension("dxf"), dxf::to_dxf(&layout, 1e-3))?;
        if cfg!(feature = "png") {
            std::fs::write(folder.join(file).with_extension("png"), render::to_png(&layout, 1600)?)?;
        }
        if cfg!(feature = "pdf") {
            std::fs::write(folder.join(file).with_extension("pdf"), render::to_pdf(&layout)?)?;
        }
        println!("{file}: {} elements, notes {:?}", model.items.len(), layout.notes);
    }
    Ok(())
}
