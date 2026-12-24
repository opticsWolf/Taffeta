//! Writes the test systems into a folder, for a look and for other tools:
//!
//! ```text
//! cargo run -p taffeta-export --example gallery -- target/gallery
//! ```

#[path = "../tests/common/mod.rs"]
mod common;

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
        println!("{file}: {} elements", model.items.len());
    }
    Ok(())
}
