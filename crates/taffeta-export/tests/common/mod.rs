//! The systems that the tests and the gallery example export.

#![allow(dead_code)]

use std::path::PathBuf;
use std::sync::Arc;

use taffeta::io::document::{AssemblyDocument, ComponentDocument, ComponentRef};
use taffeta::lenses::{Achromat, AchromatSpec, Singlet, SingletSpec, fold_mirror};
use taffeta::materials::presets;
use taffeta::seq::builder::{Row, SystemBuilder};
use taffeta::waveguide::{
    Edge, EdgeWalls, FacetArrayBuilder, FacetRow, GuidedBeam, IncouplingPrism, Scene, SceneSurface, TraceConfig,
    out_coupling_facet,
};
use taffeta_core::coating::IdealCoating;
use taffeta_core::interaction::Absorbing;
use taffeta_core::material::{Constant, lines};
use taffeta_core::{Aperture, Coating, Conic, Frame, Material, Ray, Surface, Vec3};
use taffeta_export::Model;
use taffeta_export::rays::RaySet;
use taffeta_seq::SequentialSystem;
use taffeta_seq::field::Field;

pub type AnyError = Box<dyn std::error::Error>;
pub type TestResult = Result<(), AnyError>;

pub fn fan(system: &SequentialSystem, fields: &[Field], nm: &[f64]) -> Result<RaySet, AnyError> {
    RaySet::fan(&system.resolve()?, fields, nm, None)
}

pub fn singlet() -> Result<SequentialSystem, AnyError> {
    let catalogue = presets();
    let spec = SingletSpec::new(50.0, "N-BK7")?
        .semi_diameter_mm(10.0)
        .thickness_mm(5.0);
    Ok(Singlet::design(&spec, &catalogue)?.build(&catalogue)?)
}

pub fn doublet() -> Result<SequentialSystem, AnyError> {
    let catalogue = presets();
    let spec = AchromatSpec::new(80.0, "N-BK7", "N-SF5")?
        .thicknesses_mm(7.0, 3.0)
        .semi_diameter_mm(12.0);
    Ok(Achromat::design(&spec, &catalogue)?.build(&catalogue)?)
}

pub fn cooke() -> Result<SequentialSystem, AnyError> {
    let mut catalogue = presets();
    catalogue.insert(Arc::new(Constant::real("N-SK16", 1.62041)));
    Ok(taffeta_seq::presets::cooke_triplet_50mm(&catalogue)?.with_image_plane(43.5928, Some(10.0))?)
}

/// A lens, a fold by 90 degrees in the YZ plane, and an image.
pub fn folded() -> Result<SequentialSystem, AnyError> {
    Ok(SystemBuilder::new()
        .row(Row::new(60.0, 5.0).glass("N-BK7").semi_diameter(10.0).stop())
        .row(Row::new(-60.0, 30.0).semi_diameter(10.0))
        .row(fold_mirror(90.0, Some(12.0))?.thickness(27.0))
        .row(Row::new(0.0, 0.0).semi_diameter(6.0).image())
        .build(&presets())?)
}

fn constant(name: &str, index: f64) -> Arc<dyn Material> {
    Arc::new(Constant::real(name, index))
}

/// A plate with ten partial mirrors, an in-coupling prism and an eyebox, and
/// the rays launched into it.
pub fn waveguide() -> Result<(Scene, Vec<Ray>), AnyError> {
    const N: f64 = 1.75;
    const MOMENTUM: f64 = 1.40;
    const NM: f64 = 532.0;
    let normal = out_coupling_facet(MOMENTUM / N)?.normal;
    let coatings = (0..10)
        .map(|k| Arc::new(IdealCoating::splitter(0.05 + 0.02 * f64::from(k))) as Arc<dyn Coating>)
        .collect();
    let row = FacetRow::new(Vec3::new(-6.0, 0.0, 0.75), Vec3::x(), 1.5, 10, normal, 5.0, coatings)?;
    let mut array = FacetArrayBuilder::new(constant("plate", N), constant("air", 1.0), 1.5)?
        .size(14.0, 5.0)?
        .named("array")
        .walls(EdgeWalls::absorbing().open_edge(Edge::MinusX))
        .row(row)?
        .build()?;
    array.attach(IncouplingPrism::at_face(
        Edge::MinusX,
        constant("prism", 1.70),
        GuidedBeam::Momentum(MOMENTUM),
        0.0,
        NM,
    ))?;
    let eyebox = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::translation(Vec3::z() * 9.5)?)
        .with_aperture(Aperture::rectangular(14.0, 5.0));
    array.scene.push(
        SceneSurface::new(eyebox, constant("air", 1.0), constant("air", 1.0))
            .detector()
            .named("Eyebox"),
    );
    let along = array.input_direction.ok_or("no launch direction")?;
    let rays = [0.45, 0.75, 1.05]
        .into_iter()
        .map(|z| Ray::new(Vec3::new(-14.0, 0.0, z) - along * 1.5, along, NM, 1.0 / 3.0))
        .collect::<Result<_, _>>()?;
    Ok((array.scene, rays))
}

pub fn waveguide_model() -> Result<Model, AnyError> {
    let (scene, rays) = waveguide()?;
    let config = TraceConfig::deterministic()
        .recording(96)
        .with_max_depth(80)
        .with_energy_cutoff(1e-4);
    let traced = RaySet::for_waveguide(&scene, &rays, &config)?;
    Ok(Model::from_waveguide("Waveguide", &scene, 532.0)?.with_rays(traced))
}

/// The systems of the checks, by file name.
pub fn gallery() -> Result<Vec<(&'static str, Model)>, AnyError> {
    let axis = [Field::on_axis()];
    let rgb = [lines::F, lines::D, lines::C];
    let mut models = Vec::new();
    for (file, name, system, fields) in [
        ("singlet", "Singlet", singlet()?, &axis[..]),
        ("doublet", "Doublet", doublet()?, &axis[..]),
        (
            "cooke",
            "Cooke triplet",
            cooke()?,
            &[Field::on_axis(), Field::angle_y(5.0), Field::angle_y(10.0)][..],
        ),
        ("folded", "Folded system", folded()?, &axis[..]),
    ] {
        let rays = fan(&system, fields, &rgb)?;
        models.push((file, Model::from_system(name, &system)?.with_rays(rays)));
    }
    models.push(("waveguide", waveguide_model()?));
    Ok(models)
}

/// Builds an assembly document of `taffeta-io`'s test data.
pub fn assembly(file: &str) -> Result<taffeta::AssemblyBuild, AnyError> {
    let folder = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../taffeta-io/tests/data");
    let document: AssemblyDocument = serde_json::from_str(&std::fs::read_to_string(folder.join(file))?)?;
    build(&document, folder)
}

pub fn build(document: &AssemblyDocument, folder: PathBuf) -> Result<taffeta::AssemblyBuild, AnyError> {
    let load = |reference: &ComponentRef| -> Option<ComponentDocument> {
        match reference {
            ComponentRef::Path { path } => serde_json::from_str(&std::fs::read_to_string(folder.join(path)).ok()?).ok(),
            ComponentRef::Inline { inline } => Some((**inline).clone()),
            ComponentRef::Ref { .. } => None,
        }
    };
    Ok(taffeta::assembly_system(document, &load, &presets())?)
}
