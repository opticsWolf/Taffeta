//! Built-in systems used in the desktop viewer.

mod builtins;

pub use builtins::Preset;

use std::sync::Arc;

use taffeta::coatings::{LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_core::coating::IdealCoating;
use taffeta_core::interaction::Absorbing;
use taffeta_core::material::{Constant, lines};
use taffeta_core::{Aperture, Coating, Conic, Frame, Material, Ray, Surface, Vec3};
use taffeta_seq::SequentialSystem;
use taffeta_waveguide::{
    CascadeBuilder, Edge, EdgeWalls, FacetArray, FacetArrayBuilder, FacetRow, GuidedBeam,
    IncouplingPrism, MirrorSpec, Scene, SceneSurface, out_coupling_facet,
};

use crate::{RaySet, ViewScene};

type PresetResult<T> = Result<T, Box<dyn std::error::Error>>;

/// Optical prescription behind a built-in viewer scene.
pub enum Prescription {
    /// A sequential system.
    Sequential(SequentialSystem),
    /// A waveguide scene and its launch bundle.
    Waveguide {
        /// Analytic waveguide scene.
        scene: Scene,
        /// Launch rays copied from the fixture's pupil design.
        rays: Vec<Ray>,
    },
}

impl Prescription {
    /// Trace bounded display paths through this prescription.
    pub fn trace_rays(&self) -> PresetResult<RaySet> {
        match self {
            Self::Sequential(system) => RaySet::for_sequential(system),
            Self::Waveguide { scene, rays } => {
                let config = taffeta_waveguide::TraceConfig {
                    max_interactions: 12_000,
                    ..taffeta_waveguide::TraceConfig::deterministic()
                        .recording(96)
                        .with_max_depth(160)
                        .with_energy_cutoff(1e-8)
                };
                Ok(RaySet::for_waveguide(scene, rays, &config)?)
            }
        }
    }

    /// Extract display geometry from this prescription.
    pub fn view(&self) -> PresetResult<ViewScene> {
        match self {
            Self::Sequential(system) => ViewScene::from_sequential(system),
            Self::Waveguide { scene, .. } => Ok(ViewScene::from_waveguide(scene, GREEN_NM)?),
        }
    }

    /// Reference wavelength in nanometres for the inspector.
    pub fn wavelength_nm(&self) -> f64 {
        match self {
            Self::Sequential(_) => lines::D,
            Self::Waveguide { .. } => GREEN_NM,
        }
    }
}

const GREEN_NM: f64 = 532.0;

/// The built-in 50 mm Cooke triplet used by the sequential reference tests.
///
/// The published design's SK16 crown is modelled with the current N-SK16
/// preset, pinned to its d-line index.
pub fn cooke() -> PresetResult<Prescription> {
    let mut catalogue = taffeta::materials::presets();
    catalogue.insert(Arc::new(Constant::real("N-SK16", 1.62041)));
    let system = taffeta_seq::presets::cooke_triplet_50mm(&catalogue)?
        .with_image_plane(43.5928, Some(6.0))?;
    Ok(Prescription::Sequential(system))
}

/// The 40-mirror cascade from the waveguide ledger fixture.
pub fn cascade() -> PresetResult<Prescription> {
    let splitter: Arc<dyn Coating> = Arc::new(IdealCoating::splitter(0.25));
    let mut builder = CascadeBuilder::new(constant("glass1.5", 1.5), air(), 170.0)?
        .size(20.0, 20.0)?
        .coat_faces(Arc::new(IdealCoating::splitter(0.0)));
    for k in 0..40 {
        builder = builder.mirror(MirrorSpec::new(
            Vec3::new(0.0, 0.0, 2.0 + 4.0 * f64::from(k)),
            2.0,
            8.0,
            (0.0, 45.0, 0.0),
            Arc::clone(&splitter),
        )?);
    }
    let mut scene = builder.build()?.scene;
    detector(
        &mut scene,
        Frame::from_tilts_deg(Vec3::new(-50.0, 0.0, 0.0), 0.0, 90.0, 0.0)?,
        Aperture::rectangular(40.0, 40.0),
    );
    let rays = [-6.0, -3.0, 0.0, 3.0, 6.0]
        .into_iter()
        .map(|y| Ray::new(Vec3::new(0.0, y, 0.5), Vec3::z(), GREEN_NM, 0.2))
        .collect::<Result<_, _>>()?;
    Ok(Prescription::Waveguide { scene, rays })
}

const PLATE_N: f64 = 1.75;
const FACET_THICKNESS: f64 = 1.5;
const MOMENTUM: f64 = 1.40;

/// The 40-facet array from the waveguide fixture, including its graded coating.
pub fn facets() -> PresetResult<Prescription> {
    let normal = out_coupling_facet(MOMENTUM / PLATE_N)?.normal;
    let registry = film_registry();
    let coatings = (0..40)
        .map(|k| film(20.0 + 30.0 * f64::from(k) / 39.0, &registry))
        .collect();
    let row = FacetRow::new(
        Vec3::new(-24.0, 0.0, FACET_THICKNESS * 0.5),
        Vec3::x(),
        1.2,
        40,
        normal,
        8.0,
        coatings,
    )?;
    let mut array = facet_builder(32.0, 8.0, "array")?.row(row)?.build()?;
    couple(&mut array)?;
    detector(
        &mut array.scene,
        Frame::translation(Vec3::z() * 9.5)?,
        Aperture::rectangular(32.0, 8.0),
    );
    let input = array
        .input_direction
        .ok_or("facet prescription has no launch direction")?;
    let rays = facet_pupil(input, 32.0, 5)?;
    Ok(Prescription::Waveguide {
        scene: array.scene,
        rays,
    })
}

fn constant(name: &str, index: f64) -> Arc<dyn Material> {
    Arc::new(Constant::real(name, index))
}

fn air() -> Arc<dyn Material> {
    constant("air", 1.0)
}

fn detector(scene: &mut Scene, frame: Frame, aperture: Aperture) {
    let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(frame)
        .with_aperture(aperture);
    scene.push(
        SceneSurface::new(surface, air(), air())
            .detector()
            .named("Eyebox"),
    );
}

fn film_registry() -> Arc<MaterialRegistry> {
    Arc::new(
        MaterialRegistry::new()
            .with(constant("SiO2", 1.46))
            .with(constant("TiO2", 2.35))
            .with(constant("plate", PLATE_N)),
    )
}

fn film(thickness_nm: f64, registry: &Arc<MaterialRegistry>) -> Arc<dyn Coating> {
    let layers = LayerStack::new(vec![LayerSpec::new("SiO2", thickness_nm)]);
    Arc::new(NavetteCoating::new(layers, Arc::clone(registry)))
}

/// The slab of the reflective-waveguide presets, with its rim.
///
/// The launch end is left open here and closed by [`couple`], which is where the
/// in-coupling prism goes: a coupler is a part in its own right, not a field of
/// the slab.
fn facet_builder(x: f64, y: f64, name: &str) -> PresetResult<FacetArrayBuilder> {
    Ok(
        FacetArrayBuilder::new(constant("plate", PLATE_N), air(), FACET_THICKNESS)?
            .size(x, y)?
            .named(name)
            .walls(EdgeWalls::absorbing().open_edge(Edge::MinusX)),
    )
}

/// Puts the in-coupling prism on a built array's launch end.
fn couple(array: &mut FacetArray) -> PresetResult<usize> {
    Ok(array.attach(IncouplingPrism::at_face(
        Edge::MinusX,
        constant("prism", 1.70),
        GuidedBeam::Momentum(MOMENTUM),
        0.0,
        GREEN_NM,
    ))?)
}

fn facet_pupil(direction: Vec3, half_width: f64, samples: i32) -> taffeta_core::Result<Vec<Ray>> {
    let count = f64::from(samples);
    let mid = |i| (f64::from(i) + 0.5) / count;
    let mut rays = Vec::new();
    for i in 0..samples {
        for j in 0..samples {
            let point = Vec3::new(-half_width, -1.0 + 2.0 * mid(j), 0.30 + 0.90 * mid(i));
            rays.push(Ray::new(
                point - direction * 0.5,
                direction,
                GREEN_NM,
                1.0 / (count * count),
            )?);
        }
    }
    Ok(rays)
}
