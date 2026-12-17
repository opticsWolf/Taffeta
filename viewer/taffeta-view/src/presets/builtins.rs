use taffeta::{
    Achromat, AchromatSpec, CouplerRegion, DiffractiveSlabSpec, Singlet, SingletSpec, SlabMedia,
};
use taffeta_seq::builder::SystemBuilder;
use taffeta_waveguide::{Face, Pentaprism, PentaprismFace, turning_normal};

use super::*;

/// Built-in optics available from the viewer toolbar and command line.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Preset {
    /// One N-BK7 element and its image plane.
    Singlet,
    /// A cemented crown/flint doublet.
    Achromat,
    /// Three lenses, the aperture stop and image plane.
    #[default]
    Cooke,
    /// A planar 90° fold mirror.
    Fold,
    /// A diffractive pupil expander.
    Slab,
    /// A 40-mirror cascade.
    Cascade,
    /// A 40-facet reflective array.
    Facets,
    /// Two orthogonal rows of reflective facets.
    Facets2d,
    /// Two-reflection prism with editable face treatments.
    Pentaprism,
}

impl Preset {
    /// Presets in toolbar order.
    pub const ALL: [Self; 9] = [
        Self::Singlet,
        Self::Achromat,
        Self::Cooke,
        Self::Fold,
        Self::Slab,
        Self::Cascade,
        Self::Facets,
        Self::Facets2d,
        Self::Pentaprism,
    ];

    /// Command-line identifier.
    pub fn id(self) -> &'static str {
        match self {
            Self::Singlet => "singlet",
            Self::Achromat => "achromat",
            Self::Cooke => "cooke",
            Self::Fold => "fold",
            Self::Slab => "slab",
            Self::Cascade => "cascade",
            Self::Facets => "facets",
            Self::Facets2d => "facets-2d",
            Self::Pentaprism => "pentaprism",
        }
    }

    /// Label used in the viewer.
    pub fn label(self) -> &'static str {
        match self {
            Self::Singlet => "Singlet",
            Self::Achromat => "Achromat",
            Self::Cooke => "Cooke triplet",
            Self::Fold => "Fold mirror",
            Self::Slab => "Grating slab expander",
            Self::Cascade => "40-mirror cascade",
            Self::Facets => "40-facet array",
            Self::Facets2d => "2-D facet array",
            Self::Pentaprism => "Pentaprism",
        }
    }

    /// Build this preset from an optical prescription.
    pub fn build(self) -> PresetResult<Prescription> {
        match self {
            Self::Singlet => singlet(),
            Self::Achromat => achromat(),
            Self::Cooke => cooke(),
            Self::Fold => fold(),
            Self::Slab => slab(),
            Self::Cascade => cascade(),
            Self::Facets => facets(),
            Self::Facets2d => facets_2d(),
            Self::Pentaprism => pentaprism(),
        }
    }
}

fn pentaprism() -> PresetResult<Prescription> {
    let mut prism = Pentaprism::new(constant("Prism glass", 1.52), air(), 20.0, 15.0)?;
    let mut scene = std::mem::take(prism.scene_mut());
    let entrance = scene
        .surface(prism.surface(PentaprismFace::Entrance))
        .ok_or("Missing prism entrance")?
        .surface
        .frame;
    let exit = scene
        .surface(prism.surface(PentaprismFace::Exit))
        .ok_or("Missing prism exit")?
        .surface
        .frame;
    let aim = -entrance.axis();
    let mut rays = Vec::new();
    for x in -2..=2 {
        for y in -2..=2 {
            let origin = entrance.to_global_point(Vec3::new(f64::from(x), f64::from(y), 4.0));
            rays.push(Ray::new(origin, aim, GREEN_NM, 1.0 / 25.0)?);
        }
    }
    let exit_frame = Frame::looking_along(exit.origin() + 5.0 * exit.axis(), exit.axis())?;
    detector(&mut scene, exit_frame, Aperture::rectangular(11.0, 8.0));
    Ok(Prescription::Waveguide { scene, rays })
}

fn singlet() -> PresetResult<Prescription> {
    let catalogue = taffeta::materials::presets();
    let spec = SingletSpec::new(50.0, "N-BK7")?.semi_diameter_mm(8.0);
    Ok(Prescription::Sequential(
        Singlet::design(&spec, &catalogue)?.build(&catalogue)?,
    ))
}

fn achromat() -> PresetResult<Prescription> {
    let catalogue = taffeta::materials::presets();
    let spec = AchromatSpec::new(65.0, "N-BK7", "F2")?.semi_diameter_mm(8.0);
    Ok(Prescription::Sequential(
        Achromat::design(&spec, &catalogue)?.build(&catalogue)?,
    ))
}

fn fold() -> PresetResult<Prescription> {
    let catalogue = taffeta::materials::presets();
    let mirror = taffeta::lenses::fold_mirror(90.0, Some(10.0))?;
    let system = SystemBuilder::new()
        .row(mirror)
        .build(&catalogue)?
        .with_image_plane(25.0, Some(10.0))?;
    Ok(Prescription::Sequential(system))
}

fn slab() -> PresetResult<Prescription> {
    let input = CouplerRegion::new(1.0, 0.0, 0.5, 3.0)?.order(1, 1.0)?;
    let output = CouplerRegion::new(7.0, 0.0, 5.0, 3.0)?.order(-1, 0.5)?;
    let spec = DiffractiveSlabSpec::new(1.0, 380e-6)?
        .size(12.0, 3.0)?
        .in_coupler(input, Face::Bottom)
        .out_coupler(output, Face::Top)
        .walls(EdgeWalls::open());
    let media = SlabMedia::new(constant("glass1.8", 1.8), air());
    let mut scene = taffeta::diffractive_slab(&media, &spec)?.scene;
    detector(
        &mut scene,
        Frame::translation(Vec3::z() * 5.0)?,
        Aperture::rectangular(5.0, 3.0).decentered(7.0, 0.0),
    );
    let rays = [-1.0, -0.5, 0.0, 0.5, 1.0]
        .into_iter()
        .map(|y| Ray::new(Vec3::new(1.0, y, -5.0), Vec3::z(), GREEN_NM, 0.2))
        .collect::<Result<_, _>>()?;
    Ok(Prescription::Waveguide { scene, rays })
}

fn facets_2d() -> PresetResult<Prescription> {
    let sine = MOMENTUM / PLATE_N;
    let cosine = (1.0 - sine * sine).sqrt();
    let guided = Vec3::new(sine, 0.0, cosine);
    let turned = Vec3::new(0.0, sine, cosine);
    let registry = film_registry();
    let high = constant("TiO2", 2.35);
    let low = constant("SiO2", 1.46);
    let turn_coatings = (0..16)
        .map(|k| {
            let stack = LayerStack::bragg_mirror(GREEN_NM, high.as_ref(), low.as_ref(), 1 + k / 6);
            Arc::new(NavetteCoating::new(stack, Arc::clone(&registry))) as Arc<dyn Coating>
        })
        .collect();
    let z = FACET_THICKNESS * 0.5;
    let turn = FacetRow::new(
        Vec3::new(-16.0, 0.0, z),
        Vec3::x(),
        1.0,
        16,
        turning_normal(guided, turned)?,
        3.0,
        turn_coatings,
    )?;
    let out = FacetRow::new(
        Vec3::new(-8.5, 3.0, z),
        Vec3::y(),
        1.2,
        10,
        turning_normal(turned, Vec3::z())?,
        9.0,
        (0..10)
            .map(|k| film(20.0 + 4.0 * f64::from(k), &registry))
            .collect(),
    )?;
    let mut array = facet_builder(20.0, 17.0, "two_axis")?
        .row(turn)?
        .row(out)?
        .build()?;
    couple(&mut array)?;
    detector(
        &mut array.scene,
        Frame::from_tilts_deg(Vec3::z() * 9.5, 0.0, 0.0, 90.0)?,
        Aperture::rectangular(17.0, 20.0),
    );
    let input = array
        .input_direction
        .ok_or("2-D facet prescription has no launch direction")?;
    let rays = facet_pupil(input, 20.0, 3)?;
    Ok(Prescription::Waveguide {
        scene: array.scene,
        rays,
    })
}
