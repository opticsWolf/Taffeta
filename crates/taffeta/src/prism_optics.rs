//! Prism optics beyond the erectors: constant‑deviation and displacement
//! prisms, the corner‑cube retroreflector, and cemented beamsplitter cubes.
//!
//! The beamsplitter cubes are two cemented right‑angle prisms sharing one
//! coated hypotenuse surface (a single scene surface with glass on both sides,
//! the coating interaction on it). The coating stacks are solved with navette
//! through `taffeta_coatings`: a detuned quarter‑wave partial mirror for the
//! 50:50 cube, and a searched quarter‑wave ladder maximising s/p extinction at
//! 45° in the cemented interface for the polarizing cube. Film indices are the
//! usual modelling constants (TiO₂ 2.35, SiO₂ 1.46 at the design wavelength),
//! registered under their own names.

use std::sync::Arc;

use taffeta_coatings::{LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_core::coating::CoatingSide;
use taffeta_core::fresnel::Index;
use taffeta_core::material::{Constant, MaterialLibrary, Vacuum};
use taffeta_core::{Coating, Vec3};
use taffeta_waveguide::{
    HalfSpace, Polyhedron, PolyhedronBuilder, Prism, PrismBuilder, PrismSection, Scene, SceneSurface, WallBehaviour,
};

use crate::catalogue::{PrismAssembly, PrismPart, glass, positive_nominal};
use crate::error::{Error, Result};

/// Builds a polished prism of `section` in N-BK7 against vacuum, extruded
/// `length_mm`, named `name`.
fn polished_prism(catalogue: &MaterialLibrary, section: PrismSection, length_mm: f64, name: &str) -> Result<Prism> {
    Ok(PrismBuilder::new(glass(catalogue, "N-BK7")?, Arc::new(Vacuum), section)
        .length_mm(length_mm)?
        .named(name)
        .build()?)
}

/// A Bauernfeind prism of width `width_mm` (extruded `width_mm`): two
/// reflecting faces bend the beam by 45° in total, and because the exit face is
/// the entrance face carried by that bend (the pentaprism principle at half the
/// deviation), the deviation stays 45° for off‑axis incidence in the bend
/// plane. The section is the Pechan section; unlike the Pechan prism, whose
/// faces work by total internal reflection, the Bauernfeind reflectors are
/// mirrored, so the constant‑deviation property does not depend on staying
/// past the critical angle.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive width, or a prism build error.
pub fn bauernfeind_prism(catalogue: &MaterialLibrary, width_mm: f64) -> Result<Prism> {
    let w = positive_nominal(width_mm, "Bauernfeind prism")?;
    let (section, _, _, _) = crate::roof_systems::pechan_geometry(w);
    Ok(PrismBuilder::new(
        glass(catalogue, "N-BK7")?,
        Arc::new(Vacuum),
        PrismSection::new(section)?,
    )
    .length_mm(w)?
    .face(1, WallBehaviour::Mirror)?
    .face(2, WallBehaviour::Mirror)?
    .named("bauernfeind")
    .build()?)
}

/// A rhomboid (Abbe) prism: end faces perpendicular to the beam, long faces at
/// the magic angle (incidence 54.74° inside, past BK7's critical angle), so the
/// beam totally internally reflects off both long faces and leaves parallel to
/// its entrance direction, laterally displaced. `length_mm` is along the beam,
/// `height_mm` the end‑face height; extruded `extrusion_mm`.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive size, or a prism build error.
pub fn rhomboid_prism(catalogue: &MaterialLibrary, length_mm: f64, height_mm: f64, extrusion_mm: f64) -> Result<Prism> {
    let length = positive_nominal(length_mm, "rhomboid length")?;
    let height = positive_nominal(height_mm, "rhomboid height")?;
    let extrusion = positive_nominal(extrusion_mm, "rhomboid extrusion")?;
    let rise = length / std::f64::consts::SQRT_2;
    let section = PrismSection::new(vec![(0.0, 0.0), (length, rise), (length, height + rise), (0.0, height)])?;
    polished_prism(catalogue, section, extrusion, "rhomboid")
}

/// A corner‑cube retroreflector of `size_mm` (the entrance face is the plane
/// `x + y + z = size`): three mutually perpendicular polished faces meeting at
/// the origin reflect a ray hitting all three exactly back on itself,
/// antiparallel to its entrance direction, for incidence within the acceptance
/// cone the three faces subtend.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive size, or a builder error.
pub fn corner_cube(catalogue: &MaterialLibrary, size_mm: f64) -> Result<Polyhedron> {
    let size = positive_nominal(size_mm, "corner cube")?;
    let polished = WallBehaviour::Polished;
    let spaces = vec![
        HalfSpace::new(Vec3::new(-1.0, 0.0, 0.0), 0.0, polished.clone())?.named("refl_x"),
        HalfSpace::new(Vec3::new(0.0, -1.0, 0.0), 0.0, polished.clone())?.named("refl_y"),
        HalfSpace::new(Vec3::new(0.0, 0.0, -1.0), 0.0, polished)?.named("refl_z"),
        HalfSpace::new(Vec3::new(1.0, 1.0, 1.0), size / 3.0_f64.sqrt(), WallBehaviour::Polished)?.named("entrance"),
    ];
    Ok(
        PolyhedronBuilder::from_half_spaces(glass(catalogue, "N-BK7")?, Arc::new(Vacuum), spaces)?
            .named("corner-cube")
            .build()?,
    )
}

/// The film materials of the beamsplitter stacks, as modelling constants at the
/// design wavelength, with the registry navette solves them through.
fn film_materials() -> (
    Arc<dyn taffeta_core::Material>,
    Arc<dyn taffeta_core::Material>,
    MaterialRegistry,
) {
    let tio2: Arc<dyn taffeta_core::Material> = Arc::new(Constant::real("TiO2", 2.35));
    let sio2: Arc<dyn taffeta_core::Material> = Arc::new(Constant::real("SiO2", 1.46));
    let registry = MaterialRegistry::new().with(tio2.clone()).with(sio2.clone());
    (tio2, sio2, registry)
}

/// A cemented beamsplitter cube of side `size_mm`: two right‑angle prisms
/// sharing a hypotenuse coating solved for 50 % reflectance (unpolarized) at
/// 587.5618 nm and 45° incidence in the glass, the classic detuned
/// quarter‑wave ladder (`LayerStack::partial_mirror`).
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive size, or a prism error.
pub fn beamsplitter_cube(catalogue: &MaterialLibrary, size_mm: f64) -> Result<PrismAssembly> {
    let size = positive_nominal(size_mm, "beamsplitter cube")?;
    let (tio2, sio2, registry) = film_materials();
    let n = glass(catalogue, "N-BK7")?.n(587.5618);
    let stack = LayerStack::partial_mirror(587.5618, 0.5, n, n, 45.0, tio2.as_ref(), sio2.as_ref());
    let coating: Arc<dyn Coating> = Arc::new(NavetteCoating::new(stack, registry));
    cemented_cube(catalogue, size, coating, "beamsplitter")
}

/// A polarizing beamsplitter cube of side `size_mm`: the same cemented geometry
/// with a quarter‑wave ladder stack searched (over pair count, design
/// wavelength and thickness scale) for maximum s/p extinction at 45° in the
/// glass at 587.5618 nm through navette — high s reflectance with the p
/// reflectance driven down toward its stop‑band edge.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive size, no stack in the search
/// reaching 85 % s reflectance, or a prism error.
pub fn polarizing_beamsplitter_cube(catalogue: &MaterialLibrary, size_mm: f64) -> Result<PrismAssembly> {
    let size = positive_nominal(size_mm, "polarizing beamsplitter cube")?;
    let (tio2, sio2, registry) = film_materials();
    let n = glass(catalogue, "N-BK7")?.n(587.5618);
    let index = Index::new(n, 0.0);
    let cos45 = std::f64::consts::FRAC_1_SQRT_2;
    let mut best: Option<(f64, LayerStack)> = None;
    for pairs in [6usize, 8, 10, 12, 16, 20] {
        for design_nm in [500.0, 530.0, 560.0, 590.0, 620.0] {
            let base = LayerStack::bragg_mirror(design_nm, tio2.as_ref(), sio2.as_ref(), pairs);
            for scale in [0.9, 1.0, 1.1] {
                let stack = LayerStack::new(
                    base.layers()
                        .iter()
                        .map(|layer| LayerSpec::new(layer.material.clone(), layer.thickness_nm * scale))
                        .collect(),
                );
                let coating = NavetteCoating::new(stack.clone(), registry.clone());
                let Ok(sample) = coating.sample(cos45, 587.5618, index, index, true) else {
                    continue;
                };
                if sample.rs >= 0.85 {
                    let merit = sample.rs - sample.rp;
                    if best.as_ref().is_none_or(|(best_merit, _)| merit > *best_merit) {
                        best = Some((merit, stack));
                    }
                }
            }
        }
    }
    let (_, stack) = best.ok_or_else(|| {
        Error::InvalidParameter("no quarter-wave ladder in the search reaches 85% s reflectance at 45°".to_string())
    })?;
    let coating: Arc<dyn Coating> = Arc::new(NavetteCoating::new(stack, registry));
    cemented_cube(catalogue, size, coating, "polarizing-beamsplitter")
}

/// Two right‑angle prisms cemented at a shared hypotenuse covered by `coating`
/// (listed from the first prism's side): the beam entering the first prism's
/// bottom face splits at the cement — part straight through the second prism's
/// top face, part reflected out the first prism's side face. The cement is a
/// single scene surface with the glass on both sides; the second prism's own
/// copy of that face is dropped, as in the Amici compound.
fn cemented_cube(
    catalogue: &MaterialLibrary,
    size: f64,
    coating: Arc<dyn Coating>,
    name: &str,
) -> Result<PrismAssembly> {
    let glass = glass(catalogue, "N-BK7")?;
    let vacuum: Arc<dyn taffeta_core::Material> = Arc::new(Vacuum);
    let first = PrismBuilder::new(glass.clone(), vacuum.clone(), PrismSection::right_angle(size)?)
        .length_mm(size)?
        .named(format!("{name}.first"))
        .build()?;
    let second_section = PrismSection::new(vec![(size, 0.0), (size, size), (0.0, size)])?;
    let second = PrismBuilder::new(glass.clone(), vacuum, second_section)
        .length_mm(size)?
        .named(format!("{name}.second"))
        .build()?;

    let mut scene = Scene::new();
    let hyp_id = first
        .face(1)
        .ok_or_else(|| Error::InvalidParameter("the first cube prism has no hypotenuse face".to_string()))?;
    let hyp_face = &first.scene.surfaces()[hyp_id];
    let mut cement_surface = hyp_face.surface.clone();
    cement_surface.interaction =
        WallBehaviour::coated_from(CoatingSide::Front, coating).interaction(cement_surface.frame.axis());
    let mut first_faces = Vec::new();
    for (index, &id) in first.faces().iter().enumerate() {
        if index == 1 {
            first_faces.push(
                scene.push(
                    SceneSurface::new(cement_surface.clone(), glass.clone(), glass.clone())
                        .with_role(hyp_face.role)
                        .named(format!("{name}.cement")),
                ),
            );
        } else {
            first_faces.push(scene.push(first.scene.surfaces()[id].clone()));
        }
    }
    let first_ends = first.ends().map(|id| scene.push(first.scene.surfaces()[id].clone()));
    let mut second_faces = Vec::new();
    for (index, &id) in second.faces().iter().enumerate() {
        if index == 2 {
            continue;
        }
        second_faces.push(scene.push(second.scene.surfaces()[id].clone()));
    }
    let second_ends = second.ends().map(|id| scene.push(second.scene.surfaces()[id].clone()));
    Ok(PrismAssembly {
        scene,
        parts: vec![
            PrismPart {
                name: format!("{name}.first"),
                faces: first_faces,
                ends: first_ends,
            },
            PrismPart {
                name: format!("{name}.second"),
                faces: second_faces,
                ends: second_ends,
            },
        ],
    })
}
