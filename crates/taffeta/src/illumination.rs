//! Illumination and non‑imaging optics: homogenizing light pipes, a tapered
//! pipe, a hollow mirror tunnel, a fly's‑eye lenslet homogenizer with condenser,
//! and the microscope condensers / Köhler illuminator.
//!
//! The light pipes are glass solids whose polished walls guide by total
//! internal reflection; the tunnel is the same square guide with mirror walls
//! and an air core. Square, rectangular and hexagonal sections are offered for
//! the rod. The fly's‑eye is a scene of spherical lenslets (each a plano‑convex
//! surface pair) followed by a plano‑convex condenser.
//!
//! Condensers are sequential systems: an achromat doublet for the Abbe form, an
//! aspheric singlet for the aspheric form, and a Köhler train (collector, field
//! lens, condenser) assembled from catalogue generators.

use std::sync::Arc;

use taffeta_core::geometry::{Biconic, Conic};
use taffeta_core::material::{MaterialLibrary, Vacuum};
use taffeta_core::{Aperture, Frame, Surface, Vec3};
use taffeta_seq::SequentialSystem;
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_waveguide::{
    HalfSpace, Polyhedron, PolyhedronBuilder, Prism, PrismBuilder, PrismSection, Scene, SceneSurface, WallBehaviour,
};

use crate::catalogue::{glass, positive_nominal};
use crate::error::{Error, Result};
use crate::lenses::{Achromat, AchromatSpec, AsphericSinglet, AsphericSingletSpec, Singlet, SingletSpec};

/// The cross‑section of a homogenizing rod, in the section plane (the rod's
/// axis is the extrusion, +z).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RodSection {
    /// Square, `side_mm` on a side, centred on the axis.
    Square {
        /// Side length in mm.
        side_mm: f64,
    },
    /// Rectangular, `width_mm` × `height_mm`, centred on the axis.
    Rectangular {
        /// Width in mm.
        width_mm: f64,
        /// Height in mm.
        height_mm: f64,
    },
    /// Regular hexagonal, `across_flats_mm` between opposite flats.
    Hexagonal {
        /// Distance between opposite flats in mm.
        across_flats_mm: f64,
    },
}

impl RodSection {
    /// The section polygon, counter‑clockwise about the axis.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] for a non‑positive size.
    fn polygon(&self) -> Result<PrismSection> {
        match *self {
            RodSection::Square { side_mm } => {
                let s = positive_nominal(side_mm, "rod side")? / 2.0;
                Ok(PrismSection::new(vec![(-s, -s), (s, -s), (s, s), (-s, s)])?)
            }
            RodSection::Rectangular { width_mm, height_mm } => {
                let (hw, hh) = (
                    positive_nominal(width_mm, "rod width")? / 2.0,
                    positive_nominal(height_mm, "rod height")? / 2.0,
                );
                Ok(PrismSection::new(vec![(-hw, -hh), (hw, -hh), (hw, hh), (-hw, hh)])?)
            }
            RodSection::Hexagonal { across_flats_mm } => {
                let r = positive_nominal(across_flats_mm, "rod across‑flats")? / 3.0_f64.sqrt();
                let points: Vec<(f64, f64)> = (0..6)
                    .map(|i| {
                        let a = f64::from(i) * std::f64::consts::FRAC_PI_3;
                        (r * a.cos(), r * a.sin())
                    })
                    .collect();
                Ok(PrismSection::new(points)?)
            }
        }
    }
}

/// A homogenizing rod (light pipe) in N‑BK7: polished walls guide by total
/// internal reflection, ends are polished windows, length `length_mm` along the
/// extrusion axis. A point source at the entrance is mixed by many TIR bounces
/// into a uniform exit distribution as the rod lengthens, at preserved étendue.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive size, or a prism build error.
pub fn homogenizing_rod(catalogue: &MaterialLibrary, section: RodSection, length_mm: f64) -> Result<Prism> {
    let length = positive_nominal(length_mm, "homogenizing rod length")?;
    Ok(
        PrismBuilder::new(glass(catalogue, "N-BK7")?, Arc::new(Vacuum), section.polygon()?)
            .length_mm(length)?
            .ends(WallBehaviour::Polished)
            .named("homogenizing-rod")
            .build()?,
    )
}

/// A square tapered light pipe in N‑BK7: entrance face `in_mm` square at z = 0,
/// exit face `out_mm` square at z = `length_mm`, polished walls. An expanding
/// taper trades angle for area at constant étendue: `A_in·sin²θ_in ≈
/// A_out·sin²θ_out` for rays the walls keep by total internal reflection.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive size, or a builder error.
pub fn tapered_light_pipe(catalogue: &MaterialLibrary, in_mm: f64, out_mm: f64, length_mm: f64) -> Result<Polyhedron> {
    let a_in = positive_nominal(in_mm, "tapered pipe entrance")? / 2.0;
    let a_out = positive_nominal(out_mm, "tapered pipe exit")? / 2.0;
    let length = positive_nominal(length_mm, "tapered pipe length")?;
    let slope = (a_out - a_in) / length;
    let mut spaces = Vec::with_capacity(6);
    // Four slanted walls: plane x − slope·z = a_in (right), and mirrors.
    for (normal, offset, label) in [
        (Vec3::new(1.0, 0.0, -slope), a_in, "wall_right"),
        (Vec3::new(-1.0, 0.0, -slope), a_in, "wall_left"),
        (Vec3::new(0.0, 1.0, -slope), a_in, "wall_top"),
        (Vec3::new(0.0, -1.0, -slope), a_in, "wall_bottom"),
    ] {
        spaces.push(HalfSpace::new(normal, offset, WallBehaviour::Polished)?.named(label));
    }
    spaces.push(HalfSpace::new(Vec3::new(0.0, 0.0, -1.0), 0.0, WallBehaviour::Polished)?.named("entrance"));
    spaces.push(HalfSpace::new(Vec3::new(0.0, 0.0, 1.0), length, WallBehaviour::Polished)?.named("exit"));
    Ok(
        PolyhedronBuilder::from_half_spaces(glass(catalogue, "N-BK7")?, Arc::new(Vacuum), spaces)?
            .named("tapered-light-pipe")
            .build()?,
    )
}

/// A hollow mirror tunnel: a square air core `width_mm` across and
/// `length_mm` long, walls ideal mirrors (`R = 1`), ends transparent. Rays
/// bounce losslessly and leave with their direction preserved, displaced by
/// the bounces — the non‑imaging guide with no glass path.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive size, or a builder error.
pub fn hollow_mirror_tunnel(width_mm: f64, length_mm: f64) -> Result<Polyhedron> {
    let half = positive_nominal(width_mm, "mirror tunnel width")? / 2.0;
    let length = positive_nominal(length_mm, "mirror tunnel length")?;
    let vacuum: Arc<dyn taffeta_core::Material> = Arc::new(Vacuum);
    let mut spaces = Vec::with_capacity(6);
    for (normal, label) in [
        (Vec3::new(1.0, 0.0, 0.0), "wall_right"),
        (Vec3::new(-1.0, 0.0, 0.0), "wall_left"),
        (Vec3::new(0.0, 1.0, 0.0), "wall_top"),
        (Vec3::new(0.0, -1.0, 0.0), "wall_bottom"),
    ] {
        spaces.push(HalfSpace::new(normal, half, WallBehaviour::Mirror)?.named(label));
    }
    spaces.push(HalfSpace::new(Vec3::new(0.0, 0.0, -1.0), 0.0, WallBehaviour::Polished)?.named("entrance"));
    spaces.push(HalfSpace::new(Vec3::new(0.0, 0.0, 1.0), length, WallBehaviour::Polished)?.named("exit"));
    Ok(PolyhedronBuilder::from_half_spaces(vacuum.clone(), vacuum, spaces)?
        .named("hollow-mirror-tunnel")
        .build()?)
}

/// A fly's‑eye homogenizer: a `lenslets_per_side` × `lenslets_per_side` array of
/// spherical plano‑convex lenslets (pitch `pitch_mm`, focal length three
/// pitches, thickness 0.35 pitches) in N‑BK7, followed by a plano‑convex
/// condenser. Each lenslet images the entrance pupil onto its own focal spot;
/// the condenser superposes the lenslets' sub‑beams.
#[derive(Debug)]
pub struct FlyEye {
    /// The scene holding every lenslet surface and the condenser.
    pub scene: Scene,
    /// Lenslet pitch in mm.
    pub pitch_mm: f64,
    /// Lenslet focal length in mm.
    pub lenslet_focal_mm: f64,
    /// Lenslet thickness in mm (front vertex to back plane).
    pub lenslet_thickness_mm: f64,
    /// Half the array extent in mm (centre of the corner lenslet, plus pitch/2).
    pub array_half_extent_mm: f64,
}

/// One plano‑convex lenslet surface pair: spherical front at `z0`, plane back at
/// `z0 + thickness`, centred at (`cx`, `cy`), clear radius `clear_mm`.
struct LensletSpec {
    cx: f64,
    cy: f64,
    z0: f64,
    thickness: f64,
    radius: f64,
    clear_mm: f64,
}

fn lenslet(scene: &mut Scene, glass: &Arc<dyn taffeta_core::Material>, spec: &LensletSpec, name: &str) -> Result<()> {
    let vacuum: Arc<dyn taffeta_core::Material> = Arc::new(Vacuum);
    let front = Surface::new(
        Arc::new(Conic::sphere(spec.radius)?),
        WallBehaviour::Polished.interaction(Vec3::z()),
    )
    .with_frame(Frame::translation(Vec3::new(spec.cx, spec.cy, spec.z0))?)
    .with_aperture(Aperture::circular(spec.clear_mm));
    scene.push(SceneSurface::new(front, vacuum.clone(), glass.clone()).named(format!("{name}.front")));
    let back = Surface::new(Arc::new(Conic::plane()), WallBehaviour::Polished.interaction(Vec3::z()))
        .with_frame(Frame::translation(Vec3::new(
            spec.cx,
            spec.cy,
            spec.z0 + spec.thickness,
        ))?)
        .with_aperture(Aperture::circular(spec.clear_mm));
    scene.push(SceneSurface::new(back, glass.clone(), vacuum).named(format!("{name}.back")));
    Ok(())
}

/// Builds the fly's‑eye homogenizer described on [`FlyEye`].
///
/// # Errors
/// [`Error::InvalidParameter`] for a zero lenslet count or a non‑positive
/// pitch, or a surface construction error.
pub fn fly_eye_homogenizer(catalogue: &MaterialLibrary, lenslets_per_side: usize, pitch_mm: f64) -> Result<FlyEye> {
    if lenslets_per_side == 0 {
        return Err(Error::InvalidParameter(
            "a fly's-eye homogenizer needs at least one lenslet per side".to_string(),
        ));
    }
    let pitch = positive_nominal(pitch_mm, "fly's-eye pitch")?;
    let glass = glass(catalogue, "N-BK7")?;
    let n = glass.n(587.5618);
    let focal = 3.0 * pitch;
    let thickness = 0.35 * pitch;
    let radius = (n - 1.0) * focal;
    let clear = 0.48 * pitch;
    let mut scene = Scene::new();
    let count = lenslets_per_side as f64;
    let centre = (count - 1.0) / 2.0;
    for row in 0..lenslets_per_side {
        for col in 0..lenslets_per_side {
            let cx = (col as f64 - centre) * pitch;
            let cy = (row as f64 - centre) * pitch;
            lenslet(
                &mut scene,
                &glass,
                &LensletSpec {
                    cx,
                    cy,
                    z0: 0.0,
                    thickness,
                    radius,
                    clear_mm: clear,
                },
                &format!("fly-eye.lenslet.{row}.{col}"),
            )?;
        }
    }
    // Condenser: plano-convex, focal length four pitches, clear over the array,
    // sitting two pitches beyond the lenslets' focal plane.
    let half_extent = centre * pitch + pitch / 2.0;
    let condenser_focal = 4.0 * pitch;
    let condenser_z = thickness + focal + 2.0 * pitch;
    lenslet(
        &mut scene,
        &glass,
        &LensletSpec {
            cx: 0.0,
            cy: 0.0,
            z0: condenser_z,
            thickness: 0.3 * pitch,
            radius: (n - 1.0) * condenser_focal,
            clear_mm: half_extent * std::f64::consts::SQRT_2,
        },
        "fly-eye.condenser",
    )?;
    Ok(FlyEye {
        scene,
        pitch_mm: pitch,
        lenslet_focal_mm: focal,
        lenslet_thickness_mm: thickness,
        array_half_extent_mm: half_extent,
    })
}

/// One cylindrical strip of a crossed-cylinder fly's-eye: a biconic front
/// (power in one meridian only) over a plane back, with a rectangular clear
/// aperture one pitch wide across the power meridian and the full array
/// extent along it — the strip is the moulded form, the lenslet is where
/// the two strip arrays cross.
#[allow(clippy::too_many_arguments)]
fn cylinder_strip(
    scene: &mut Scene,
    glass: &Arc<dyn taffeta_core::Material>,
    cx: f64,
    cy: f64,
    z0: f64,
    thickness: f64,
    curvature: f64,
    power_in_x: bool,
    half_across_mm: f64,
    half_along_mm: f64,
    name: &str,
) -> Result<()> {
    let vacuum: Arc<dyn taffeta_core::Material> = Arc::new(Vacuum);
    let (cx_curv, cy_curv) = if power_in_x { (curvature, 0.0) } else { (0.0, curvature) };
    let geometry = Biconic::from_curvature(cx_curv, 0.0, cy_curv, 0.0)?;
    let aperture = if power_in_x {
        Aperture::rectangular(half_across_mm, half_along_mm)
    } else {
        Aperture::rectangular(half_along_mm, half_across_mm)
    };
    let front = Surface::new(Arc::new(geometry), WallBehaviour::Polished.interaction(Vec3::z()))
        .with_frame(Frame::translation(Vec3::new(cx, cy, z0))?)
        .with_aperture(aperture.clone());
    scene.push(SceneSurface::new(front, vacuum.clone(), glass.clone()).named(format!("{name}.front")));
    let back = Surface::new(Arc::new(Conic::plane()), WallBehaviour::Polished.interaction(Vec3::z()))
        .with_frame(Frame::translation(Vec3::new(cx, cy, z0 + thickness))?)
        .with_aperture(aperture);
    scene.push(SceneSurface::new(back, glass.clone(), vacuum).named(format!("{name}.back")));
    Ok(())
}

/// Builds a crossed-cylinder fly's-eye homogenizer: an array of cylindrical
/// lenslet strips with power in `x`, crossed by an identical array with
/// power in `y`, followed by a plano-convex condenser. Where the strips
/// cross they form square lenslets whose combined focal length is
/// `3·pitch` (each cylinder array alone focuses at twice that), the same
/// nominal as the spherical [`fly_eye_homogenizer`]. The crossed form is
/// what moulded glass/plastic fly's-eyes actually are.
///
/// # Errors
/// [`Error::InvalidParameter`] for a zero lenslet count or a non-positive
/// pitch, or a surface construction error.
pub fn fly_eye_crossed_cylinders(
    catalogue: &MaterialLibrary,
    lenslets_per_side: usize,
    pitch_mm: f64,
) -> Result<FlyEye> {
    if lenslets_per_side == 0 {
        return Err(Error::InvalidParameter(
            "a crossed-cylinder fly's-eye needs at least one lenslet per side".to_string(),
        ));
    }
    let pitch = positive_nominal(pitch_mm, "crossed fly's-eye pitch")?;
    let glass = glass(catalogue, "N-BK7")?;
    let n = glass.n(587.5618);
    let focal = 3.0 * pitch;
    let cylinder_focal = 2.0 * focal;
    let radius = (n - 1.0) * cylinder_focal;
    let curvature = 1.0 / radius;
    let thickness = 0.35 * pitch;
    let gap = 0.1 * pitch;
    let clear_half = 0.48 * pitch;
    let count = lenslets_per_side as f64;
    let centre = (count - 1.0) / 2.0;
    let half_extent = centre * pitch + pitch / 2.0;
    let mut scene = Scene::new();
    // Array 1: strips powering x, centred on each column.
    for col in 0..lenslets_per_side {
        let cx = (col as f64 - centre) * pitch;
        cylinder_strip(
            &mut scene,
            &glass,
            cx,
            0.0,
            0.0,
            thickness,
            curvature,
            true,
            clear_half,
            half_extent,
            &format!("fly-eye-crossed.x.{col}"),
        )?;
    }
    // Array 2: strips powering y, centred on each row.
    let z_second = thickness + gap;
    for row in 0..lenslets_per_side {
        let cy = (row as f64 - centre) * pitch;
        cylinder_strip(
            &mut scene,
            &glass,
            0.0,
            cy,
            z_second,
            thickness,
            curvature,
            false,
            clear_half,
            half_extent,
            &format!("fly-eye-crossed.y.{row}"),
        )?;
    }
    // Condenser, as in the spherical fly's-eye.
    let condenser_focal = 4.0 * pitch;
    let condenser_z = z_second + thickness + focal + 2.0 * pitch;
    lenslet(
        &mut scene,
        &glass,
        &LensletSpec {
            cx: 0.0,
            cy: 0.0,
            z0: condenser_z,
            thickness: 0.3 * pitch,
            radius: (n - 1.0) * condenser_focal,
            clear_mm: half_extent * std::f64::consts::SQRT_2,
        },
        "fly-eye-crossed.condenser",
    )?;
    Ok(FlyEye {
        scene,
        pitch_mm: pitch,
        lenslet_focal_mm: focal,
        lenslet_thickness_mm: 2.0 * thickness + gap,
        array_half_extent_mm: half_extent,
    })
}

/// The radii of a solved singlet element (front, back) for condenser trains.
fn singlet_radii(
    catalogue: &MaterialLibrary,
    focal_length_mm: f64,
    glass_name: &str,
    bending: f64,
    thickness_mm: f64,
    semi_diameter_mm: f64,
) -> Result<(f64, f64)> {
    let spec = SingletSpec::new(focal_length_mm, glass_name)?
        .bending(bending)
        .thickness_mm(thickness_mm)
        .semi_diameter_mm(semi_diameter_mm)
        .without_image_plane();
    let design = Singlet::design(&spec, catalogue)?;
    Ok((design.front_radius_mm, design.back_radius_mm))
}

/// The three radii of a solved cemented achromat element.
fn achromat_radii(
    catalogue: &MaterialLibrary,
    focal_length_mm: f64,
    element_thickness_mm: f64,
    semi_diameter_mm: f64,
) -> Result<[f64; 3]> {
    let spec = AchromatSpec::new(focal_length_mm, "N-BK7", "N-SF11")?
        .thicknesses_mm(element_thickness_mm, element_thickness_mm)
        .semi_diameter_mm(semi_diameter_mm)
        .without_image_plane();
    Ok(Achromat::design(&spec, catalogue)?.radii_mm)
}

/// A builder row for one surface: infinite radius becomes a plane.
fn glass_row(radius_mm: f64, thickness_mm: f64, glass_name: &str, semi_diameter_mm: f64) -> Row {
    let mut row = Row::new(if radius_mm.is_infinite() { 0.0 } else { radius_mm }, thickness_mm);
    if !glass_name.eq_ignore_ascii_case("air") {
        row = row.glass(glass_name.to_string());
    }
    row.semi_diameter(semi_diameter_mm)
}

/// Builds a system from rows with the given stop, appending the image plane at
/// the paraxial back focus when it is positive.
fn finish_system(
    catalogue: &MaterialLibrary,
    rows: Vec<Row>,
    stop_index: usize,
    semi: f64,
) -> Result<SequentialSystem> {
    let mut builder = SystemBuilder::new().with_stop(stop_index);
    for row in rows {
        builder = builder.row(row);
    }
    let system = builder.build(catalogue)?;
    let bfl = system
        .resolve()
        .ok()
        .and_then(|resolved| ParaxialSystem::new(&resolved, 587.5618).ok())
        .and_then(|paraxial| paraxial.bfl());
    match bfl {
        Some(bfl) if bfl > 0.0 => Ok(system.with_image_plane(bfl, Some(semi))?),
        _ => Ok(system),
    }
}

/// An Abbe condenser: a cemented achromat doublet of focal length
/// `focal_length_mm` and clear semi‑diameter `semi_diameter_mm`, the form under
/// a microscope stage. (Thick elements: an Abbe condenser's NA demands them.)
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive size, or a generator error.
pub fn abbe_condenser(
    catalogue: &MaterialLibrary,
    focal_length_mm: f64,
    semi_diameter_mm: f64,
) -> Result<SequentialSystem> {
    let focal = positive_nominal(focal_length_mm, "Abbe condenser")?;
    let semi = positive_nominal(semi_diameter_mm, "Abbe condenser semi-diameter")?;
    let thickness = 0.6 * focal;
    let radii = achromat_radii(catalogue, focal, thickness, semi)?;
    finish_system(
        catalogue,
        vec![
            glass_row(radii[0], thickness, "N-BK7", semi),
            glass_row(radii[1], thickness, "N-SF11", semi),
            glass_row(radii[2], 0.0, "air", semi),
        ],
        1,
        semi,
    )
}

/// An aspheric condenser: a single N‑BK7 element with a paraboloid front
/// surface (K = −1) of focal length `focal_length_mm`, the moulded‑asphere
/// condenser form.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive size, or a generator error.
pub fn aspheric_condenser(
    catalogue: &MaterialLibrary,
    focal_length_mm: f64,
    semi_diameter_mm: f64,
) -> Result<SequentialSystem> {
    let focal = positive_nominal(focal_length_mm, "aspheric condenser")?;
    let semi = positive_nominal(semi_diameter_mm, "aspheric condenser semi-diameter")?;
    let spec = AsphericSingletSpec::new(focal, "N-BK7")?
        .conic_constant(-1.0)
        .thickness_mm(0.2 * focal)
        .semi_diameter_mm(semi);
    AsphericSinglet::design(&spec, catalogue)?.build(catalogue)
}

/// A Köhler illuminator train: a collector achromat imaging the source into the
/// field lens, a plano‑convex field lens at the conjugates, and an Abbe
/// condenser imaging the field lens onto the sample. First‑order layout with
/// the field stop declared at the field lens; no aberration correction is
/// claimed beyond the achromat collector/condenser.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive size, or a generator error.
pub fn koehler_illuminator(
    catalogue: &MaterialLibrary,
    collector_focal_mm: f64,
    field_lens_focal_mm: f64,
    condenser_focal_mm: f64,
    semi_diameter_mm: f64,
) -> Result<SequentialSystem> {
    let collector_f = positive_nominal(collector_focal_mm, "Köhler collector")?;
    let field_f = positive_nominal(field_lens_focal_mm, "Köhler field lens")?;
    let condenser_f = positive_nominal(condenser_focal_mm, "Köhler condenser")?;
    let semi = positive_nominal(semi_diameter_mm, "Köhler semi-diameter")?;
    let collector = achromat_radii(catalogue, collector_f, 0.12 * collector_f, semi)?;
    let field = singlet_radii(catalogue, field_f, "N-BK7", -1.0, 0.12 * field_f, semi)?;
    let condenser = achromat_radii(catalogue, condenser_f, 0.6 * condenser_f, semi)?;
    finish_system(
        catalogue,
        vec![
            glass_row(collector[0], 0.12 * collector_f, "N-BK7", semi),
            glass_row(collector[1], 0.12 * collector_f, "N-SF11", semi),
            glass_row(collector[2], 0.5 * collector_f, "air", semi),
            glass_row(field.0, 0.12 * field_f, "N-BK7", semi),
            glass_row(field.1, 0.5 * field_f, "air", semi),
            glass_row(condenser[0], 0.6 * condenser_f, "N-BK7", semi),
            glass_row(condenser[1], 0.6 * condenser_f, "N-SF11", semi),
            glass_row(condenser[2], 0.0, "air", semi),
        ],
        4,
        semi,
    )
}
