//! Prism optics beyond the erectors: constant‑deviation and displacement
//! prisms, the corner‑cube retroreflector, and cemented beamsplitter cubes.
//!
//! The beamsplitter cubes are two cemented right‑angle prisms sharing one
//! coated hypotenuse surface (a single scene surface with glass on both sides,
//! the coating interaction on it). The coating stacks are solved with navette
//! through `taffeta_coatings`: a detuned quarter‑wave partial mirror for the
//! 50:50 cube, and a true MacNeille stack for the polarizing cube — alternate
//! high/low quarter‑wave layers (quarter‑wave at the 45° operating angle in the
//! glass) with the high index solved so every H/L interface sits at the p
//! Brewster angle inside the chosen prism glass, giving s reflection in the
//! stop band with p transmitted at Brewster. Film indices are modelling
//! constants at the design wavelength, registered under their own names.

use std::sync::Arc;

use taffeta_coatings::{LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_core::coating::CoatingSide;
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
/// the magic angle (incidence 54.74° inside, past N-BK7's critical angle), so the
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
    cemented_cube(catalogue, size, "N-BK7", coating, "beamsplitter")
}

/// Design wavelength of the MacNeille stack, in nm (the d line).
const PBS_DESIGN_NM: f64 = 587.5618;
/// Quarter‑wave pairs in the MacNeille stack: enough for Rs ≈ 1 across the
/// 450–650 nm band without deepening the off‑angle p ripple.
const PBS_PAIRS: usize = 8;
/// Low‑index film of the MacNeille stack: the usual SiO₂ modelling constant.
const PBS_N_LOW: f64 = 1.46;

/// The MacNeille stack for a cement of index `n_glass` at 45° incidence and
/// [`PBS_DESIGN_NM`]: `(H L)^[PBS_PAIRS]`, quarter‑wave at the operating angle.
///
/// The MacNeille condition makes every H/L interface a Brewster interface for
/// p‑polarization. With `θ_H` the angle in the high layer, Brewster at H→L
/// needs `tan θ_H = n_L/n_H`, and Snell's law through the cement needs
/// `n_H sin θ_H = n_glass·sin 45°`. Eliminating `θ_H` gives
/// `n_H²·n_L²/(n_H² + n_L²) = (n_glass/√2)²`, so with `n_L` fixed at the SiO₂
/// modelling constant the high index is *solved*, not chosen:
/// `n_H² = k·n_L²/(n_L² − k)` with `k = (n_glass/√2)²`. For the N‑SF11 cement
/// (`n = 1.785` at the design wavelength) that is `n_H ≈ 2.51` — a dense
/// TiO₂ film modelling constant, registered as "TiO2" in this stack's own
/// registry (the 50:50 cube uses the amorphous‑film 2.35). Layer thicknesses
/// are quarter‑wave at the operating angle: `λ₀/(4·n_f·cos θ_f)` with
/// `sin θ_f = n_glass·sin 45°/n_f` (≈ 67.7 nm TiO₂, 200.1 nm SiO₂ for N‑SF11).
///
/// # Errors
/// [`Error::InvalidParameter`] if the cement index is too high for the
/// low‑index film to satisfy the condition (`n_L² ≤ k`).
fn macneille_stack(n_glass: f64) -> Result<(LayerStack, MaterialRegistry)> {
    let n_low = PBS_N_LOW;
    let k = (n_glass * std::f64::consts::FRAC_1_SQRT_2).powi(2);
    if n_low * n_low <= k {
        return Err(Error::InvalidParameter(format!(
            "no MacNeille stack in a cement of index {n_glass} with a low film of index {n_low}: \
             the Brewster condition needs n_L² > (n_glass/√2)²"
        )));
    }
    let n_high = (k * n_low * n_low / (n_low * n_low - k)).sqrt();
    let high: Arc<dyn taffeta_core::Material> = Arc::new(Constant::real("TiO2", n_high));
    let low: Arc<dyn taffeta_core::Material> = Arc::new(Constant::real("SiO2", n_low));
    let registry = MaterialRegistry::new().with(high).with(low);
    let quarter_wave_at_angle = |n_film: f64| -> f64 {
        let sin_film = n_glass * std::f64::consts::FRAC_1_SQRT_2 / n_film;
        PBS_DESIGN_NM / (4.0 * n_film * (1.0 - sin_film * sin_film).sqrt())
    };
    let d_high = quarter_wave_at_angle(n_high);
    let d_low = quarter_wave_at_angle(n_low);
    let mut layers = Vec::with_capacity(2 * PBS_PAIRS);
    for _ in 0..PBS_PAIRS {
        layers.push(LayerSpec::new("TiO2", d_high));
        layers.push(LayerSpec::new("SiO2", d_low));
    }
    Ok((LayerStack::new(layers), registry))
}

/// A polarizing beamsplitter cube of side `size_mm`: two N‑SF11 prisms (chosen
/// deliberately — its index is what the MacNeille Brewster condition needs;
/// see [`macneille_stack`]) cemented at a hypotenuse carrying the MacNeille
/// `(TiO2/SiO2)^8` stack: at 587.5618 nm and 45° in the glass, s is reflected
/// (Rs > 0.99) and p transmitted (Tp > 0.99) through navette.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive size, or a prism error.
pub fn polarizing_beamsplitter_cube(catalogue: &MaterialLibrary, size_mm: f64) -> Result<PrismAssembly> {
    let size = positive_nominal(size_mm, "polarizing beamsplitter cube")?;
    let n_glass = glass(catalogue, "N-SF11")?.n(PBS_DESIGN_NM);
    let (stack, registry) = macneille_stack(n_glass)?;
    let coating: Arc<dyn Coating> = Arc::new(NavetteCoating::new(stack, registry));
    cemented_cube(catalogue, size, "N-SF11", coating, "polarizing-beamsplitter")
}

/// Two right‑angle prisms of glass `glass_name` cemented at a shared
/// hypotenuse covered by `coating` (listed from the first prism's side): the
/// beam entering the first prism's bottom face splits at the cement — part
/// straight through the second prism's top face, part reflected out the first
/// prism's side face. The cement is a single scene surface with the glass on
/// both sides; the second prism's own copy of that face is dropped, as in the
/// Amici compound.
fn cemented_cube(
    catalogue: &MaterialLibrary,
    size: f64,
    glass_name: &str,
    coating: Arc<dyn Coating>,
    name: &str,
) -> Result<PrismAssembly> {
    let glass = glass(catalogue, glass_name)?;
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

#[cfg(test)]
mod tests {
    use super::*;
    use taffeta_core::fresnel::Index;

    /// Samples the MacNeille stack under test at (`wavelength_nm`, incidence
    /// `angle_deg` in the N‑SF11 cement) through navette.
    fn sample_at(
        coating: &NavetteCoating,
        catalogue: &MaterialLibrary,
        wavelength_nm: f64,
        angle_deg: f64,
    ) -> (f64, f64, f64, f64) {
        let n_glass = glass(catalogue, "N-SF11")
            .unwrap_or_else(|e| panic!("{e}"))
            .n(wavelength_nm);
        let sample = coating
            .sample(
                angle_deg.to_radians().cos(),
                wavelength_nm,
                Index::new(n_glass, 0.0),
                Index::new(n_glass, 0.0),
                true,
            )
            .unwrap_or_else(|e| panic!("{e}"));
        (sample.rs, sample.rp, sample.ts, sample.tp)
    }

    #[test]
    fn macneille_stack_holds_extinction_over_band_and_angle() {
        let catalogue = taffeta_materials::presets::presets();
        let n_glass = glass(&catalogue, "N-SF11")
            .unwrap_or_else(|e| panic!("{e}"))
            .n(PBS_DESIGN_NM);
        let (stack, registry) = macneille_stack(n_glass).unwrap_or_else(|e| panic!("{e}"));
        let coating = NavetteCoating::new(stack, registry);

        // Design point: 587.5618 nm, 45° in the glass. True MacNeille:
        // s reflected (Rs > 0.98), p transmitted (Tp > 0.95) — in fact both are
        // within a hair of unity at the Brewster design.
        let (rs, rp, ts, tp) = sample_at(&coating, &catalogue, PBS_DESIGN_NM, 45.0);
        println!(
            "design 587.5618 nm/45°: Rs={rs:.6} Rp={rp:.3e} Ts={ts:.3e} Tp={tp:.6} \
             ER_reflected={:.3e} ER_transmitted={:.3e}",
            rs / rp.max(1e-300),
            tp / ts.max(1e-300)
        );
        assert!(rs > 0.98, "design Rs {rs}, expected > 0.98");
        assert!(tp > 0.95, "design Tp {tp}, expected > 0.95");

        // Band 450–650 nm at 45°: the stop band holds Rs; p rides the
        // dispersion drift of the Brewster condition (the films are
        // dispersionless modelling constants, the glass is not).
        let mut min_rs_band = f64::INFINITY;
        let mut min_tp_band = f64::INFINITY;
        for step in 0..=8 {
            let lambda = 450.0 + 25.0 * f64::from(step);
            let (rs, rp, ts, tp) = sample_at(&coating, &catalogue, lambda, 45.0);
            println!(
                "band {lambda:.0} nm: Rs={rs:.4} Rp={rp:.4} Ts={ts:.3e} Tp={tp:.4} ER_t={:.3e}",
                tp / ts.max(1e-300)
            );
            min_rs_band = min_rs_band.min(rs);
            min_tp_band = min_tp_band.min(tp);
        }
        assert!(
            min_rs_band > 0.99,
            "band minimum Rs {min_rs_band}, expected > 0.99 over 450–650 nm"
        );
        assert!(
            min_tp_band > 0.95,
            "band minimum Tp {min_tp_band}, expected > 0.95 over 450–650 nm"
        );

        // Incidence 42–48° at the design wavelength: Rs holds everywhere; Tp
        // dips off the exact-Brewster angle (the known MacNeille angular
        // sensitivity) — reported, with a floor well above a partial mirror.
        let mut min_rs_angle = f64::INFINITY;
        let mut min_tp_angle = f64::INFINITY;
        for step in 0..=6 {
            let angle = 42.0 + f64::from(step);
            let (rs, rp, ts, tp) = sample_at(&coating, &catalogue, PBS_DESIGN_NM, angle);
            println!(
                "angle {angle:.0}°: Rs={rs:.4} Rp={rp:.4} Ts={ts:.3e} Tp={tp:.4} ER_r={:.3e}",
                rs / rp.max(1e-300)
            );
            min_rs_angle = min_rs_angle.min(rs);
            min_tp_angle = min_tp_angle.min(tp);
        }
        assert!(
            min_rs_angle > 0.99,
            "angle-sweep minimum Rs {min_rs_angle}, expected > 0.99 over 42–48°"
        );
        assert!(
            min_tp_angle > 0.65,
            "angle-sweep minimum Tp {min_tp_angle} at ±3° (MacNeille angular dip, reported)"
        );
    }
}
