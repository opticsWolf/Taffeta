//! Straight‑through roof‑prism erectors and the Pechan prism they are built from.
//!
//! A Schmidt–Pechan system is a Pechan prism (two total‑internal‑reflection
//! faces bending the beam 45°) followed by a roof prism bending it back 45°; the
//! roof's two reflections are a 180° rotation about the ridge, which inverts the
//! axis perpendicular to the bend plane while the two Pechan reflections invert
//! the in‑plane axis — the image is erect in both axes. An Abbe–König system is
//! the same idea with a pentaprism (two reflections, 90° bend) in place of the
//! Pechan prism.
//!
//! Each builder returns the merged assembly scene and the central ray's glass
//! path length in mm, which is what the reduced‑thickness focus shift of a
//! following eyepiece is computed from (see `catalogue::Instrument`).
//!
//! Units are millimetres; the section parameter `width_mm` is the entrance
//! face's generating size (the Pechan construction below is in units of it).

use std::sync::Arc;

use taffeta_core::material::{MaterialLibrary, Vacuum};
use taffeta_waveguide::{Prism, PrismBuilder, PrismSection, RoofPrismBuilder, RoofedFace};

use crate::catalogue::{PrismAssembly, glass, merge_prism_and_roof};
use crate::error::{Error, Result};

/// A point in a prism section plane, mm.
type Pt = (f64, f64);

fn add(a: Pt, b: Pt) -> Pt {
    (a.0 + b.0, a.1 + b.1)
}
fn sub(a: Pt, b: Pt) -> Pt {
    (a.0 - b.0, a.1 - b.1)
}
fn mul(a: Pt, s: f64) -> Pt {
    (a.0 * s, a.1 * s)
}
fn cross(a: Pt, b: Pt) -> f64 {
    a.0 * b.1 - a.1 * b.0
}
fn len(a: Pt) -> f64 {
    a.0.hypot(a.1)
}
fn unit(a: Pt) -> Pt {
    let l = len(a);
    (a.0 / l, a.1 / l)
}

/// Intersection of the lines `p + t·dp` and `q + s·dq`.
fn line_isect(p: Pt, dp: Pt, q: Pt, dq: Pt) -> Option<Pt> {
    let den = cross(dp, dq);
    if den.abs() < 1e-15 {
        return None;
    }
    let t = cross(sub(q, p), dq) / den;
    Some(add(p, mul(dp, t)))
}

/// Positive finite size check for these builders.
fn positive_size(value: f64, what: &str) -> Result<f64> {
    if !(value.is_finite() && value > 0.0) {
        return Err(Error::InvalidParameter(format!(
            "a {what} needs a positive finite size, got {value} mm"
        )));
    }
    Ok(value)
}

/// The Pechan section geometry at width `w`: its section points (counter‑
/// clockwise), the central ray's exit point and direction (the beam enters
/// along +y at x = w/2 and leaves at 45° toward −x), and the central ray's
/// glass path through the prism.
///
/// The two reflecting faces are at 101.25° and 123.75° (each bending the beam
/// 22.5°), which gives the classical Pechan form: two total internal reflections,
/// 45° of deviation, image inverted in the plane of the bend. The second face
/// sits close to the first (the central ray runs only 0.18·w between them) so
/// off‑axis rays still meet both faces.
pub(crate) fn pechan_geometry(w: f64) -> (Vec<Pt>, Pt, Pt, f64) {
    let dir1 = (101.25_f64.to_radians().cos(), 101.25_f64.to_radians().sin());
    let mid_dir = (112.5_f64.to_radians().cos(), 112.5_f64.to_radians().sin());
    let dir2 = (123.75_f64.to_radians().cos(), 123.75_f64.to_radians().sin());
    let c1 = (0.5 * w, 0.5 * w);
    let foot = (c1.0 + dir1.0 * (-c1.1 / dir1.1), 0.0);
    let c2 = add(c1, mul(mid_dir, 0.18 * w));
    let out_dir = (-std::f64::consts::FRAC_1_SQRT_2, std::f64::consts::FRAC_1_SQRT_2);
    let exit_dir = (std::f64::consts::FRAC_1_SQRT_2, std::f64::consts::FRAC_1_SQRT_2);
    let c3 = add(c2, mul(out_dir, 0.25 * w));
    let m = line_isect(c1, dir1, c2, dir2).unwrap_or(foot);
    let e_near = line_isect(c2, dir2, c3, exit_dir).unwrap_or(c3);
    let e_far = sub(e_near, mul(exit_dir, 0.35 * w));
    let section = vec![(0.0, 0.0), foot, m, e_near, e_far];
    (section, c3, out_dir, 0.93 * w)
}

/// Builds the Pechan prism section of width `w` as an extruded prism of the
/// given extrusion length, in `glass` against vacuum. All faces are polished;
/// the two reflecting faces work by total internal reflection.
fn build_pechan(catalogue: &MaterialLibrary, w: f64, extrude_mm: f64, name: &str) -> Result<Prism> {
    let (section, _, _, _) = pechan_geometry(w);
    Ok(PrismBuilder::new(
        glass(catalogue, "N-BK7")?,
        Arc::new(Vacuum),
        PrismSection::new(section)?,
    )
    .length_mm(extrude_mm)?
    .named(name)
    .build()?)
}

/// A Pechan prism of width `width_mm` (extruded `width_mm`): a beam entering the
/// bottom face along +y is deviated 45° toward −x by two total internal
/// reflections, the image inverted in the plane of the bend. The usable entrance
/// width is about 13 % of `width_mm` around its centre — a Pechan prism is a
/// small‑aperture element.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive width, or a prism build error.
pub fn pechan_prism(catalogue: &MaterialLibrary, width_mm: f64) -> Result<Prism> {
    let w = positive_size(width_mm, "Pechan prism")?;
    build_pechan(catalogue, w, w, "pechan")
}

/// A Schmidt–Pechan erector of Pechan width `width_mm`: the Pechan prism bends
/// the beam 45° toward −x, and a roof prism (extruded 0.8·width, ridge in the
/// bend plane) bends it back parallel to its entrance direction, displaced.
/// The returned glass path is the central ray's path through both prisms, in mm.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive width or a failed placement,
/// or a prism build error.
pub fn schmidt_pechan(catalogue: &MaterialLibrary, width_mm: f64) -> Result<(PrismAssembly, f64)> {
    let w = positive_size(width_mm, "Schmidt-Pechan prism")?;
    let glass = glass(catalogue, "N-BK7")?;
    let extrude = 0.8 * w;
    let first = build_pechan(catalogue, w, extrude, "schmidt-pechan.first")?;
    let (_, q0, d1, pechan_path) = pechan_geometry(w);

    // The roof prism: entrance face perpendicular to the incoming 45° beam,
    // exit face perpendicular to +y, hypotenuse (roofed) along the 112.5°
    // direction. Its local section is translated so the central ray meets the
    // ridge at `s_r` mm past the Pechan exit point.
    let yt = 1.028 * w;
    let v0 = (0.0, 0.0);
    let v1 = (yt, yt);
    let v2 = (-(std::f64::consts::SQRT_2 - 1.0) * yt, yt);
    let hyp_mid = ((v0.0 + v2.0) / 2.0, (v0.1 + v2.1) / 2.0);
    let hyp_edge = unit(sub(v0, v2));
    let hyp_outward = (hyp_edge.1, -hyp_edge.0);
    let ridge_local = add(hyp_mid, mul(hyp_outward, extrude / 2.0));
    let s_r = 1.2 * w;
    let ridge_point = add(q0, mul(d1, s_r));
    let offset = sub(ridge_point, ridge_local);
    let g = [add(v0, offset), add(v1, offset), add(v2, offset)];
    let second_section = PrismSection::new(g.to_vec())?;
    let second = RoofPrismBuilder::new(glass.clone(), Arc::new(Vacuum), second_section)
        .roof(2, 90.0)?
        .length_mm(extrude)?
        .role(0, RoofedFace::Entrance)?
        .role(1, RoofedFace::Exit)?
        .named("schmidt-pechan.second")
        .build()?;

    // Glass path: the Pechan prism's central ray runs w/2 + w/2 + w/4; the roof
    // prism's runs from its entrance face to the ridge point, then to the exit
    // face along +y.
    let entrance_dir = (std::f64::consts::FRAC_1_SQRT_2, std::f64::consts::FRAC_1_SQRT_2);
    let entry = line_isect(q0, d1, g[0], entrance_dir).ok_or_else(|| {
        Error::InvalidParameter("the Schmidt-Pechan mean ray misses the roof prism entrance face".to_string())
    })?;
    let path = pechan_path + len(sub(ridge_point, entry)) + (g[1].1 - ridge_point.1);
    Ok((
        merge_prism_and_roof("schmidt-pechan.first", first, "schmidt-pechan.second", second)?,
        path,
    ))
}

/// An Abbe–König erector of pentaprism face `size_mm`: a pentaprism bends the
/// beam 90° by two reflections, and a roof prism bends it back parallel, erect
/// in both axes. The returned glass path is the central ray's path through both
/// prisms, in mm.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive size or a failed placement,
/// or a prism build error.
pub fn abbe_koenig(catalogue: &MaterialLibrary, size_mm: f64) -> Result<(PrismAssembly, f64)> {
    let l1 = positive_size(size_mm, "Abbe-König prism")?;
    let glass = glass(catalogue, "N-BK7")?;
    let extrude = 0.8 * l1;
    let first = PrismBuilder::pentaprism(glass.clone(), Arc::new(Vacuum), l1)?
        .length_mm(extrude)?
        .named("abbe-koenig.first")
        .build()?;

    // The roof prism: entrance face perpendicular to −x, exit face
    // perpendicular to +y, hypotenuse along the 45° direction, roofed. It sits
    // `gap` beyond the pentaprism's exit face, centred on the central ray.
    let l2 = 0.85 * l1;
    let gap = 0.15 * l1;
    let y_off = l1 / 2.0 - l2 / 2.0;
    let t2 = (-gap - l2, y_off);
    let g = [add((l2, 0.0), t2), add((l2, l2), t2), add((0.0, l2), t2)];
    let second_section = PrismSection::new(g.to_vec())?;
    let second = RoofPrismBuilder::new(glass, Arc::new(Vacuum), second_section)
        .roof(2, 90.0)?
        .length_mm(extrude)?
        .role(0, RoofedFace::Entrance)?
        .role(1, RoofedFace::Exit)?
        .named("abbe-koenig.second")
        .build()?;

    // Glass path of the central ray, by exact segment intersections in the
    // section plane: pentaprism (two reflections) then roof prism (in‑plane:
    // one reflection at the ridge).
    let (s22, c22) = (22.5_f64.to_radians().sin(), 22.5_f64.to_radians().cos());
    let v1 = (l1, 0.0);
    let v2 = (l1 * (1.0 + s22), l1 * c22);
    let v3 = (l1 * c22, l1 * (1.0 + s22));
    let v4 = (0.0, l1);
    let entry1 = (l1 / 2.0, 0.0);
    let hit_b = line_isect(entry1, (0.0, 1.0), v3, unit(sub(v4, v3))).ok_or_else(|| {
        Error::InvalidParameter("the Abbe-König mean ray misses the pentaprism reflectors".to_string())
    })?;
    let u_b = unit(sub(v4, v3));
    let dir_b = sub(mul(u_b, 2.0 * (u_b.1)), (0.0, 1.0));
    let hit_a = line_isect(hit_b, dir_b, v1, unit(sub(v2, v1))).ok_or_else(|| {
        Error::InvalidParameter("the Abbe-König mean ray misses the pentaprism reflectors".to_string())
    })?;
    let path1 = len(sub(hit_b, entry1)) + len(sub(hit_a, hit_b)) + len(sub((0.0, hit_a.1), hit_a));
    let entry2 = (-gap, l1 / 2.0);
    // The central 2-D path reflects at the raised ridge. The original
    // hypotenuse has the same direction but is inside the roofed solid.
    let ridge = second.ridge()[0];
    let hit_roof = line_isect(entry2, (-1.0, 0.0), (ridge.x, ridge.y), unit(sub(g[0], g[2])))
        .ok_or_else(|| Error::InvalidParameter("the Abbe-König mean ray misses the roof prism ridge".to_string()))?;
    let path2 = len(sub(hit_roof, entry2)) + (g[1].1 - hit_roof.1);
    Ok((
        merge_prism_and_roof("abbe-koenig.first", first, "abbe-koenig.second", second)?,
        path1 + path2,
    ))
}
