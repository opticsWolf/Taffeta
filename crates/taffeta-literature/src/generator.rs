//! Rebuild a parsed prescription through Taffeta's parametric lens generators when it fits.
//!
//! The match is deliberately strict: the generator is selected only after its built geometry,
//! gaps and media reproduce the parsed prescription. A design that does not fit falls back to the
//! parsed rows unchanged. The original surface apertures, stop role, coatings-for-findings and
//! trailing image plane are then transplanted onto the generated rows, so switching to a
//! generator never changes the manufactured prescription or the source's annotations.

use std::sync::Arc;

use serde_json::{Value, json};
use taffeta::lenses::{
    Achromat, AchromatSpec, AirSpacedDoublet, AirSpacedDoubletSpec, Apochromat, ApochromatCoupling, ApochromatSpec,
    AsphericSinglet, AsphericSingletSpec, MirrorSpec, Singlet, SingletSpec, mirror_row,
};
use taffeta_core::InteractionKind;
use taffeta_core::geometry::RadialProfile;
use taffeta_core::material::{Material, MaterialLibrary, lines};
use taffeta_seq::builder::SystemBuilder;
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::{SeqSurface, SequentialSystem, SurfaceRole};

/// Which generator rebuilt a design, and the parameters it was given.
#[derive(Debug, Clone)]
pub struct GeneratorInfo {
    /// Stable generator name, e.g. `Singlet` or `Achromat`.
    pub name: String,
    /// JSON object of generator parameters for the index.
    pub detail: Value,
}

/// A parsed prescription rebuilt by a generator.
#[derive(Debug, Clone)]
pub struct GeneratedMatch {
    /// Which generator and its parameters.
    pub generator: GeneratorInfo,
    /// The generated system, with the source's stop/apertures/image row restored.
    pub system: SequentialSystem,
}

#[derive(Debug, Clone)]
struct Layout {
    rows: Vec<LayoutRow>,
}

#[derive(Debug, Clone)]
struct LayoutRow {
    non_air_key: Option<String>,
    material_name: Option<String>,
    is_air: bool,
}

fn is_air(material: &Arc<dyn Material>) -> bool {
    let name = material.name();
    if name.eq_ignore_ascii_case("vacuum") || name.eq_ignore_ascii_case("air") {
        return true;
    }
    let d = material.n(lines::D);
    let f = material.n(lines::F);
    let c = material.n(lines::C);
    (d - 1.0).abs() < 1e-12 && (f - 1.0).abs() < 1e-12 && (c - 1.0).abs() < 1e-12
}

/// Try to rebuild a parsed sequential system through one of the lens generators.
///
/// Returns `None` when no generator reproduces the parsed prescription within tolerance, or when
/// the system uses features outside the generators' stack model (coordinate breaks, dummies,
/// gratings, odd aspheres, absorbing or thin-lens interactions).
#[must_use]
pub fn try_generate(system: &SequentialSystem, catalogue: &MaterialLibrary) -> Option<GeneratedMatch> {
    let len = system.surfaces.len();
    if len == 0 {
        return None;
    }
    let mut non_image_len = len;
    for (index, row) in system.surfaces.iter().enumerate() {
        match row.role {
            SurfaceRole::Image => {
                if index != len - 1 {
                    return None;
                }
                non_image_len = len - 1;
            }
            SurfaceRole::Dummy => return None,
            SurfaceRole::Normal | SurfaceRole::Stop => {}
        }
        if row.break_before.is_some() || row.local_break.is_some() {
            return None;
        }
        if row.surface.coating.is_some() {
            // A coating does not change the generated geometry and is restored below; it is fine.
        }
    }
    if non_image_len == 0 {
        return None;
    }
    let rows = &system.surfaces[..non_image_len];

    let mut temp = MaterialLibrary::new();
    let mut layout_rows = Vec::with_capacity(rows.len());
    for (index, row) in rows.iter().enumerate() {
        let kind = row.surface.interaction.kind();
        if !matches!(kind, InteractionKind::Refract | InteractionKind::Reflect) {
            return None;
        }
        let air = is_air(&row.medium_after);
        let key = if air {
            None
        } else {
            let key = format!("g{index}");
            temp.insert_as_in("literature", &key, Arc::clone(&row.medium_after));
            Some(key)
        };
        layout_rows.push(LayoutRow {
            non_air_key: key,
            material_name: (!air).then(|| row.medium_after.name().to_string()),
            is_air: air,
        });
    }
    let layout = Layout { rows: layout_rows };
    let _ = catalogue;

    // A single reflective conic surface is a mirror generator candidate.
    if non_image_len == 1 && rows[0].surface.interaction.kind() == InteractionKind::Reflect && layout.rows[0].is_air {
        let candidate = try_mirror(system, non_image_len, rows)?;
        if let Some(candidate) = candidate {
            return Some(candidate);
        }
    }
    if rows
        .iter()
        .any(|row| row.surface.interaction.kind() != InteractionKind::Refract)
    {
        return None;
    }
    if rows.iter().any(|row| row.role == SurfaceRole::Dummy) {
        return None;
    }

    match non_image_len {
        2 => try_two_surface(system, non_image_len, rows, &layout, &temp),
        3 => try_cemented_doublet(system, non_image_len, rows, &layout, &temp),
        4 => try_four_surface(system, non_image_len, rows, &layout, &temp),
        6 => try_apochromat_air_or_oil(system, non_image_len, rows, &layout, &temp),
        _ => None,
    }
}

fn try_two_surface(
    original: &SequentialSystem,
    non_image_len: usize,
    rows: &[SeqSurface],
    layout: &Layout,
    temp: &MaterialLibrary,
) -> Option<GeneratedMatch> {
    if layout.rows[0].is_air || !layout.rows[1].is_air {
        return None;
    }
    let front_profile = rows[0].surface.geometry.radial_profile()?;
    let back_profile = rows[1].surface.geometry.radial_profile()?;
    let front = normalize_profile(front_profile);
    let back = normalize_profile(back_profile);
    let (front_curvature, front_conic, front_even) = match &front {
        NormProfile::Conic { curvature, conic } => (*curvature, *conic, Vec::<f64>::new()),
        NormProfile::Asphere {
            curvature,
            conic,
            even,
            odd,
        } => {
            if !odd.is_empty() {
                return None;
            }
            (*curvature, *conic, even.clone())
        }
    };
    let (back_curvature, back_conic, back_even) = match &back {
        NormProfile::Conic { curvature, conic } => (*curvature, *conic, Vec::<f64>::new()),
        NormProfile::Asphere {
            curvature,
            conic,
            even,
            odd,
        } => {
            if !odd.is_empty() || !even.is_empty() {
                return None;
            }
            (*curvature, *conic, Vec::<f64>::new())
        }
    };
    if !back_even.is_empty() {
        return None;
    }
    if back_conic.abs() > 1e-12 {
        return None;
    }
    let thickness = rows[0].thickness_mm;
    if !(thickness.is_finite() && thickness > 0.0) {
        return None;
    }
    let glass = layout.rows[0].non_air_key.clone()?;
    let glass_name = layout.rows[0].material_name.clone().unwrap_or_else(|| glass.clone());
    let bending = bending(front_curvature, back_curvature)?;
    let efl = efl_at_d(original)?;

    if front_even.is_empty() && front_conic.abs() <= 1e-12 {
        let spec = SingletSpec {
            focal_length_mm: efl,
            bending,
            glass: glass.clone(),
            center_thickness_mm: thickness,
            semi_diameter_mm: None,
            image_plane: false,
        };
        let singlet = Singlet::design(&spec, temp).ok()?;
        let generated = singlet.build(temp).ok()?;
        if !verify_rows(rows, &generated, non_image_len) {
            return None;
        }
        let info = GeneratorInfo {
            name: "Singlet".to_string(),
            detail: json!({
                "focal_length_mm": efl,
                "bending": bending,
                "glass": glass_name,
                "center_thickness_mm": thickness,
            }),
        };
        return Some(finish(original, generated, non_image_len, info));
    }

    // A front conic/even asphere with a spherical or flat back: AsphericSinglet.
    let spec = AsphericSingletSpec {
        focal_length_mm: efl,
        bending,
        glass: glass.clone(),
        center_thickness_mm: thickness,
        semi_diameter_mm: None,
        image_plane: false,
        conic_constant: front_conic,
        even_coefficients: front_even.clone(),
    };
    let asphere = AsphericSinglet::design(&spec, temp).ok()?;
    let generated = asphere.build(temp).ok()?;
    if !verify_rows(rows, &generated, non_image_len) {
        return None;
    }
    let info = GeneratorInfo {
        name: "AsphericSinglet".to_string(),
        detail: json!({
            "focal_length_mm": efl,
            "bending": bending,
            "glass": glass_name,
            "center_thickness_mm": thickness,
            "conic_constant": front_conic,
            "even_coefficients_mm": front_even,
        }),
    };
    Some(finish(original, generated, non_image_len, info))
}

fn try_cemented_doublet(
    original: &SequentialSystem,
    non_image_len: usize,
    rows: &[SeqSurface],
    layout: &Layout,
    temp: &MaterialLibrary,
) -> Option<GeneratedMatch> {
    if layout.rows[0].is_air || layout.rows[1].is_air || !layout.rows[2].is_air {
        return None;
    }
    let curvatures = plain_conic_curvatures(rows)?;
    // The Achromat generator shapes the crown equiconvex.
    if !close_value(curvatures[0] + curvatures[1], 0.0) {
        return None;
    }
    let crown_key = layout.rows[0].non_air_key.clone()?;
    let flint_key = layout.rows[1].non_air_key.clone()?;
    let t0 = rows[0].thickness_mm;
    let t1 = rows[1].thickness_mm;
    if !(t0 > 0.0 && t1 > 0.0) {
        return None;
    }
    let efl = efl_at_d(original)?;
    let spec = AchromatSpec {
        focal_length_mm: efl,
        crown: crown_key,
        flint: flint_key,
        crown_thickness_mm: t0,
        flint_thickness_mm: t1,
        semi_diameter_mm: None,
        image_plane: false,
    };
    let design = Achromat::design(&spec, temp).ok()?;
    let generated = design.build(temp).ok()?;
    if !verify_rows(rows, &generated, non_image_len) {
        return None;
    }
    let info = GeneratorInfo {
        name: "Achromat".to_string(),
        detail: json!({
            "focal_length_mm": efl,
            "crown": layout.rows[0].material_name,
            "flint": layout.rows[1].material_name,
            "crown_thickness_mm": t0,
            "flint_thickness_mm": t1,
        }),
    };
    Some(finish(original, generated, non_image_len, info))
}

fn try_four_surface(
    original: &SequentialSystem,
    non_image_len: usize,
    rows: &[SeqSurface],
    layout: &Layout,
    temp: &MaterialLibrary,
) -> Option<GeneratedMatch> {
    if layout.rows[0].is_air || !layout.rows[1].is_air || layout.rows[2].is_air || !layout.rows[3].is_air {
        // A cemented triplet has glass after the first three rows.
        if layout.rows[0].is_air || layout.rows[1].is_air || layout.rows[2].is_air || !layout.rows[3].is_air {
            return None;
        }
        return try_cemented_triplet(original, non_image_len, rows, layout, temp);
    }
    // Air-spaced doublet first.
    let curvatures = plain_conic_curvatures(rows)?;
    if !close_value(curvatures[0] + curvatures[1], 0.0) || !close_value(curvatures[2] + curvatures[3], 0.0) {
        return None;
    }
    let crown_key = layout.rows[0].non_air_key.clone()?;
    let flint_key = layout.rows[2].non_air_key.clone()?;
    let (t0, gap, t2) = (rows[0].thickness_mm, rows[1].thickness_mm, rows[2].thickness_mm);
    if !(t0 > 0.0 && gap > 0.0 && t2 > 0.0) {
        return None;
    }
    let efl = efl_at_d(original)?;
    let spec = AirSpacedDoubletSpec {
        focal_length_mm: efl,
        crown: crown_key,
        flint: flint_key,
        crown_thickness_mm: t0,
        flint_thickness_mm: t2,
        air_gap_mm: gap,
        semi_diameter_mm: None,
        image_plane: false,
    };
    let design = AirSpacedDoublet::design(&spec, temp).ok()?;
    let generated = design.build(temp).ok()?;
    if !verify_rows(rows, &generated, non_image_len) {
        return None;
    }
    let info = GeneratorInfo {
        name: "AirSpacedDoublet".to_string(),
        detail: json!({
            "focal_length_mm": efl,
            "crown": layout.rows[0].material_name,
            "flint": layout.rows[2].material_name,
            "crown_thickness_mm": t0,
            "flint_thickness_mm": t2,
            "air_gap_mm": gap,
        }),
    };
    Some(finish(original, generated, non_image_len, info))
}

fn try_cemented_triplet(
    original: &SequentialSystem,
    non_image_len: usize,
    rows: &[SeqSurface],
    layout: &Layout,
    temp: &MaterialLibrary,
) -> Option<GeneratedMatch> {
    let _ = plain_conic_curvatures(rows)?;
    let keys = [
        layout.rows[0].non_air_key.clone()?,
        layout.rows[1].non_air_key.clone()?,
        layout.rows[2].non_air_key.clone()?,
    ];
    let thicknesses = [rows[0].thickness_mm, rows[1].thickness_mm, rows[2].thickness_mm];
    if thicknesses.iter().any(|t| !(t.is_finite() && *t > 0.0)) {
        return None;
    }
    let efl = efl_at_d(original)?;
    let spec = ApochromatSpec {
        focal_length_mm: efl,
        glasses: keys,
        thicknesses_mm: thicknesses,
        air_gap_mm: 0.0,
        coupling: ApochromatCoupling::Cemented,
        oil_index: 1.515,
        semi_diameter_mm: None,
        image_plane: false,
    };
    let design = Apochromat::design(&spec, temp).ok()?;
    let generated = design.build(temp).ok()?;
    if !verify_rows(rows, &generated, non_image_len) {
        return None;
    }
    let info = GeneratorInfo {
        name: "Apochromat (Cemented)".to_string(),
        detail: json!({
            "focal_length_mm": efl,
            "glasses": [
                layout.rows[0].material_name,
                layout.rows[1].material_name,
                layout.rows[2].material_name,
            ],
            "thicknesses_mm": thicknesses,
        }),
    };
    Some(finish(original, generated, non_image_len, info))
}

fn try_apochromat_air_or_oil(
    original: &SequentialSystem,
    non_image_len: usize,
    rows: &[SeqSurface],
    layout: &Layout,
    temp: &MaterialLibrary,
) -> Option<GeneratedMatch> {
    let glass_indices = [0usize, 2, 4];
    if glass_indices.iter().any(|&index| layout.rows[index].is_air) {
        return None;
    }
    if !layout.rows[5].is_air {
        return None;
    }
    let curvatures = plain_conic_curvatures(rows)?;
    for element in 0..3 {
        if !close_value(curvatures[element * 2] + curvatures[element * 2 + 1], 0.0) {
            return None;
        }
    }
    let thicknesses = [rows[0].thickness_mm, rows[2].thickness_mm, rows[4].thickness_mm];
    let gaps = [rows[1].thickness_mm, rows[3].thickness_mm];
    if thicknesses.iter().any(|t| !(t.is_finite() && *t > 0.0)) {
        return None;
    }
    if gaps.iter().any(|t| !(t.is_finite() && *t > 0.0)) || !close_value(gaps[0], gaps[1]) {
        return None;
    }
    let both_air = layout.rows[1].is_air && layout.rows[3].is_air;
    let (coupling, oil_index) = if both_air {
        (ApochromatCoupling::AirSpaced, 1.515)
    } else if !layout.rows[1].is_air && !layout.rows[3].is_air {
        let first = &rows[1].medium_after;
        let second = &rows[3].medium_after;
        let n_d = first.n(lines::D);
        let n_f = first.n(lines::F);
        let n_c = first.n(lines::C);
        if !(n_d.is_finite() && n_d > 1.0)
            || !close_value(n_d, second.n(lines::D))
            || !close_value(n_f, n_d)
            || !close_value(n_c, n_d)
        {
            return None;
        }
        (ApochromatCoupling::OilCoupled, n_d)
    } else {
        return None;
    };
    let keys = [
        layout.rows[0].non_air_key.clone()?,
        layout.rows[2].non_air_key.clone()?,
        layout.rows[4].non_air_key.clone()?,
    ];
    let efl = efl_at_d(original)?;
    let spec = ApochromatSpec {
        focal_length_mm: efl,
        glasses: keys,
        thicknesses_mm: thicknesses,
        air_gap_mm: gaps[0],
        coupling,
        oil_index,
        semi_diameter_mm: None,
        image_plane: false,
    };
    let design = Apochromat::design(&spec, temp).ok()?;
    let generated = design.build(temp).ok()?;
    if !verify_rows(rows, &generated, non_image_len) {
        return None;
    }
    let name = match coupling {
        ApochromatCoupling::AirSpaced => "Apochromat (AirSpaced)",
        ApochromatCoupling::OilCoupled => "Apochromat (OilCoupled)",
        ApochromatCoupling::Cemented => "Apochromat (Cemented)",
    };
    let info = GeneratorInfo {
        name: name.to_string(),
        detail: json!({
            "focal_length_mm": efl,
            "glasses": [
                layout.rows[0].material_name,
                layout.rows[2].material_name,
                layout.rows[4].material_name,
            ],
            "thicknesses_mm": thicknesses,
            "air_gap_mm": gaps[0],
            "oil_index": oil_index,
        }),
    };
    Some(finish(original, generated, non_image_len, info))
}

fn try_mirror(
    original: &SequentialSystem,
    non_image_len: usize,
    rows: &[SeqSurface],
) -> Option<Option<GeneratedMatch>> {
    let profile = normalize_profile(rows[0].surface.geometry.radial_profile()?);
    let (curvature, conic) = match profile {
        NormProfile::Conic { curvature, conic } => (curvature, conic),
        NormProfile::Asphere { .. } => return Some(None),
    };
    if curvature.abs() < 1e-15 {
        return Some(None);
    }
    let focal_length = -0.5 / curvature;
    let spec = MirrorSpec::new(focal_length).ok()?.conic_constant(conic);
    let row = mirror_row(&spec).ok()?;
    let generated = SystemBuilder::new().row(row).build(&MaterialLibrary::new()).ok()?;
    if !verify_rows(rows, &generated, non_image_len) {
        return Some(None);
    }
    let info = GeneratorInfo {
        name: "Mirror".to_string(),
        detail: json!({
            "focal_length_mm": focal_length,
            "conic_constant": conic,
        }),
    };
    Some(Some(finish(original, generated, non_image_len, info)))
}

/// Plain spherical curvatures of every row: no conic constants (`k != 0`), aspheres or other shapes.
fn plain_conic_curvatures(rows: &[SeqSurface]) -> Option<Vec<f64>> {
    let mut out = Vec::with_capacity(rows.len());
    for row in rows {
        let profile = normalize_profile(row.surface.geometry.radial_profile()?);
        match profile {
            NormProfile::Conic { curvature, conic } if conic.abs() <= 1e-12 => out.push(curvature),
            NormProfile::Conic { .. } | NormProfile::Asphere { .. } => return None,
        }
    }
    Some(out)
}

fn bending(front_curvature: f64, back_curvature: f64) -> Option<f64> {
    let denominator = front_curvature - back_curvature;
    if denominator.abs() < 1e-15 {
        return None;
    }
    let bending = (front_curvature + back_curvature) / denominator;
    bending.is_finite().then_some(bending)
}

fn efl_at_d(system: &SequentialSystem) -> Option<f64> {
    efl_at(system, lines::D)
}

/// Paraxial focal length in mm.
pub(crate) fn efl_at(system: &SequentialSystem, wavelength_nm: f64) -> Option<f64> {
    let resolved = system.resolve().ok()?;
    let paraxial = ParaxialSystem::new(&resolved, wavelength_nm).ok()?;
    paraxial.efl().filter(|efl| efl.is_finite() && efl.abs() > 1e-12)
}

#[derive(Debug, Clone)]
enum NormProfile {
    Conic {
        curvature: f64,
        conic: f64,
    },
    Asphere {
        curvature: f64,
        conic: f64,
        even: Vec<f64>,
        odd: Vec<f64>,
    },
}

fn trim(mut values: Vec<f64>) -> Vec<f64> {
    while values.last().is_some_and(|value| *value == 0.0) {
        values.pop();
    }
    values
}

fn normalize_profile(profile: RadialProfile<'_>) -> NormProfile {
    match profile {
        RadialProfile::Conic(conic) => NormProfile::Conic {
            curvature: conic.curvature,
            conic: conic.conic_constant,
        },
        RadialProfile::Asphere(asphere) => {
            let even = trim(asphere.even_coefficients.clone());
            let odd = trim(asphere.odd_coefficients.clone());
            if even.is_empty() && odd.is_empty() {
                NormProfile::Conic {
                    curvature: asphere.curvature,
                    conic: asphere.conic_constant,
                }
            } else {
                NormProfile::Asphere {
                    curvature: asphere.curvature,
                    conic: asphere.conic_constant,
                    even,
                    odd,
                }
            }
        }
    }
}

fn close_value(a: f64, b: f64) -> bool {
    let scale = a.abs().max(b.abs()).max(1e-9);
    (a - b).abs() <= 1e-7 * scale + 1e-12
}

fn profiles_match(a: &NormProfile, b: &NormProfile) -> bool {
    match (a, b) {
        (
            NormProfile::Conic {
                curvature: ac,
                conic: ak,
            },
            NormProfile::Conic {
                curvature: bc,
                conic: bk,
            },
        ) => close_value(*ac, *bc) && close_value(*ak, *bk),
        (
            NormProfile::Asphere {
                curvature: ac,
                conic: ak,
                even: ae,
                odd: ao,
            },
            NormProfile::Asphere {
                curvature: bc,
                conic: bk,
                even: be,
                odd: bo,
            },
        ) => {
            close_value(*ac, *bc)
                && close_value(*ak, *bk)
                && ae.len() == be.len()
                && ae.iter().zip(be).all(|(x, y)| close_value(*x, *y))
                && ao.len() == bo.len()
                && ao.iter().zip(bo).all(|(x, y)| close_value(*x, *y))
        }
        _ => false,
    }
}

fn verify_rows(original: &[SeqSurface], generated: &SequentialSystem, non_image_len: usize) -> bool {
    if generated.surfaces.len() != non_image_len {
        return false;
    }
    for (index, (original_row, generated_row)) in original.iter().zip(&generated.surfaces).enumerate() {
        let (Some(orig_profile), Some(gen_profile)) = (
            original_row.surface.geometry.radial_profile(),
            generated_row.surface.geometry.radial_profile(),
        ) else {
            return false;
        };
        let orig_profile = normalize_profile(orig_profile);
        let gen_profile = normalize_profile(gen_profile);
        if !profiles_match(&orig_profile, &gen_profile) {
            return false;
        }
        if index + 1 < non_image_len && !close_value(original_row.thickness_mm, generated_row.thickness_mm) {
            return false;
        }
        if original_row.surface.interaction.kind() != generated_row.surface.interaction.kind() {
            return false;
        }
    }
    true
}

fn finish(
    original: &SequentialSystem,
    mut generated: SequentialSystem,
    non_image_len: usize,
    generator: GeneratorInfo,
) -> GeneratedMatch {
    generated.object = Arc::clone(&original.object);
    generated.conjugate = original.conjugate;
    for (original_row, generated_row) in original.surfaces[..non_image_len]
        .iter()
        .zip(generated.surfaces.iter_mut())
    {
        generated_row.role = original_row.role;
        generated_row.clear_aperture = original_row.clear_aperture;
        generated_row.thickness_mm = original_row.thickness_mm;
        generated_row.medium_after = Arc::clone(&original_row.medium_after);
        generated_row.break_before = original_row.break_before;
        generated_row.local_break = original_row.local_break;
        generated_row.surface.aperture = original_row.surface.aperture.clone();
        generated_row.surface.coating = original_row.surface.coating.clone();
    }
    for row in original.surfaces.iter().skip(non_image_len) {
        generated.surfaces.push(row.clone());
    }
    GeneratedMatch {
        generator,
        system: generated,
    }
}

/// A description of the generator match for tests/diagnostics: the material name -> key map is not
/// public, so this reports only the chosen generator's JSON detail.
#[must_use]
pub fn describe_match(found: &GeneratedMatch) -> String {
    format!("{} {}", found.generator.name, found.generator.detail)
}
