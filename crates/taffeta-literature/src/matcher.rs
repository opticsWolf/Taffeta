//! Non‑binding template matching: which published prescription family does a
//! parsed design most resemble, and at what scale?
//!
//! [`best_template_match`] compares a parsed system's EFL‑normalised
//! prescription (surface curvatures, inter‑surface thicknesses, glass
//! `n_d`/`V_d`, stop position) against the published templates Taffeta
//! ships as scaled catalogue builders — Tessar, Sonnar, Heliar, Cooke
//! triplet and Double Gauss — and reports the closest one with the scale
//! that recovers its focal length.
//!
//! The match is a diagnostic only. It takes the system by reference,
//! returns information, and never replaces, rewrites or filters the parsed
//! rows: a low score says "this parsed design is the 1902 Tessar at
//! ~1.5×", nothing more. (The binding rebuild path, which only accepts a
//! generator when it reproduces the parsed rows exactly, is
//! [`crate::generator::try_generate`].)

use taffeta_core::InteractionKind;
use taffeta_core::material::{MaterialLibrary, lines};
use taffeta_seq::SequentialSystem;
use taffeta_seq::SurfaceRole;
use taffeta_seq::paraxial::ParaxialSystem;

/// The closest published template for a parsed system.
#[derive(Debug, Clone, PartialEq)]
pub struct TemplateMatch {
    /// Template name, e.g. `"tessar"`.
    pub template: &'static str,
    /// RMS feature deviation from the template (dimensionless; 0 is an
    /// exact normalised match). Features are EFL‑normalised curvature and
    /// thickness, `2·Δn_d` and `ΔV_d/100` per surface.
    pub score: f64,
    /// Recovered scale: the parsed system's EFL divided by the template's
    /// EFL at its nominal build (1.5 means the same design at 1.5×).
    pub recovered_scale: f64,
}

/// Normalised features of one optical surface.
#[derive(Debug, Clone, Copy)]
struct Features {
    curvature_x_efl: f64,
    thickness_over_efl: f64,
    nd: f64,
    vd: f64,
}

/// EFL‑normalised features and stop position of a plain refractive stack,
/// or `None` when the system is outside the matcher's scope (no focal
/// length, breaks/dummies/mirrors/gratings, or no optical surfaces).
fn normalised_features(system: &SequentialSystem) -> Option<(Vec<Features>, Option<usize>)> {
    let resolved = system.resolve().ok()?;
    let efl = ParaxialSystem::new(&resolved, lines::D).ok()?.efl()?;
    if !(efl.is_finite() && efl > 0.0) {
        return None;
    }
    let mut features = Vec::new();
    let mut stop = None;
    for surface in resolved.surfaces().iter() {
        if surface.role == SurfaceRole::Image {
            continue;
        }
        let raw = &system.surfaces[surface.index];
        if surface.role == SurfaceRole::Dummy
            || raw.break_before.is_some()
            || raw.local_break.is_some()
            || surface.surface.interaction.kind() != InteractionKind::Refract
        {
            return None;
        }
        if surface.role == SurfaceRole::Stop {
            stop = Some(features.len());
        }
        let (cx, _) = surface.surface.geometry.paraxial_curvatures();
        let medium = &surface.medium_after;
        let nd = medium.n(lines::D);
        let denom = medium.n(lines::F) - medium.n(lines::C);
        let vd = if denom > 1e-12 { (nd - 1.0) / denom } else { 0.0 };
        features.push(Features {
            curvature_x_efl: cx * efl,
            thickness_over_efl: surface.thickness_mm / efl,
            nd,
            vd,
        });
    }
    if features.is_empty() {
        return None;
    }
    Some((features, stop))
}

/// RMS feature deviation between two normalised prescriptions of the same
/// surface count (the last optical thickness is excluded: it is a back
/// focal distance or a trailing gap, not part of the design's shape).
fn feature_score(a: &[Features], b: &[Features]) -> f64 {
    let last = a.len() - 1;
    let mut sum = 0.0;
    for (i, (fa, fb)) in a.iter().zip(b.iter()).enumerate() {
        let dc = fa.curvature_x_efl - fb.curvature_x_efl;
        let dt = if i < last {
            fa.thickness_over_efl - fb.thickness_over_efl
        } else {
            0.0
        };
        let dn = 2.0 * (fa.nd - fb.nd);
        let dv = (fa.vd - fb.vd) / 100.0;
        sum += dc * dc + dt * dt + dn * dn + dv * dv;
    }
    (sum / (4.0 * a.len() as f64)).sqrt()
}

/// Builds one named published template at its nominal focal length.
type TemplateBuilder = fn(&MaterialLibrary) -> taffeta::error::Result<SequentialSystem>;

/// The published templates the matcher knows, built at their nominal focal
/// lengths from `catalogue`. Templates whose glasses the catalogue cannot
/// resolve are skipped.
fn templates(catalogue: &MaterialLibrary) -> Vec<(&'static str, SequentialSystem)> {
    let builders: [(&'static str, TemplateBuilder); 5] = [
        ("tessar", |cat| taffeta::catalogue::tessar_scaled(cat, 50.0)),
        ("sonnar", |cat| taffeta::catalogue::sonnar_scaled(cat, 50.0)),
        ("heliar", |cat| taffeta::catalogue::heliar_scaled(cat, 100.0)),
        ("cooke-triplet", |cat| {
            taffeta::catalogue::cooke_triplet_scaled(cat, 50.0)
        }),
        ("double-gauss", |cat| {
            taffeta::catalogue::double_gauss_scaled(cat, 100.2)
        }),
    ];
    builders
        .into_iter()
        .filter_map(|(name, build)| build(catalogue).ok().map(|system| (name, system)))
        .collect()
}

/// Finds the published template closest to `system` in EFL‑normalised
/// prescription space, with the scale that recovers `system`'s focal
/// length from the template's nominal form.
///
/// Returns `None` when the system is outside the matcher's scope (see the
/// module docs) or no template has the same optical surface count and stop
/// position. The system is only read: matching never replaces its rows.
#[must_use]
pub fn best_template_match(system: &SequentialSystem, catalogue: &MaterialLibrary) -> Option<TemplateMatch> {
    let (features, stop) = normalised_features(system)?;
    let system_efl = ParaxialSystem::new(&system.resolve().ok()?, lines::D).ok()?.efl()?;
    let mut best: Option<TemplateMatch> = None;
    for (name, template) in templates(catalogue) {
        let Some((template_features, template_stop)) = normalised_features(&template) else {
            continue;
        };
        if template_features.len() != features.len() || template_stop != stop {
            continue;
        }
        let Some(template_efl) = template
            .resolve()
            .ok()
            .and_then(|resolved| ParaxialSystem::new(&resolved, lines::D).ok())
            .and_then(|paraxial| paraxial.efl())
        else {
            continue;
        };
        let score = feature_score(&features, &template_features);
        let candidate = TemplateMatch {
            template: name,
            score,
            recovered_scale: system_efl / template_efl,
        };
        if best.as_ref().is_none_or(|current| candidate.score < current.score) {
            best = Some(candidate);
        }
    }
    best
}

#[cfg(test)]
#[allow(clippy::expect_used, clippy::unwrap_used)]
mod tests {
    use super::*;
    use taffeta_materials::presets::presets;

    #[test]
    fn a_scaled_tessar_recovers_as_tessar_at_the_right_scale() {
        let cat = presets();
        let system = taffeta::catalogue::tessar_scaled(&cat, 75.0).expect("tessar75");
        let found = best_template_match(&system, &cat).expect("a match");
        assert_eq!(found.template, "tessar");
        assert!(found.score < 0.02, "score {}", found.score);
        assert!(
            (found.recovered_scale - 1.5).abs() < 0.05,
            "scale {}",
            found.recovered_scale
        );
    }

    #[test]
    fn each_patent_template_recovers_itself() {
        let cat = presets();
        for (name, system) in [
            ("sonnar", taffeta::catalogue::sonnar_scaled(&cat, 50.0).expect("sonnar")),
            (
                "heliar",
                taffeta::catalogue::heliar_scaled(&cat, 100.0).expect("heliar"),
            ),
            (
                "cooke-triplet",
                taffeta::catalogue::cooke_triplet_scaled(&cat, 50.0).expect("cooke"),
            ),
        ] {
            let found = best_template_match(&system, &cat).expect("a match");
            assert_eq!(found.template, name);
            assert!(found.score < 0.02, "{name} score {}", found.score);
            assert!(
                (found.recovered_scale - 1.0).abs() < 0.05,
                "{name} scale {}",
                found.recovered_scale
            );
        }
    }

    #[test]
    fn a_singlet_has_no_template_match() {
        let cat = presets();
        let system = taffeta_seq::builder::SystemBuilder::new()
            .row(
                taffeta_seq::builder::Row::new(100.0, 6.0)
                    .glass("N-BK7")
                    .semi_diameter(20.0),
            )
            .row(taffeta_seq::builder::Row::new(-100.0, 0.0).semi_diameter(20.0))
            .build(&cat)
            .expect("singlet builds");
        assert!(best_template_match(&system, &cat).is_none());
    }
}
