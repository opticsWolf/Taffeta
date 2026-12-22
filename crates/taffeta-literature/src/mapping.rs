//! Dispersion-checked mapping of source glass identifiers to loaded catalogues.
//!
//! Some source collections carry their own material tables whose identifiers
//! include a vendor prefix (`HIKARI_J-FKH1`, `OHARA_S-BSL7`, `CDGM_H-ZK9B`, …)
//! while the loaded catalogues register the manufacturer's glass name alone
//! (`J-FKH1`, `S-BSL7`, `H-ZK9B`). A name is only mapped when:
//!
//! 1. a known vendor prefix is stripped, or the source spells a catalogue name
//!    exactly;
//! 2. every loaded candidate with that exact spelling is considered; and
//! 3. the source dispersion agrees with the candidate over the comparison span
//!    to better than `2×10⁻⁵` in refractive index at every sample, either as
//!    written (`raw`) or divided by dry-air index (`air-scaled`).
//!
//! The comparison span is `400–1000 nm` intersected with the source material's
//! declared validity band, on a 10 nm grid plus the helium d line. A source
//! whose validity leaves less than one 10 nm comparison step is not mapped:
//! there is not enough spectral information to check dispersion (for example a
//! constant index quoted around a single design wavelength).
//!
//! Placeholders (`___BLANK`, `M-*`, `MODEL_*`, `glass(...)`) are never mapped,
//! in particular not by nearest `n_d`/`V_d`. A rejected attempt stays a source
//! model under its original name and records why.

use std::sync::Arc;

use taffeta_core::material::{Environment, Material, MaterialLibrary, lines};
use taffeta_materials::air;

/// Maximum allowed absolute index difference over the comparison span.
pub(crate) const DISPERSION_TOLERANCE: f64 = 2.0e-5;

/// Comparison span, in nanometres, before clipping to a source's validity.
const SPAN_LO_NM: f64 = 400.0;
const SPAN_HI_NM: f64 = 1000.0;
const SPAN_STEP_NM: f64 = 10.0;

/// Known source vendor prefixes and the catalogue scopes that can hold the
/// stripped name. Longer prefixes come before any prefix they start with.
const VENDOR_SCOPES: &[(&str, &[&str])] = &[
    ("CDGM_", &["CDGM_Opt", "Cdgm"]),
    ("NIKON_HIKARI_", &["NIKON_HIKARI_Opt"]),
    ("HIKARI_", &["NIKON_HIKARI_Opt", "Hikari"]),
    ("NIKON_", &["NIKON_HIKARI_Opt"]),
    ("OHARA_", &["OHARA_Opt", "OHARA_OptExt", "Ohara"]),
    ("SCHOTT_", &["Schott_Opt", "Schott"]),
    ("HOYA_", &["HOYA_Opt", "Hoya"]),
    ("SUMITA_", &["Sumita_Opt", "Sumita"]),
    ("NHG_", &["NHG_Opt"]),
];

fn is_placeholder(name: &str) -> bool {
    let lower = name.to_ascii_lowercase();
    lower.starts_with("___blank")
        || lower.starts_with("m-")
        || lower.starts_with("model_")
        || lower.starts_with("glass(")
}

fn strip_vendor_prefix(name: &str) -> Option<(&'static [&'static str], &str)> {
    VENDOR_SCOPES.iter().find_map(|(prefix, scopes)| {
        if name.len() >= prefix.len() && name[..prefix.len()].eq_ignore_ascii_case(prefix) {
            let rest = &name[prefix.len()..];
            (!rest.is_empty()).then_some((*scopes, rest))
        } else {
            None
        }
    })
}

/// Which refractive-index basis matched.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Basis {
    /// Compare the source model's index as returned.
    Raw,
    /// Compare `source / n_air` against the catalogue, where `n_air` is the
    /// dry-air index at 20 °C and 101 325 Pa from [`taffeta_materials::air`].
    AirScaled,
}

impl Basis {
    fn label(self) -> &'static str {
        match self {
            Self::Raw => "raw",
            Self::AirScaled => "air-scaled",
        }
    }
}

/// Samples over `lo..=hi`: a 10 nm grid, the upper endpoint when it is not on
/// the grid, and the helium d line when it lies inside the span.
fn sample_wavelengths(lo: f64, hi: f64) -> Vec<f64> {
    let mut samples = Vec::new();
    let mut wavelength_nm = lo;
    while wavelength_nm <= hi + 1e-9 {
        samples.push(wavelength_nm);
        wavelength_nm += SPAN_STEP_NM;
    }
    if let Some(&last) = samples.last()
        && hi - last > 1e-9
    {
        samples.push(hi);
    }
    if lo <= lines::D && lines::D <= hi && !samples.iter().any(|&sample| (sample - lines::D).abs() < 1e-9) {
        samples.push(lines::D);
    }
    samples
}

/// Largest absolute index difference between `source` and `candidate` over
/// `span`, evaluated on the requested basis, or `None` if either curve is
/// undefined at any sample.
fn max_delta_n(source: &dyn Material, candidate: &dyn Material, span: (f64, f64), basis: Basis) -> Option<f64> {
    let mut max: f64 = 0.0;
    for wavelength_nm in sample_wavelengths(span.0, span.1) {
        let mut a = source.n(wavelength_nm);
        let b = candidate.n(wavelength_nm);
        if !(a.is_finite() && b.is_finite()) {
            return None;
        }
        if basis == Basis::AirScaled {
            let air_index = air::air_index(wavelength_nm, &Environment::GLASS_REFERENCE);
            if !(air_index.is_finite() && air_index > 0.0) {
                return None;
            }
            a /= air_index;
        }
        max = max.max((a - b).abs());
    }
    Some(max)
}

fn choose_basis(raw: Option<f64>, air_scaled: Option<f64>) -> (Option<f64>, Option<Basis>) {
    match (raw, air_scaled) {
        (Some(raw), Some(air_scaled)) if air_scaled < raw => (Some(air_scaled), Some(Basis::AirScaled)),
        (Some(raw), _) => (Some(raw), Some(Basis::Raw)),
        (None, Some(air_scaled)) => (Some(air_scaled), Some(Basis::AirScaled)),
        (None, None) => (None, None),
    }
}

struct Best<'a> {
    catalogue: &'a str,
    name: &'a str,
    material: &'a Arc<dyn Material>,
    max_delta: Option<f64>,
    basis: Option<Basis>,
}

fn is_better(candidate: Option<f64>, current: Option<f64>) -> bool {
    match (candidate, current) {
        (Some(candidate), Some(current)) => candidate < current,
        (Some(_), None) => true,
        _ => false,
    }
}

fn is_tie(candidate: Option<f64>, current: Option<f64>) -> bool {
    matches!((candidate, current), (Some(candidate), Some(current)) if candidate == current)
}

fn format_number(value: f64) -> String {
    if (value - value.round()).abs() < 1e-9 {
        format!("{value:.0}")
    } else {
        format!("{value:.3}")
    }
}

fn format_span(span: (f64, f64)) -> String {
    format!("{}–{}", format_number(span.0), format_number(span.1))
}

fn selection_reason(candidate_count: usize, tied_best: usize) -> String {
    if candidate_count <= 1 {
        "only exact-name candidate".to_string()
    } else if tied_best > 0 {
        format!(
            "selected from {candidate_count} exact-name candidates by smallest max |dn| \
             ({tied_best} tied; earliest loaded catalogue kept)"
        )
    } else {
        format!("selected from {candidate_count} exact-name candidates by smallest max |dn|")
    }
}

struct Candidate<'a> {
    catalogue: &'a str,
    name: &'a str,
    material: &'a Arc<dyn Material>,
}

struct Selection<'a> {
    best: Best<'a>,
    candidate_count: usize,
    tied_best: usize,
    span: (f64, f64),
}

fn candidate_list(candidates: &[Candidate<'_>]) -> String {
    candidates
        .iter()
        .map(|candidate| format!("`{}` in `{}`", candidate.name, candidate.catalogue))
        .collect::<Vec<_>>()
        .join(", ")
}

fn evaluate_candidates<'a>(
    id: &str,
    source: &Arc<dyn Material>,
    candidates: Vec<Candidate<'a>>,
    findings: &mut Vec<String>,
) -> Option<Selection<'a>> {
    let source_validity = source.validity_nm();
    let mut lo = SPAN_LO_NM;
    let mut hi = SPAN_HI_NM;
    if let Some((validity_lo, validity_hi)) = source_validity {
        lo = lo.max(validity_lo);
        hi = hi.min(validity_hi);
    }
    if !(lo.is_finite() && hi.is_finite() && hi - lo >= SPAN_STEP_NM - 1e-9) {
        let overlap_width = if lo.is_finite() && hi.is_finite() && hi > lo {
            hi - lo
        } else {
            0.0
        };
        let validity = match source_validity {
            Some((validity_lo, validity_hi)) => format!(
                "source validity {}–{} nm",
                format_number(validity_lo),
                format_number(validity_hi)
            ),
            None => "no source validity".to_string(),
        };
        let finding = format!(
            "glass mapping rejected: `{id}`; {validity} leaves {overlap_width:.3} nm of overlap with 400–1000 nm \
             (less than {SPAN_STEP_NM:.0} nm), so dispersion cannot be verified against exact \
             candidate(s) {}; kept as source glass",
            candidate_list(&candidates)
        );
        findings.push(finding);
        return None;
    }

    let span = (lo, hi);
    let mut best: Option<Best<'a>> = None;
    let mut tied_best = 0usize;
    for candidate in &candidates {
        let raw = max_delta_n(source.as_ref(), candidate.material.as_ref(), span, Basis::Raw);
        let air_scaled = max_delta_n(source.as_ref(), candidate.material.as_ref(), span, Basis::AirScaled);
        let (max_delta, basis) = choose_basis(raw, air_scaled);
        match best.as_mut() {
            None => {
                best = Some(Best {
                    catalogue: candidate.catalogue,
                    name: candidate.name,
                    material: candidate.material,
                    max_delta,
                    basis,
                });
                tied_best = 0;
            }
            Some(current) => {
                if is_better(max_delta, current.max_delta) {
                    *current = Best {
                        catalogue: candidate.catalogue,
                        name: candidate.name,
                        material: candidate.material,
                        max_delta,
                        basis,
                    };
                    tied_best = 0;
                } else if is_tie(max_delta, current.max_delta) {
                    tied_best += 1;
                }
            }
        }
    }
    let best = best?;
    Some(Selection {
        best,
        candidate_count: candidates.len(),
        tied_best,
        span,
    })
}

fn report_selection(id: &str, selection: Selection<'_>, findings: &mut Vec<String>) -> Option<Arc<dyn Material>> {
    let target = selection.best.name;
    let scope = selection.best.catalogue;
    let reason = selection_reason(selection.candidate_count, selection.tied_best);
    let span = format_span(selection.span);
    match selection.best.max_delta {
        Some(delta) if delta < DISPERSION_TOLERANCE => {
            let basis = selection.best.basis.map_or("undefined", Basis::label);
            findings.push(format!(
                "glass mapping accepted: `{id}` -> `{target}` in catalogue `{scope}`; \
                 max |dn| = {delta:.3e} over {span} nm (basis: {basis}; {reason})"
            ));
            Some(Arc::clone(selection.best.material))
        }
        Some(delta) => {
            let basis = selection.best.basis.map_or("undefined", Basis::label);
            findings.push(format!(
                "glass mapping rejected: `{id}` -> `{target}` in catalogue `{scope}`; \
                 max |dn| = {delta:.3e} exceeds {DISPERSION_TOLERANCE:.1e} over {span} nm \
                 (basis: {basis}; {reason}); kept as source glass"
            ));
            None
        }
        None => {
            findings.push(format!(
                "glass mapping rejected: `{id}` -> `{target}` in catalogue `{scope}`; \
                 dispersion undefined over {span} nm ({reason}); kept as source glass"
            ));
            None
        }
    }
}

/// Returns the catalogue material when `id` maps to one with matching
/// dispersion; otherwise returns `source` unchanged, keeping its original
/// name. Accepted and rejected prefixed attempts, and rejected exact-name
/// candidates, are appended to `findings`.
pub(crate) fn map_source_material(
    id: &str,
    source: &Arc<dyn Material>,
    catalogue: &MaterialLibrary,
    findings: &mut Vec<String>,
) -> Arc<dyn Material> {
    if is_placeholder(id) {
        return Arc::clone(source);
    }
    let candidates = if let Some((scopes, candidate)) = strip_vendor_prefix(id) {
        let mut candidates = Vec::new();
        for &scope in scopes {
            if let Some(resolution) = catalogue.resolve(candidate, &[scope]) {
                let entry = resolution.winner;
                candidates.push(Candidate {
                    catalogue: entry.catalogue.as_str(),
                    name: entry.name.as_str(),
                    material: &entry.value,
                });
            }
        }
        if candidates.is_empty() {
            findings.push(format!(
                "glass mapping rejected: `{id}` -> `{candidate}` has no exact entry in vendor \
                 catalogue(s) {}; kept as source glass",
                scopes.join(", ")
            ));
            return Arc::clone(source);
        }
        candidates
    } else {
        // No vendor prefix: look for exact/folded same-spelling catalogue
        // entries only. There is intentionally no nearest-index search.
        let matches = catalogue.matches(id);
        if matches.is_empty() {
            return Arc::clone(source);
        }
        matches
            .into_iter()
            .map(|entry| Candidate {
                catalogue: entry.catalogue.as_str(),
                name: entry.name.as_str(),
                material: &entry.value,
            })
            .collect()
    };
    match evaluate_candidates(id, source, candidates, findings) {
        Some(selection) => report_selection(id, selection, findings).unwrap_or_else(|| Arc::clone(source)),
        None => Arc::clone(source),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use taffeta_core::fresnel::Index;
    use taffeta_core::material::Constant;

    #[derive(Debug)]
    struct AirTimes {
        inner: Arc<dyn Material>,
        validity_nm: Option<(f64, f64)>,
    }

    impl Material for AirTimes {
        fn nk(&self, wavelength_nm: f64) -> Index {
            let index = self.inner.nk(wavelength_nm);
            let air_index = air::air_index(wavelength_nm, &Environment::GLASS_REFERENCE);
            Index::new(index.re * air_index, index.im * air_index)
        }

        fn name(&self) -> &str {
            self.inner.name()
        }

        fn validity_nm(&self) -> Option<(f64, f64)> {
            self.validity_nm
        }
    }

    #[derive(Debug)]
    struct Windowed {
        validity_nm: (f64, f64),
        inside: f64,
        outside: f64,
        name: &'static str,
    }

    impl Material for Windowed {
        fn nk(&self, wavelength_nm: f64) -> Index {
            let n = if (self.validity_nm.0..=self.validity_nm.1).contains(&wavelength_nm) {
                self.inside
            } else {
                self.outside
            };
            Index::new(n, 0.0)
        }

        fn name(&self) -> &str {
            self.name
        }

        fn validity_nm(&self) -> Option<(f64, f64)> {
            Some(self.validity_nm)
        }
    }

    #[test]
    fn vendor_prefix_maps_when_dispersion_matches() {
        let mut library = MaterialLibrary::new();
        let glass: Arc<dyn Material> = Arc::new(Constant::real("J-TEST", 1.5));
        library.insert_in("NIKON_HIKARI_Opt", Arc::clone(&glass));
        let source: Arc<dyn Material> = Arc::new(Constant::real("HIKARI_J-TEST", 1.5));
        let mut findings = Vec::new();
        let mapped = map_source_material("HIKARI_J-TEST", &source, &library, &mut findings);
        assert!(Arc::ptr_eq(&mapped, &glass));
        assert_eq!(findings.len(), 1);
        assert!(findings[0].contains("accepted"), "{findings:?}");
        assert!(findings[0].contains("max |dn| = 0.000e0"), "{findings:?}");
        assert!(findings[0].contains("basis: raw"), "{findings:?}");
    }

    #[test]
    fn vendor_prefix_is_rejected_when_dispersion_differs() {
        let mut library = MaterialLibrary::new();
        let glass: Arc<dyn Material> = Arc::new(Constant::real("J-TEST", 1.5));
        library.insert_in("NIKON_HIKARI_Opt", glass);
        let source: Arc<dyn Material> = Arc::new(Constant::real("HIKARI_J-TEST", 1.6));
        let mut findings = Vec::new();
        let kept = map_source_material("HIKARI_J-TEST", &source, &library, &mut findings);
        assert!(Arc::ptr_eq(&kept, &source));
        assert_eq!(findings.len(), 1);
        assert!(findings[0].contains("rejected"), "{findings:?}");
        assert!(findings[0].contains("max |dn| ="), "{findings:?}");
        assert!(findings[0].contains("exceeds 2.0e-5"), "{findings:?}");
        assert!(findings[0].contains("basis: air-scaled"), "{findings:?}");
    }

    #[test]
    fn placeholders_are_never_mapped_even_for_an_exact_name() {
        let mut library = MaterialLibrary::new();
        let exact: Arc<dyn Material> = Arc::new(Constant::real("M-1.5", 1.5));
        library.insert_in("vendor", Arc::clone(&exact));
        let source: Arc<dyn Material> = Arc::new(Constant::real("M-1.5", 1.5));
        let mut findings = Vec::new();
        let kept = map_source_material("M-1.5", &source, &library, &mut findings);
        assert!(Arc::ptr_eq(&kept, &source));
        assert!(!Arc::ptr_eq(&kept, &exact));
        assert!(findings.is_empty(), "{findings:?}");
    }

    #[test]
    fn exact_name_candidates_are_compared_across_all_loaded_catalogues() {
        let mut library = MaterialLibrary::new();
        let wrong: Arc<dyn Material> = Arc::new(Constant::real("X", 1.7));
        let right: Arc<dyn Material> = Arc::new(Constant::real("X", 1.5));
        library.insert_in("first", Arc::clone(&wrong));
        library.insert_in("second", Arc::clone(&right));
        let source: Arc<dyn Material> = Arc::new(Constant::real("X", 1.5));
        let mut findings = Vec::new();
        let mapped = map_source_material("X", &source, &library, &mut findings);
        assert!(Arc::ptr_eq(&mapped, &right));
        assert_eq!(findings.len(), 1);
        let finding = &findings[0];
        assert!(finding.contains("accepted"), "{finding}");
        assert!(finding.contains("catalogue `second`"), "{finding}");
        assert!(finding.contains("selected from 2 exact-name candidates"), "{finding}");
    }

    #[test]
    fn tied_best_candidate_keeps_the_earliest_loaded_catalogue() {
        let mut library = MaterialLibrary::new();
        let first: Arc<dyn Material> = Arc::new(Constant::real("X", 1.5));
        let second: Arc<dyn Material> = Arc::new(Constant::real("X", 1.5));
        library.insert_in("first", Arc::clone(&first));
        library.insert_in("second", Arc::clone(&second));
        let source: Arc<dyn Material> = Arc::new(Constant::real("X", 1.5));
        let mut findings = Vec::new();
        let mapped = map_source_material("X", &source, &library, &mut findings);
        assert!(Arc::ptr_eq(&mapped, &first));
        assert!(findings[0].contains("catalogue `first`"), "{findings:?}");
        assert!(
            findings[0].contains("1 tied; earliest loaded catalogue kept"),
            "{findings:?}"
        );
    }

    #[test]
    fn air_scaled_source_matches_and_records_its_basis() {
        let candidate: Arc<dyn Material> = Arc::new(Constant::real("AIR-SCALED-TEST", 1.5));
        let mut library = MaterialLibrary::new();
        library.insert_in("presets", Arc::clone(&candidate));
        let source: Arc<dyn Material> = Arc::new(AirTimes {
            inner: Arc::new(Constant::real("AIR-SCALED-TEST", 1.5)),
            validity_nm: Some((486.0, 656.0)),
        });
        let mut findings = Vec::new();
        let mapped = map_source_material("AIR-SCALED-TEST", &source, &library, &mut findings);
        assert!(Arc::ptr_eq(&mapped, &candidate));
        let finding = &findings[0];
        assert!(finding.contains("accepted"), "{finding}");
        assert!(finding.contains("over 486–656 nm"), "{finding}");
        assert!(finding.contains("basis: air-scaled"), "{finding}");
    }

    #[test]
    fn declared_source_validity_clips_the_comparison_span() {
        let candidate: Arc<dyn Material> = Arc::new(Constant::real("WINDOWED", 1.5));
        let mut library = MaterialLibrary::new();
        library.insert_in("presets", Arc::clone(&candidate));
        let source: Arc<dyn Material> = Arc::new(Windowed {
            validity_nm: (486.0, 656.0),
            inside: 1.5,
            outside: 2.0,
            name: "WINDOWED",
        });
        let mut findings = Vec::new();
        let mapped = map_source_material("WINDOWED", &source, &library, &mut findings);
        assert!(Arc::ptr_eq(&mapped, &candidate));
        assert!(findings[0].contains("accepted"), "{findings:?}");
        assert!(
            findings[0].contains("max |dn| = 0.000e0 over 486–656 nm"),
            "{findings:?}"
        );
    }

    #[test]
    fn narrow_source_validity_cannot_verify_dispersion() {
        let candidate: Arc<dyn Material> = Arc::new(Constant::real("NARROW", 1.5));
        let mut library = MaterialLibrary::new();
        library.insert_in("presets", candidate);
        let source: Arc<dyn Material> = Arc::new(Windowed {
            validity_nm: (619.668611584, 620.668611584),
            inside: 1.5,
            outside: 1.5,
            name: "NARROW",
        });
        let mut findings = Vec::new();
        let kept = map_source_material("NARROW", &source, &library, &mut findings);
        assert!(Arc::ptr_eq(&kept, &source));
        assert_eq!(findings.len(), 1);
        assert!(findings[0].contains("dispersion cannot be verified"), "{findings:?}");
        assert!(findings[0].contains("kept as source glass"), "{findings:?}");
    }
}
