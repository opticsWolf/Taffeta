//! Dispersion-checked mapping of source glass identifiers to loaded catalogues.
//!
//! Some source collections carry their own material tables whose identifiers
//! include a vendor prefix (`HIKARI_J-FKH1`, `OHARA_S-BSL7`, `CDGM_H-ZK9B`, …)
//! while the loaded catalogues register the manufacturer's glass name alone
//! (`J-FKH1`, `S-BSL7`, `H-ZK9B`). A name is only mapped when:
//!
//! 1. a known vendor prefix is stripped, or the source spells a catalogue name
//!    exactly;
//! 2. the candidate exists in that vendor's catalogue (or, for an unprefixed
//!    exact name, in any loaded catalogue); and
//! 3. the two dispersion curves agree across 400–1000 nm to better than
//!    `2×10⁻⁵` in refractive index at every sample.
//!
//! Placeholders (`___BLANK`, `M-*`, `MODEL_*`, `glass(...)`) are never mapped,
//! in particular not by nearest `n_d`/`V_d`. A rejected attempt stays a source
//! model under its original name and records why.

use std::sync::Arc;

use taffeta_core::material::{Material, MaterialLibrary};

/// Maximum allowed absolute index difference over the comparison span.
pub(crate) const DISPERSION_TOLERANCE: f64 = 2.0e-5;

/// Comparison span, in nanometres.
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

/// Largest absolute index difference between two materials over 400–1000 nm
/// (10 nm grid, plus the helium d line), or `None` if either curve is undefined
/// at any sample.
fn max_delta_n(source: &dyn Material, candidate: &dyn Material) -> Option<f64> {
    let mut max: f64 = 0.0;
    let check = |wavelength_nm: f64, max: &mut f64| -> Option<()> {
        let a = source.n(wavelength_nm);
        let b = candidate.n(wavelength_nm);
        if !(a.is_finite() && b.is_finite()) {
            return None;
        }
        *max = (*max).max((a - b).abs());
        Some(())
    };
    let mut wavelength_nm = SPAN_LO_NM;
    while wavelength_nm <= SPAN_HI_NM + 1e-9 {
        check(wavelength_nm, &mut max)?;
        wavelength_nm += SPAN_STEP_NM;
    }
    check(587.5618, &mut max)?;
    Some(max)
}

struct Best<'a> {
    catalogue: &'a str,
    name: &'a str,
    material: &'a Arc<dyn Material>,
    max_delta: Option<f64>,
}

fn is_better(candidate: Option<f64>, current: Option<f64>) -> bool {
    match (candidate, current) {
        (Some(candidate), Some(current)) => candidate < current,
        (Some(_), None) => true,
        (None, _) => false,
    }
}

fn consider<'a>(
    best: &mut Option<Best<'a>>,
    catalogue: &'a str,
    name: &'a str,
    material: &'a Arc<dyn Material>,
    source: &dyn Material,
) {
    let delta = max_delta_n(source, material.as_ref());
    let replace = match best {
        None => true,
        Some(current) => delta.is_some() && (current.max_delta.is_none() || is_better(delta, current.max_delta)),
    };
    if replace {
        *best = Some(Best {
            catalogue,
            name,
            material,
            max_delta: delta,
        });
    }
}

fn format_delta(delta: Option<f64>) -> String {
    match delta {
        Some(delta) => format!("{delta:.3e}"),
        None => "undefined".to_string(),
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
    if let Some((scopes, candidate)) = strip_vendor_prefix(id) {
        let mut best: Option<Best<'_>> = None;
        for &scope in scopes {
            if let Some(resolution) = catalogue.resolve(candidate, &[scope]) {
                let entry = resolution.winner;
                consider(&mut best, &entry.catalogue, &entry.name, &entry.value, source.as_ref());
            }
        }
        let Some(best) = best else {
            findings.push(format!(
                "glass mapping rejected: `{id}` -> `{candidate}` has no exact entry in vendor catalogue(s) {}; kept as source glass",
                scopes.join(", ")
            ));
            return Arc::clone(source);
        };
        let target = best.name;
        let scope = best.catalogue;
        match best.max_delta {
            Some(delta) if delta < DISPERSION_TOLERANCE => {
                findings.push(format!(
                    "glass mapping accepted: `{id}` -> `{target}` in catalogue `{scope}`; max |dn| = {delta:.3e} over 400–1000 nm"
                ));
                Arc::clone(best.material)
            }
            Some(delta) => {
                findings.push(format!(
                    "glass mapping rejected: `{id}` -> `{target}` in catalogue `{scope}`; max |dn| = {delta:.3e} exceeds {DISPERSION_TOLERANCE:.1e} over 400–1000 nm; kept as source glass"
                ));
                Arc::clone(source)
            }
            None => {
                findings.push(format!(
                    "glass mapping rejected: `{id}` -> `{target}` in catalogue `{scope}`; dispersion undefined over 400–1000 nm; kept as source glass"
                ));
                Arc::clone(source)
            }
        }
    } else {
        // No vendor prefix: look for exact/folded same-spelling catalogue
        // entries only. There is intentionally no nearest-index search.
        let matches = catalogue.matches(id);
        if matches.is_empty() {
            return Arc::clone(source);
        }
        let mut best: Option<Best<'_>> = None;
        for entry in matches {
            consider(&mut best, &entry.catalogue, &entry.name, &entry.value, source.as_ref());
        }
        let Some(best) = best else {
            return Arc::clone(source);
        };
        let target = best.name;
        let scope = best.catalogue;
        match best.max_delta {
            Some(delta) if delta < DISPERSION_TOLERANCE => {
                findings.push(format!(
                    "glass mapping accepted: `{id}` -> `{target}` in catalogue `{scope}`; max |dn| = {delta:.3e} over 400–1000 nm"
                ));
                Arc::clone(best.material)
            }
            delta => {
                findings.push(format!(
                    "glass mapping rejected: `{id}` -> `{target}` in catalogue `{scope}`; max |dn| = {} exceeds {DISPERSION_TOLERANCE:.1e} over 400–1000 nm; kept as source glass",
                    format_delta(delta)
                ));
                Arc::clone(source)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use taffeta_core::material::Constant;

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
        assert!(findings[0].contains("max |dn| = 1.000e-1"), "{findings:?}");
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
}
