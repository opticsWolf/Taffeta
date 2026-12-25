//! Which makers the glass comes from: Schott and Hoya first, others where those two have no match.

use rayon::prelude::*;
use taffeta_io::document::{ComponentRef, MediumRef};

use super::design::{Design, Requirements, within_limits};
use super::library::{DesignLibrary, Glass};
use crate::error::Result;

/// The makers whose glasses the generators try first.
pub const PREFERRED_MAKERS: [&str; 2] = ["SCHOTT", "HOYA"];

/// New glasses may enlarge the blur of a scaled lens by this factor, all of them together.
const MOST_BLUR: f64 = 1.15;

/// How far a glass may be from the one it replaces, in the units of [`far`]. The trace decides.
const FARTHEST: f64 = 2.5;

/// A search over other makers' glasses counts only if it brings the blur below this fraction.
const WORTH_IT: f64 = 0.8;

pub(super) fn is_preferred(vendor: &str) -> bool {
    PREFERRED_MAKERS.iter().any(|maker| maker.eq_ignore_ascii_case(vendor))
}

/// Radius of the diffraction disc for green light, in mm: a smaller blur is no use.
pub(super) fn diffraction_mm(f_number: f64) -> f64 {
    1.22 * 0.55e-3 * f_number
}

/// Runs `search` with the makers asked for. Without any it takes the preferred makers, and all of them
/// only if the best design from those is worse than `enough_mm` and other glasses make it clearly better.
pub(super) fn preferred_first<T>(
    vendors: &[String],
    enough_mm: f64,
    blur: impl Fn(&T) -> f64,
    search: impl Fn(&[String]) -> Result<Vec<T>>,
) -> Result<Vec<T>> {
    if !vendors.is_empty() {
        return search(vendors);
    }
    let best = |found: &Result<Vec<T>>| {
        found.as_ref().map_or(f64::INFINITY, |found| {
            found.iter().map(&blur).fold(f64::INFINITY, f64::min)
        })
    };
    let first = search(&PREFERRED_MAKERS.map(str::to_string));
    if best(&first) <= enough_mm {
        return first;
    }
    let all = search(&[]);
    if best(&all) < WORTH_IT * best(&first) || first.is_err() {
        all
    } else {
        first
    }
}

/// Index and Abbe number of a medium, if it is a glass that should be replaced.
fn replaceable(library: &DesignLibrary, medium: &MediumRef) -> Option<(f64, f64)> {
    let (nd, vd) = match medium {
        MediumRef::Inline { inline, .. } => (inline.nd, inline.vd?),
        MediumRef::ScopedRef {
            r#ref,
            catalogue,
            fallback,
            ..
        } => {
            // Plastics and crystals have catalogues of their own and stay what they are.
            let maker = library.glasses.iter().any(|g| g.vendor.eq_ignore_ascii_case(catalogue));
            if !maker || is_preferred(catalogue) {
                return None;
            }
            match library.glass(catalogue, r#ref) {
                Ok(glass) if glass.crystal => return None,
                Ok(glass) => (glass.nd, glass.vd),
                Err(_) => fallback.and_then(|known| Some((known.nd, known.vd?)))?,
            }
        }
        MediumRef::Ref { .. } => return None,
    };
    // Water, cements and plastics of low index are no glass.
    (nd > 1.43).then_some((nd, vd))
}

fn far(glass: &Glass, nd: f64, vd: f64) -> f64 {
    ((glass.nd - nd) / 0.002).abs().max(((glass.vd - vd) / 0.5).abs())
}

/// The glasses to try for a medium, best first: the preferred makers, then the others for a glass that
/// is known only by its numbers.
fn candidates<'a>(library: &'a DesignLibrary, medium: &MediumRef, nd: f64, vd: f64) -> Vec<&'a Glass> {
    let nearest = |preferred: bool| {
        let mut near: Vec<(f64, &Glass)> = library
            .glasses
            .iter()
            .filter(|glass| !glass.crystal && is_preferred(&glass.vendor) == preferred)
            .map(|glass| (far(glass, nd, vd), glass))
            .filter(|(far, _)| *far <= FARTHEST)
            .collect();
        // A standard glass may be a little farther off than a grade for moulding.
        let rank = |(far, glass): &(f64, &Glass)| far + if glass.is_special_grade() { 0.3 } else { 0.0 };
        near.sort_by(|a, b| rank(a).total_cmp(&rank(b)));
        near.truncate(3);
        near.into_iter().map(|(_, glass)| glass)
    };
    let mut found: Vec<&Glass> = nearest(true).collect();
    if matches!(medium, MediumRef::Inline { .. }) {
        found.extend(nearest(false));
    }
    found
}

fn media(design: &Design) -> Vec<MediumRef> {
    let mut found = Vec::new();
    for part in design
        .source_document()
        .into_iter()
        .flat_map(|document| &document.instances)
    {
        if let ComponentRef::Inline { inline } = &part.component {
            for medium in inline
                .surfaces
                .iter()
                .filter_map(|surface| surface.medium_after.as_ref())
            {
                if !found.contains(medium) {
                    found.push(medium.clone());
                }
            }
        }
    }
    found
}

/// `design` with one medium replaced everywhere, traced again.
fn replaced(library: &DesignLibrary, design: &Design, old: &MediumRef, glass: &Glass) -> Option<Design> {
    let mut document = design.source_document()?.clone();
    for part in &mut document.instances {
        let ComponentRef::Inline { inline } = &mut part.component else {
            continue;
        };
        for surface in &mut inline.surfaces {
            if surface.medium_after.as_ref() == Some(old) {
                surface.medium_after = Some(MediumRef::ScopedRef {
                    r#ref: glass.name.clone(),
                    catalogue: glass.vendor.clone(),
                    fallback: None,
                    tolerances: None,
                });
            }
        }
    }
    design.with_document(library, document)
}

/// Gives scaled lenses real glasses of the preferred makers wherever the blur allows it.
///
/// `designs` share their glasses, like the positions of a zoom; each comes with its requirements.
/// Every new glass has to keep all of them within their limits.
pub(super) fn use_preferred(library: &DesignLibrary, designs: &mut Vec<Design>, wanted: &[Requirements]) {
    let mean = |designs: &[Design]| -> f64 {
        let sum: f64 = designs.iter().map(|d| d.performance.mean_spot_mm().powi(2)).sum();
        (sum / designs.len().max(1) as f64).sqrt()
    };
    let limit = MOST_BLUR * mean(designs);
    let Some(first) = designs.first() else { return };
    let mut work: Vec<(MediumRef, f64, Vec<&Glass>)> = media(first)
        .into_iter()
        .filter_map(|medium| {
            let (nd, vd) = replaceable(library, &medium)?;
            let options = candidates(library, &medium, nd, vd);
            let nearest = options.first().map_or(f64::INFINITY, |glass| far(glass, nd, vd));
            Some((medium, nearest, options))
        })
        .collect();
    // The closest matches cost the least blur, so they go first.
    work.sort_by(|a, b| a.1.total_cmp(&b.1));
    let (mut changed, mut kept) = (Vec::new(), Vec::new());
    for (medium, _, options) in work {
        let chosen = options.into_iter().find_map(|glass| {
            let trial = designs
                .par_iter()
                .zip(wanted)
                .map(|(design, wanted)| {
                    replaced(library, design, &medium, glass).filter(|new| within_limits(new, wanted).is_ok())
                })
                .collect::<Option<Vec<_>>>()?;
            (mean(&trial) <= limit).then_some((glass, trial))
        });
        let old = match &medium {
            MediumRef::ScopedRef { r#ref, catalogue, .. } => format!("{catalogue} {ref}", ref = r#ref),
            other => other.name().to_string(),
        };
        if let Some((glass, trial)) = chosen {
            *designs = trial;
            changed.push(format!("{old} → {}", glass.label()));
        } else {
            kept.push(old);
        }
    }
    for design in designs {
        if !changed.is_empty() {
            design.notes.push(format!("glasses replaced: {}", changed.join(", ")));
        }
        if !kept.is_empty() {
            design.notes.push(format!(
                "no close glass keeps the blur, so these stay as the source gives them: {}",
                kept.join(", ")
            ));
        }
    }
}
