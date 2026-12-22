// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-core/src/material.rs (MIT OR Apache-2.0).
//! Named materials and catalogue-scoped lookup.
//!
//! Legacy lookup ignores ASCII case. Scoped lookup prefers exact spelling.
//! A legacy miss reports the closest name it has, so
//! `N-BK77` says "did you mean N-BK7?" instead of just failing. An alias is
//! an explicit second registration of one material (for example `SiO2` for
//! fused silica); lookup does not invent aliases, and classic glass names are
//! never mapped to modern successors.
//!
//! Changes from tpt's `MaterialDatabase`: entries are `Arc<dyn Material>`
//! rather than a concrete `Material` type, so formula, tabulated, thermal and
//! absorbing materials all live in the same registry; the constructor drops
//! the `Kelvin` reference temperature (a [`crate::material::Environment`]
//! carries it now); and the built-in reference set is
//! `taffeta_materials::presets()` rather than a method here, so this crate
//! needs neither navette nor a dispersion formula.

use std::collections::BTreeMap;
use std::sync::Arc;

use crate::error::{Error, Result};
use crate::material::Material;

/// How many edits away a suggested name may be.
const SUGGESTION_DISTANCE: usize = 2;

/// A named value and its catalogue, retaining the registered spelling.
#[derive(Debug, Clone)]
pub struct CatalogueEntry<T> {
    /// Catalogue name as supplied on insertion.
    pub catalogue: String,
    /// Registered name, which may be an alias.
    pub name: String,
    /// Registered value.
    pub value: T,
}

/// The winner and any other matches at the winning spelling rank.
#[derive(Debug)]
pub struct Resolution<'a, T> {
    /// The entry selected by the catalogue order.
    pub winner: &'a CatalogueEntry<T>,
    /// Other exact matches, or other folded matches if there was no exact match.
    pub alternatives: Vec<&'a CatalogueEntry<T>>,
}

impl<T> Resolution<'_, T> {
    /// A diagnostic describing the winning entry and other matches, if any.
    #[must_use]
    pub fn ambiguity(&self) -> Option<String> {
        if self.alternatives.is_empty() {
            return None;
        }
        let alternatives = self
            .alternatives
            .iter()
            .map(|entry| format!("`{}` in `{}`", entry.name, entry.catalogue))
            .collect::<Vec<_>>()
            .join(", ");
        Some(format!(
            "selected `{}` in `{}`; also matched {alternatives}",
            self.winner.name, self.winner.catalogue
        ))
    }
}

/// A registry for values whose names are scoped by catalogue.
#[derive(Debug, Clone)]
pub struct NamedCatalogue<T> {
    entries: BTreeMap<String, Vec<CatalogueEntry<T>>>,
}

impl<T> Default for NamedCatalogue<T> {
    fn default() -> Self {
        Self {
            entries: BTreeMap::new(),
        }
    }
}

impl<T> NamedCatalogue<T> {
    /// Inserts a value, replacing only the same catalogue and exact name.
    /// Catalogue identifiers ignore ASCII case.
    pub fn insert(&mut self, catalogue: &str, name: &str, value: T) {
        let entries = self.entries.entry(name.to_ascii_lowercase()).or_default();
        entries.retain(|entry| !(entry.catalogue.eq_ignore_ascii_case(catalogue) && entry.name == name));
        entries.push(CatalogueEntry {
            catalogue: catalogue.to_owned(),
            name: name.to_owned(),
            value,
        });
    }

    /// Looks for an exact match across the listed catalogues, then repeats
    /// with ASCII case folded. An empty list searches all catalogues.
    ///
    /// Within the winning spelling rank, catalogue order chooses the winner.
    /// Ties within one catalogue, or across an unrestricted search, go to the
    /// most recent registration. All other matches at that rank are reported.
    #[must_use]
    pub fn resolve(&self, name: &str, catalogues: &[&str]) -> Option<Resolution<'_, T>> {
        let entries = self.entries.get(&name.to_ascii_lowercase())?;
        let mut matches: Vec<_> = entries
            .iter()
            .rev()
            .filter_map(|entry| {
                let priority = if catalogues.is_empty() {
                    0
                } else {
                    catalogues
                        .iter()
                        .position(|catalogue| entry.catalogue.eq_ignore_ascii_case(catalogue))?
                };
                Some((entry.name != name, priority, entry))
            })
            .collect();
        matches.sort_by_key(|&(folded, priority, _)| (folded, priority));
        let &(folded, _, winner) = matches.first()?;
        let alternatives = matches
            .into_iter()
            .skip(1)
            .take_while(|&(other_folded, _, _)| other_folded == folded)
            .map(|(_, _, entry)| entry)
            .collect();
        Some(Resolution { winner, alternatives })
    }
}

/// A registry of named materials.
#[derive(Debug, Clone, Default)]
pub struct MaterialLibrary {
    catalogue: NamedCatalogue<Arc<dyn Material>>,
}

impl MaterialLibrary {
    /// An empty registry.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Inserts a material under its own name in the `default` catalogue.
    pub fn insert(&mut self, material: Arc<dyn Material>) {
        self.insert_in("default", material);
    }

    /// Inserts an alias in the `default` catalogue.
    pub fn insert_as(&mut self, name: &str, material: Arc<dyn Material>) {
        self.insert_as_in("default", name, material);
    }

    /// Inserts a material under its own name in the given catalogue.
    pub fn insert_in(&mut self, catalogue: &str, material: Arc<dyn Material>) {
        let name = material.name().to_owned();
        self.insert_as_in(catalogue, &name, material);
    }

    /// Registers a material or alias, replacing only the same catalogue and
    /// exact name. The material keeps its display name.
    pub fn insert_as_in(&mut self, catalogue: &str, name: &str, material: Arc<dyn Material>) {
        self.catalogue.insert(catalogue, name, material);
    }

    /// Adds another library, preserving its catalogue names, aliases and
    /// registration order within each case-folded name.
    pub fn extend(&mut self, other: Self) {
        for entry in other.catalogue.entries.into_values().flatten() {
            self.insert_as_in(&entry.catalogue, &entry.name, entry.value);
        }
    }

    /// Resolves a material by exact spelling first, then ASCII case folded.
    /// See [`NamedCatalogue::resolve`] for ordering and collision reporting.
    #[must_use]
    pub fn resolve(&self, name: &str, catalogues: &[&str]) -> Option<Resolution<'_, Arc<dyn Material>>> {
        self.catalogue.resolve(name, catalogues)
    }

    /// Every entry whose spelling matches `name` exactly, or all entries at the
    /// ASCII-folded spelling rank when no exact spelling exists.
    ///
    /// Entries keep registration order. This is the lookup a converter uses
    /// when it must compare dispersion before choosing a same-named catalogue
    /// glass, rather than silently taking the last registration.
    #[must_use]
    pub fn matches(&self, name: &str) -> Vec<&CatalogueEntry<Arc<dyn Material>>> {
        let Some(entries) = self.catalogue.entries.get(&name.to_ascii_lowercase()) else {
            return Vec::new();
        };
        let exact: Vec<_> = entries.iter().filter(|entry| entry.name == name).collect();
        if !exact.is_empty() {
            return exact;
        }
        entries
            .iter()
            .filter(|entry| entry.name.eq_ignore_ascii_case(name))
            .collect()
    }

    /// The catalogue and registered name that hold this exact material
    /// instance, when the instance came from this library or one of its clones.
    ///
    /// Prefers the entry whose registered name is the material's own display
    /// name, so an explicit synonym alias does not rename the exported glass.
    #[must_use]
    pub fn locate(&self, material: &Arc<dyn Material>) -> Option<(&str, &str)> {
        let mut alias: Option<(&str, &str)> = None;
        for entry in self.catalogue.entries.values().flatten() {
            if Arc::ptr_eq(&entry.value, material) {
                if entry.name == material.name() {
                    return Some((entry.catalogue.as_str(), entry.name.as_str()));
                }
                if alias.is_none() {
                    alias = Some((entry.catalogue.as_str(), entry.name.as_str()));
                }
            }
        }
        alias
    }

    /// Legacy lookup. The most recently registered spelling of this name
    /// wins across all catalogues, ignoring ASCII case.
    #[must_use]
    pub fn get(&self, name: &str) -> Option<Arc<dyn Material>> {
        self.catalogue
            .entries
            .get(&name.to_ascii_lowercase())?
            .last()
            .map(|entry| Arc::clone(&entry.value))
    }

    /// Look up with the legacy collision rule of [`Self::get`], with a
    /// "did you mean" suggestion on a miss.
    ///
    /// # Errors
    /// [`Error::MaterialNotFound`], whose message names the closest entry
    /// within two edits if there is one.
    pub fn require(&self, name: &str) -> Result<Arc<dyn Material>> {
        if let Some(material) = self.get(name) {
            return Ok(material);
        }
        let detail = match self.closest_name(name) {
            Some(suggestion) => format!("{name} (did you mean \"{suggestion}\"?)"),
            None => name.to_string(),
        };
        Err(Error::MaterialNotFound(detail))
    }

    /// The registered name closest to `query`, ignoring case, within two
    /// edits. Colliding names suggest the same entry as [`Self::get`].
    #[must_use]
    pub fn closest_name(&self, query: &str) -> Option<&str> {
        self.closest_name_within(query, SUGGESTION_DISTANCE)
    }

    /// The registered name closest to `query`, ignoring case, if it is within
    /// `max_distance` edits.
    #[must_use]
    pub fn closest_name_within(&self, query: &str, max_distance: usize) -> Option<&str> {
        let query = query.to_ascii_lowercase();
        self.catalogue
            .entries
            .iter()
            .filter_map(|(key, bucket)| {
                bucket
                    .last()
                    .map(|entry| (edit_distance(&query, key), entry.value.name()))
            })
            .filter(|(distance, _)| *distance <= max_distance)
            .min_by_key(|(distance, _)| *distance)
            .map(|(_, name)| name)
    }

    /// The display names of the registered materials, sorted and without
    /// duplicates: two spellings of one glass are listed once.
    #[must_use]
    pub fn names(&self) -> Vec<&str> {
        let mut names: Vec<&str> = self
            .catalogue
            .entries
            .values()
            .flatten()
            .map(|entry| entry.value.name())
            .collect();
        names.sort_unstable();
        names.dedup();
        names
    }

    /// The number of names, aliases included.
    #[must_use]
    pub fn len(&self) -> usize {
        self.catalogue.entries.values().map(Vec::len).sum()
    }

    /// True when nothing is registered.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.catalogue.entries.is_empty()
    }
}

/// Levenshtein distance between two strings, counted in characters.
fn edit_distance(a: &str, b: &str) -> usize {
    let b: Vec<char> = b.chars().collect();
    let mut previous: Vec<usize> = (0..=b.len()).collect();
    for (i, character_a) in a.chars().enumerate() {
        let mut current = Vec::with_capacity(b.len() + 1);
        current.push(i + 1);
        for (j, character_b) in b.iter().enumerate() {
            let substitution = previous[j] + usize::from(character_a != *character_b);
            current.push(substitution.min(previous[j + 1] + 1).min(current[j] + 1));
        }
        previous = current;
    }
    previous[b.len()]
}

#[cfg(test)]
mod tests {
    use crate::material::Constant;

    use super::*;

    fn require(library: &MaterialLibrary, name: &str) -> Arc<dyn Material> {
        match library.require(name) {
            Ok(material) => material,
            Err(error) => panic!("{name} must be registered: {error}"),
        }
    }

    /// A small catalog: a constant per name, with `SiO2` as an explicit
    /// synonym of fused silica.
    ///
    /// Constants keep this crate free of a dispersion model; the published
    /// fits live in `taffeta_materials::presets()`.
    fn sample_library() -> MaterialLibrary {
        let mut library = MaterialLibrary::new();
        for (name, n) in [
            ("N-BK7", 1.5168),
            ("N-SF11", 1.7847),
            ("F2", 1.6200),
            ("fused silica", 1.4585),
        ] {
            library.insert(Arc::new(Constant::real(name, n)));
        }
        let silica = require(&library, "fused silica");
        library.insert_as("SiO2", silica);
        library
    }

    #[test]
    fn catalogue_resolution_keeps_case_distinct_entries_and_reports_ties() {
        let mut library = MaterialLibrary::new();
        library.insert_in("SCHOTT", Arc::new(Constant::real("BAF2", 1.6)));
        library.insert_in("crystals", Arc::new(Constant::real("BaF2", 1.4)));
        assert_eq!(library.len(), 2);

        let schott = library
            .resolve("BAF2", &["schott"])
            .unwrap_or_else(|| panic!("SCHOTT glass missing"));
        let crystal = library
            .resolve("BAF2", &["crystals"])
            .unwrap_or_else(|| panic!("crystal missing"));
        assert_eq!(schott.winner.name, "BAF2");
        assert_eq!(crystal.winner.name, "BaF2");
        let bare = library
            .resolve("baf2", &[])
            .unwrap_or_else(|| panic!("folded lookup missed"));
        assert!(bare.ambiguity().is_some());
        assert_eq!(bare.alternatives.len(), 1);
        let exact = library
            .resolve("BAF2", &["crystals", "SCHOTT"])
            .unwrap_or_else(|| panic!("exact lookup missed"));
        assert_eq!(exact.winner.catalogue, "SCHOTT");
        assert!(exact.alternatives.is_empty());

        library.insert_in("crystals", Arc::new(Constant::real("BAF2", 1.45)));
        library.insert_in("SCHOTT", Arc::new(Constant::real("BAF2", 1.7)));
        assert_eq!(library.len(), 3);
        let ordered = library
            .resolve("BAF2", &["crystals", "SCHOTT"])
            .unwrap_or_else(|| panic!("ordered lookup missed"));
        assert_eq!(ordered.winner.catalogue, "crystals");
        assert_eq!(ordered.alternatives[0].catalogue, "SCHOTT");
        let within_catalogue = library
            .resolve("baf2", &["crystals"])
            .unwrap_or_else(|| panic!("crystal lookup missed"));
        assert_eq!(within_catalogue.alternatives[0].name, "BaF2");

        let legacy = require(&library, "BaF2");
        assert_eq!(legacy.name(), "BAF2");
        assert!((legacy.n(550.0) - 1.7).abs() < 1e-12);
    }

    #[test]
    fn lookup_ignores_case() {
        // Zemax and catalog files do not agree on capitalisation.
        let mut library = MaterialLibrary::new();
        library.insert(Arc::new(Constant::real("N-SF11", 1.78)));
        assert!(library.get("n-sf11").is_some());
        assert!(library.get("N-SF11").is_some());
        assert!(library.get("N-SF12").is_none());
        assert_eq!(library.len(), 1);
        assert!(!library.is_empty());
    }

    #[test]
    fn insert_replaces_a_name_and_aliases_share_one_material() {
        let mut library = MaterialLibrary::new();
        library.insert(Arc::new(Constant::real("test", 1.5)));
        library.insert(Arc::new(Constant::real("test", 2.5)));
        assert_eq!(library.len(), 1);
        let replaced = library
            .get("test")
            .map(|material| material.n(500.0))
            .unwrap_or_default();
        assert!((replaced - 2.5).abs() < 1e-15);

        let glass: Arc<dyn Material> = Arc::new(Constant::real("N-BK7", 1.5168));
        library.insert(Arc::clone(&glass));
        library.insert_as("silica", glass);
        assert_eq!(library.len(), 3);
        // Both names reach the same material, whose display name is its own.
        assert_eq!(
            library.get("silica").map(|material| material.name().to_string()),
            Some("N-BK7".to_string())
        );
        assert_eq!(library.names(), vec!["N-BK7", "test"]);
    }

    #[test]
    fn matches_returns_all_catalogues_at_the_winning_spelling_and_locate_names_the_owner() {
        let mut library = MaterialLibrary::new();
        let first: Arc<dyn Material> = Arc::new(Constant::real("F2", 1.6200));
        let second: Arc<dyn Material> = Arc::new(Constant::real("F2", 1.6220));
        library.insert_in("vendor_a", Arc::clone(&first));
        library.insert_in("vendor_b", Arc::clone(&second));
        library.insert_as_in("vendor_b", "F2", Arc::clone(&second));
        let entries = library.matches("F2");
        assert_eq!(entries.len(), 2);
        assert_eq!(entries[0].catalogue, "vendor_a");
        assert_eq!(entries[1].catalogue, "vendor_b");
        assert!(Arc::ptr_eq(&entries[0].value, &first));
        assert!(Arc::ptr_eq(&entries[1].value, &second));
        assert_eq!(library.locate(&first), Some(("vendor_a", "F2")));
        assert_eq!(library.locate(&second), Some(("vendor_b", "F2")));
        let unknown: Arc<dyn Material> = Arc::new(Constant::real("F2", 1.62));
        assert_eq!(library.locate(&unknown), None);
    }

    #[test]
    fn a_near_miss_suggests_the_closest_name() {
        let library = sample_library();
        let error = library
            .require("n-bk77")
            .err()
            .map(|error| error.to_string())
            .unwrap_or_default();
        assert!(error.contains("did you mean"), "{error}");
        assert!(error.contains("N-BK7"), "{error}");
        assert_eq!(library.closest_name("n-bk7"), Some("N-BK7"));
        assert_eq!(library.closest_name("n-bk8"), Some("N-BK7"));
    }

    #[test]
    fn no_suggestion_for_an_unrelated_name() {
        let library = sample_library();
        assert_eq!(library.closest_name("unobtainium"), None);
        assert!(library.closest_name_within("unobtainium", 20).is_some());
        assert_eq!(library.closest_name_within("unobtainium", 3), None);
        let error = library
            .require("unobtainium")
            .err()
            .map(|error| error.to_string())
            .unwrap_or_default();
        assert!(error.contains("material not found"), "{error}");
        assert!(!error.contains("did you mean"), "{error}");
    }

    #[test]
    fn a_material_is_usable_like_any_other() {
        let mut library = MaterialLibrary::new();
        library.insert(Arc::new(Constant::real("soda lime", 1.523_345)));
        let material = require(&library, "SODA LIME");
        assert!((material.n(589.0) - 1.523_345).abs() < 1e-12);
        assert!(material.nk_checked(589.0).is_ok());
        assert_eq!(library.names(), vec!["soda lime"]);
    }
}
