//! A name-keyed catalogue of Taffeta materials, served to navette.

use std::collections::BTreeMap;
use std::sync::Arc;

use navette::structure::providers::MaterialProvider;
use taffeta_core::Material;
use taffeta_core::fresnel::Index;

use crate::error::CoatingError;

/// Materials by name, the way a layer stack addresses them.
///
/// navette's stack model names its layers (`Layer::material` is a `String`)
/// and resolves the names through a [`MaterialProvider`]. This registry is
/// that provider: it maps a name to an `Arc<dyn Material>`, so a Taffeta
/// material — analytic, tabulated or constant — is directly usable as a film.
///
/// `grid` returns `None` on purpose. Taffeta materials are functions, not
/// tabulated data, so there is no fixed wavelength grid to agree with; a
/// gridless provider keeps navette from resampling or from insisting on a
/// bit-exact grid match, and it turns the `Structure::validate` dry run off
/// (the solver's own checks still run).
#[derive(Debug, Clone, Default)]
pub struct MaterialRegistry {
    materials: BTreeMap<String, Arc<dyn Material>>,
}

impl MaterialRegistry {
    /// An empty registry.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Adds a material under its own [`Material::name`], returning `self`.
    #[must_use]
    pub fn with(mut self, material: Arc<dyn Material>) -> Self {
        self.insert(material);
        self
    }

    /// Adds a material under its own name, replacing any earlier one.
    pub fn insert(&mut self, material: Arc<dyn Material>) {
        let name = material.name().to_string();
        self.materials.insert(name, material);
    }

    /// Adds a material under `name`, whatever its own name says.
    pub fn insert_as(&mut self, name: impl Into<String>, material: Arc<dyn Material>) {
        self.materials.insert(name.into(), material);
    }

    /// The material called `name`, if any.
    #[must_use]
    pub fn get(&self, name: &str) -> Option<&Arc<dyn Material>> {
        self.materials.get(name)
    }

    /// The material called `name`, or [`CoatingError::UnknownMaterial`].
    ///
    /// # Errors
    /// The name is not in the registry.
    pub fn require(&self, name: &str) -> Result<&Arc<dyn Material>, CoatingError> {
        self.materials
            .get(name)
            .ok_or_else(|| CoatingError::UnknownMaterial { name: name.to_string() })
    }

    /// Whether `name` is registered (the inherent twin of
    /// [`MaterialProvider::contains`], for callers that do not import the
    /// trait).
    #[must_use]
    pub fn contains_key(&self, name: &str) -> bool {
        self.materials.contains_key(name)
    }

    /// Every registered name, in sorted order.
    pub fn keys(&self) -> impl Iterator<Item = &str> {
        self.materials.keys().map(String::as_str)
    }

    /// Number of registered materials.
    #[must_use]
    pub fn len(&self) -> usize {
        self.materials.len()
    }

    /// Whether nothing is registered.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.materials.is_empty()
    }
}

impl MaterialProvider for MaterialRegistry {
    fn nk(&self, name: &str, wavelengths: &[f64]) -> Result<Vec<Index>, String> {
        let material = self
            .materials
            .get(name)
            .ok_or_else(|| format!("material '{name}' is not in the registry"))?;
        let indices = material.nk_on(wavelengths);
        // An undefined index would run through the solve and come out as a
        // NaN power; stop it here, where the material is still known.
        if let Some((_, nm)) = indices
            .iter()
            .zip(wavelengths)
            .find(|(index, _)| !(index.re.is_finite() && index.im.is_finite()))
        {
            let range = material
                .validity_nm()
                .map_or_else(String::new, |(lo, hi)| format!("; its range is {lo}–{hi} nm"));
            return Err(format!("material '{name}' has no index at {nm} nm{range}"));
        }
        Ok(indices)
    }

    fn contains(&self, name: &str) -> bool {
        self.materials.contains_key(name)
    }

    fn grid(&self) -> Option<&[f64]> {
        None
    }

    fn names(&self) -> Vec<String> {
        self.materials.keys().cloned().collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use taffeta_core::material::Constant;

    #[test]
    fn serves_named_materials_on_the_requested_grid() {
        let reg = MaterialRegistry::new().with(Arc::new(Constant::real("TiO2", 2.35)));
        assert!(MaterialProvider::contains(&reg, "TiO2"));
        assert!(!MaterialProvider::contains(&reg, "SiO2"));
        assert_eq!(MaterialProvider::names(&reg), vec!["TiO2".to_string()]);
        let nk = MaterialProvider::nk(&reg, "TiO2", &[500.0, 550.0]).ok();
        assert!(nk.is_some());
        if let Some(v) = nk {
            assert_eq!(v.len(), 2);
            assert!((v[0].re - 2.35).abs() < 1e-15 && v[0].im == 0.0);
        }
        assert!(MaterialProvider::grid(&reg).is_none());
    }

    #[test]
    fn unknown_names_are_reported_by_both_doors() {
        let reg = MaterialRegistry::new();
        assert!(reg.is_empty());
        assert_eq!(reg.len(), 0);
        assert_eq!(
            reg.require("gold").err(),
            Some(CoatingError::UnknownMaterial {
                name: "gold".to_string()
            })
        );
        assert!(MaterialProvider::nk(&reg, "gold", &[550.0]).is_err());
    }

    #[test]
    fn a_film_outside_its_range_stops_the_solve() -> Result<(), Box<dyn std::error::Error>> {
        let registry = MaterialRegistry::new().with(taffeta_materials::film("HfO2")?);
        let stack = crate::LayerStack::new(vec![crate::LayerSpec::new("HfO2", 70.0)]);
        let coating = crate::NavetteCoating::new(stack, registry);
        let (air, glass) = (Index::new(1.0, 0.0), Index::new(1.52, 0.0));
        let inside = coating.sample(1.0, 550.0, air, glass, true)?;
        assert!(inside.rs > 0.05 && inside.rs < 0.3, "{inside:?}");
        let error = coating
            .sample(1.0, 700.0, air, glass, true)
            .err()
            .map(|error| error.to_string());
        let error = error.unwrap_or_default();
        assert!(
            error.contains("'HfO2' has no index at 700 nm; its range is 124–619.86 nm"),
            "{error}"
        );
        Ok(())
    }

    #[test]
    fn insert_as_renames() {
        let mut reg = MaterialRegistry::new();
        reg.insert_as("MgF2", Arc::new(Constant::real("magnesium fluoride", 1.38)));
        assert!(reg.contains_key("MgF2") && reg.get("MgF2").is_some());
        assert_eq!(reg.keys().collect::<Vec<_>>(), vec!["MgF2"]);
    }
}
