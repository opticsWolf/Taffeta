//! Named operating points: which elements are pumped, and how hard.

use std::collections::BTreeMap;
use std::sync::Arc;

use crate::error::{GainError, Result};
use crate::medium::GainMedium;

/// One operating point, such as "full power" or "cold".
///
/// It names the pumped elements. An element it does not name is passive and
/// behaves as if there were no scenario at all.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Scenario {
    elements: BTreeMap<String, Arc<GainMedium>>,
}

impl Scenario {
    /// A scenario that pumps nothing.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Pumps the element `name`. A second call for the same name replaces the
    /// first.
    #[must_use]
    pub fn with(mut self, name: impl Into<String>, medium: GainMedium) -> Self {
        self.insert(name, medium);
        self
    }

    /// Pumps the element `name` in place.
    pub fn insert(&mut self, name: impl Into<String>, medium: GainMedium) {
        self.elements.insert(name.into(), Arc::new(medium));
    }

    /// The medium of the element `name`; `None` when it is not pumped.
    #[must_use]
    pub fn get(&self, name: &str) -> Option<&Arc<GainMedium>> {
        self.elements.get(name)
    }

    /// The pumped elements in name order.
    pub fn iter(&self) -> impl Iterator<Item = (&str, &Arc<GainMedium>)> {
        self.elements.iter().map(|(name, medium)| (name.as_str(), medium))
    }

    /// Whether no element is pumped.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.elements.is_empty()
    }
}

/// The operating points of one design, by name.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Scenarios(BTreeMap<String, Scenario>);

impl Scenarios {
    /// No scenarios.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Adds or replaces a scenario.
    #[must_use]
    pub fn with(mut self, name: impl Into<String>, scenario: Scenario) -> Self {
        self.0.insert(name.into(), scenario);
        self
    }

    /// The scenario called `name`.
    ///
    /// # Errors
    /// [`GainError::Unknown`] with the names there are.
    pub fn get(&self, name: &str) -> Result<&Scenario> {
        self.0.get(name).ok_or_else(|| GainError::Unknown {
            what: "scenario",
            name: name.to_owned(),
            known: names(self.0.keys()),
        })
    }

    /// The scenarios in name order, for one report per scenario.
    pub fn iter(&self) -> impl Iterator<Item = (&str, &Scenario)> {
        self.0.iter().map(|(name, scenario)| (name.as_str(), scenario))
    }

    /// Number of scenarios.
    #[must_use]
    pub fn len(&self) -> usize {
        self.0.len()
    }

    /// Whether there are none.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
}

/// `keys` as a readable list.
pub(crate) fn names<'a>(keys: impl Iterator<Item = &'a String>) -> String {
    let list: Vec<String> = keys.map(|key| format!("'{key}'")).collect();
    if list.is_empty() {
        "none".into()
    } else {
        list.join(", ")
    }
}

/// The error for a scenario that pumps an element the model does not have.
#[must_use]
pub fn unknown_element<'a>(name: &str, known: impl Iterator<Item = &'a String>) -> GainError {
    GainError::Unknown {
        what: "element",
        name: name.to_owned(),
        known: names(known),
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn an_unknown_scenario_is_an_error_that_lists_the_known_ones() {
        let set = Scenarios::new()
            .with(
                "full power",
                Scenario::new().with("rod", GainMedium::per_pass(4.0).unwrap()),
            )
            .with("cold", Scenario::new());
        assert!(set.get("full power").unwrap().get("rod").is_some());
        assert!(set.get("full power").unwrap().get("window").is_none());
        assert!(set.get("cold").unwrap().is_empty());
        let message = set.get("half power").unwrap_err().to_string();
        assert!(
            message.contains("half power") && message.contains("'cold', 'full power'"),
            "{message}"
        );
    }
}
