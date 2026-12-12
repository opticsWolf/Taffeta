use taffeta_core::material::library::{NamedCatalogue, Resolution};

use crate::LayerStack;

/// Named stacks, scoped by catalogue with the same matching rules as glass.
#[derive(Debug, Clone, Default)]
pub struct CoatingCatalogue {
    stacks: NamedCatalogue<LayerStack>,
}

impl CoatingCatalogue {
    /// An empty coating catalogue.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Registers a stack, replacing only the same catalogue and exact name.
    pub fn insert(&mut self, catalogue: &str, name: &str, stack: LayerStack) {
        self.stacks.insert(catalogue, name, stack);
    }

    /// Resolves a stack by exact spelling first, then ASCII case folded.
    /// An empty order searches all catalogues. See [`NamedCatalogue::resolve`].
    #[must_use]
    pub fn resolve(&self, name: &str, catalogues: &[&str]) -> Option<Resolution<'_, LayerStack>> {
        self.stacks.resolve(name, catalogues)
    }
}
