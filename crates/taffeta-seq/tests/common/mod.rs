//! Fixtures shared by the integration tests.
//!
//! The glasses of the reference prescriptions are `taffeta-materials` presets:
//! N-SK16, classic SK16, F2, N-SF5, S-LAM3 and S-BAH11 are all in
//! [`presets()`], so a test names a glass instead of writing its fit down again.
//!
//! Two catalogues come out of that. [`dispersive_catalogue`] is the presets as
//! shipped: SK16 is its own classic Sellmeier fit, so a system traced through
//! it is chromatic (the classic and N fits publish the same terms here, but are
//! distinct entries and never aliases). [`catalogue`] replaces SK16 with its
//! **d-line index** (`Constant::real("SK16", 1.62041)`), which is what the
//! collected tpt reference test writes down and what every recorded Cooke
//! triplet number in `MILESTONE.md` was produced with — a constant index
//! cannot smear a spot across the spectrum. Tests that pin those recorded
//! numbers use [`catalogue`]; tests that want real glass use
//! [`dispersive_catalogue`].

#![allow(dead_code)]

use std::sync::Arc;

use taffeta_core::material::{Constant, Material, MaterialLibrary, Vacuum};
use taffeta_materials::presets::presets;

/// SK16's three-line d-line index, the constant the collected tpt reference
/// test uses for the crown and the index the recorded Cooke triplet numbers
/// were computed with.
pub const SK16_D_LINE_INDEX: f64 = 1.620_41;

/// A catalogue with only the built-in presets and vacuum: SK16 is its
/// dispersive classic Sellmeier entry (`n_d` 1.62041, `V_d` 60.32), distinct
/// from N-SK16.
pub fn dispersive_catalogue() -> MaterialLibrary {
    let mut library = presets();
    library.insert(Arc::new(Vacuum));
    library
}

/// The same catalogue with classic SK16 pinned to its d-line index, which is
/// what the pinned reference numbers were produced with.
pub fn catalogue() -> MaterialLibrary {
    let mut library = dispersive_catalogue();
    // `MaterialLibrary::insert` registers in the default catalogue; `get`
    // selects this most recent registration for the classic name. The
    // dispersive classic and N-SK16 entries remain distinct materials.
    library.insert(Arc::new(Constant::real("SK16", SK16_D_LINE_INDEX)));
    library
}

/// The real index of a catalogue material at a wavelength in nm.
pub fn index_of(catalogue: &MaterialLibrary, name: &str, wavelength_nm: f64) -> f64 {
    catalogue
        .get(name)
        .map(|m: Arc<dyn Material>| m.n(wavelength_nm))
        .unwrap_or(f64::NAN)
}

/// The helium d line, 587.5618 nm: the reference wavelength of both published
/// prescriptions.
pub const D_LINE: f64 = 587.5618;

/// Asserts that a value is within `tolerance` of the expected one.
pub fn assert_close(actual: f64, expected: f64, tolerance: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{what}: {actual} differs from {expected} by more than {tolerance}"
    );
}
