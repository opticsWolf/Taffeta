//! Python bindings for Taffeta, built with PyO3 and maturin.
//!
//! This crate is a **thin** layer: it wraps the types the engine crates already
//! export, converts at the boundary, and adds no physics. The compiled module is
//! `taffeta._taffeta`; the importable package is `python/taffeta/`, whose
//! `__init__.py` re-exports this module and whose `_taffeta.pyi` types it.
//!
//! What the layer does, and nowhere else:
//!
//! - **Errors.** Every Rust error enum becomes one Python class: `TaffetaError`
//!   for the umbrella crate's own [`taffeta::Error`], and a subclass per engine
//!   error (`CoreError`, `SeqError`, `WaveguideError`, `CoatingError`,
//!   `FormatError`, `MaterialsError`, `GainError`). The message is the Rust
//!   `Display` text.
//! - **Arrays.** Ray batches, spot diagrams, eyebox maps and LUT grids cross as
//!   NumPy arrays through `numpy` (rust-numpy), never as per-element objects.
//! - **The GIL.** Every call that traces, measures or fits releases the
//!   interpreter lock with `Python::detach` — the current name of
//!   `py.allow_threads` — so rayon's threads run while Python waits.
//!
//! Nothing here is exported twice: the same builders that the Rust tests pin are
//! the ones this module exposes, so a number pinned in Rust can be reproduced
//! from Python. `tests/` is the proof.

#![warn(missing_docs)]

use pyo3::prelude::*;

pub mod analysis;
pub mod coatings;
pub mod colour;
pub mod convert;
pub mod detectors;
pub mod error;
pub mod facets;
pub mod import;
pub mod irradiance;
pub mod materials;
pub mod phase_coatings;
pub mod prism;
pub mod prism_pupil;
pub mod reweight;
pub mod sampling;
pub mod sequential;
pub mod studies;
pub mod tolerance;
pub mod waveguide;

// F6 group 4: ghost analysis.
pub mod ghost;

// F6 group 5: hero footprints.
pub mod hero_footprints;

// F6 group 6: assemblies.
pub mod assembly;

// F6 group 7: Format 1 documents.
pub mod format1;

// F9: glTF, 2-D sections and STL.
pub mod export;

// Laser gain.
pub mod gain;

/// The package version, from the crate's own manifest.
#[pyfunction]
fn version() -> String {
    env!("CARGO_PKG_VERSION").to_string()
}

/// The module's entry point: one class and function list, no logic.
#[pymodule]
fn _taffeta(py: Python<'_>, m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add_function(wrap_pyfunction!(version, m)?)?;

    // The exception hierarchy, one class per Rust error enum.
    m.add("TaffetaError", py.get_type::<error::TaffetaError>())?;
    m.add("CoreError", py.get_type::<error::CoreError>())?;
    m.add("SeqError", py.get_type::<error::SeqError>())?;
    m.add("WaveguideError", py.get_type::<error::WaveguideError>())?;
    m.add("CoatingError", py.get_type::<error::CoatingError>())?;
    m.add("FormatError", py.get_type::<error::FormatError>())?;
    m.add("MaterialsError", py.get_type::<error::MaterialsError>())?;
    m.add("GainError", py.get_type::<error::GainError>())?;

    materials::register(m)?;
    sampling::register(m)?;
    sequential::register(m)?;
    analysis::register(m)?;
    import::register(m)?;
    irradiance::register(m)?;
    waveguide::register(m)?;
    colour::register(m)?;
    facets::register(m)?;
    prism::register(m)?;
    reweight::register(m)?;
    coatings::register(m)?;
    studies::register(m)?;
    tolerance::register(m)?;
    detectors::register(m)?;
    phase_coatings::register(m)?;
    prism_pupil::register(m)?;

    // F6 group 4: ghost analysis.
    ghost::register(m)?;

    // F6 group 5: hero footprints.
    hero_footprints::register(m)?;

    // F6 group 6: assemblies.
    assembly::register(m)?;

    // F6 group 7: Format 1 documents.
    format1::register(m)?;

    // F9: glTF, 2-D sections and STL.
    export::register(m)?;

    // Laser gain.
    gain::register(m)?;

    Ok(())
}
