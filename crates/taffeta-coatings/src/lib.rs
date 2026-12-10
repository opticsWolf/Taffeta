//! Coatings for Taffeta surfaces, computed with navette.
//!
//! [navette] (LGPL-3.0-or-later, a dependency only — see `NOTICE.md`) is the
//! multilayer engine: it takes a stack of physical layers in nanometres and
//! returns reflectance, transmittance and complex amplitudes at one
//! wavelength and one angle, for both polarizations, with incoherent layers
//! and Névot–Croce roughness supported. This crate is the seam between it and
//! Taffeta:
//!
//! - [`MaterialRegistry`] maps a name to a [`taffeta_core::Material`] and is
//!   the `MaterialProvider` navette resolves layer materials through.
//! - [`LayerStack`] is the stack as plain data — material name, physical
//!   thickness, coherence flag, optional roughness — listed from the front
//!   side, with quarter-wave AR, Bragg mirror and partial-mirror
//!   constructors.
//! - [`NavetteCoating`] implements [`taffeta_core::Coating`], so a stack can
//!   be a surface's power split in any tracer, plus
//!   [`NavetteCoating::amplitudes`] for the polarization work that follows.
//!
//! The stack never knows its media: the incident and exit indices come from
//! each call, and a ray arriving from the back sees the films reversed. One
//! coating therefore serves both faces of a plate.
//!
//! ```no_run
//! use std::sync::Arc;
//! use taffeta_coatings::{LayerStack, MaterialRegistry, NavetteCoating};
//! use taffeta_core::material::Constant;
//!
//! let mgf2 = Arc::new(Constant::real("MgF2", 1.38));
//! let registry = MaterialRegistry::new().with(mgf2.clone());
//! let stack = LayerStack::quarter_wave_ar(550.0, mgf2.as_ref());
//! let coating = NavetteCoating::new(stack, registry);
//! ```
//!
//! # Units and conventions
//!
//! Lengths are nanometres, wavelengths nanometres, angles radians. Indices are
//! complex `n + ik` with `k >= 0` absorbing. `front` is the side the stack is
//! listed from. Powers follow `taffeta_core::fresnel::Power`: `R` and `T` are
//! power ratios, `R + T < 1` means absorption in the stack.
//!
//! # Failure
//!
//! [`taffeta_core::Coating::response`] returns a `Power`, not a `Result`, so
//! [`NavetteCoating`] answers a refused solve with the bare-interface Fresnel
//! split, counts it, keeps the error in [`NavetteCoating::last_error`] and
//! warns once on stderr. [`NavetteCoating::sample`] is the same solve with the
//! error returned.

mod coating;
mod error;
mod registry;
mod stack;

#[cfg(test)]
mod oracle;
#[cfg(test)]
mod tests;

pub use coating::{DEFAULT_CACHE_CAPACITY, NavetteCoating, NavetteSample};
pub use error::CoatingError;
pub use registry::MaterialRegistry;
pub use stack::{LayerSpec, LayerStack, quarter_wave_nm};
