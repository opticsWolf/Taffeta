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
//!   It solves navette per call (with an exact-key cache), which is right for a
//!   single-shot query and too slow for a trace.
//! - [`CoatingLut`] is the same coating tabulated once over an angle ×
//!   wavelength grid and read back by allocation-free bilinear interpolation
//!   (~130 ns per response against 10.8 µs for a navette solve), with the
//!   interpolation
//!   error measured and reported at build time, the s/p amplitudes in navette's
//!   convention (which is [`taffeta_core::polarization`]'s), and
//!   [`CoatingLut::jones`] for the Jones matrices of a hit.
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
//! Real film materials with dispersion and absorption are in
//! `taffeta_materials`, by name: `MaterialRegistry::new().with(film("TiO2")?)`.
//! A solve outside a film's wavelength range is an error.
//!
//! # Units and conventions
//!
//! Lengths are nanometres, wavelengths nanometres, angles radians. Indices are
//! complex `n + ik` with `k >= 0` absorbing. `front` is the side the stack is
//! listed from. Powers follow `taffeta_core::fresnel::Power`: `R` and `T` are
//! power ratios, `R + T < 1` means absorption in the stack.
//!
//! The complex amplitudes are navette's, untouched. That is Macleod's
//! convention, which is also [`taffeta_core::polarization`]'s: the p axis is
//! not flipped by a reflection, so `r_p = +r_s` at normal incidence, and `t_p`
//! is the *tangential*-field ratio — `cosθ₂/cosθ₁` times the field one. A
//! matrix acts on fields, so it undoes that factor:
//! [`taffeta_core::polarization::JonesMatrix::from_coating_amplitudes`], and
//! hence [`CoatingLut::jones`], applies `·cosθ₁/cosθ₂`, and takes the limit
//! zero at and beyond the critical angle of a lossless exit medium, where the
//! exit cosine vanishes and nothing is transmitted.
//!
//! # Failure
//!
//! [`taffeta_core::Coating::response`] returns a `Power`, not a `Result`, so
//! [`NavetteCoating`] answers a refused solve with the bare-interface Fresnel
//! split, counts it, keeps the error in [`NavetteCoating::last_error`] and
//! warns once on stderr. [`NavetteCoating::sample`] is the same solve with the
//! error returned.
//!
//! A [`CoatingLut`] adds one more failure mode of its own: a query outside its
//! grid, or from ambient media other than the tabulated ones, is answered by
//! the exact path and counted in [`CoatingLut::fallbacks`] — never clamped
//! silently.
//!
//! # The two doors that say more
//!
//! [`taffeta_core::Coating`] has two optional doors beside `response`, and both
//! types here override them:
//!
//! - [`taffeta_core::Coating::amplitudes`] answers with the four amplitudes in
//!   the *field* normalization of [`taffeta_core::fresnel::Amplitudes`] — the
//!   tangential `t_p` above carried to the field one — so a caller that wants
//!   the phase of a hit, rather than its power, does not have to know which
//!   kind of coating it holds.
//! - [`taffeta_core::Coating::try_response`] answers with the refusal instead of
//!   a stand-in: [`NavetteCoating`] returns the solve's own error, and
//!   [`CoatingLut`] returns `OutOfRange` for a query its table cannot serve.
//!   Neither falls back, so a caller can tell an answer from a stand-in; the
//!   always-answering doors above keep working as they did.

mod catalogue;
mod coating;
mod entrance;
mod error;
mod lut;
mod metal;
mod phase_design;
mod registry;
mod stack;

#[cfg(test)]
mod lut_tests;
#[cfg(test)]
mod oracle;
#[cfg(test)]
mod tests;

pub use catalogue::CoatingCatalogue;
pub use coating::{DEFAULT_CACHE_CAPACITY, NavetteCoating, NavetteSample};
pub use entrance::EntranceLut;
pub use error::CoatingError;
pub use lut::{
    CoatingLut, CoatingLutBuilder, CriticalBand, DEFAULT_ANGLE_INTERVALS, DEFAULT_CRITICAL_NODES,
    DEFAULT_GRAZING_NODES, DEFAULT_MAX_NODES, DEFAULT_WAVELENGTH_FIRST_NM, DEFAULT_WAVELENGTH_LAST_NM,
    DEFAULT_WAVELENGTH_STEP_NM, LOG_POLAR_MIN_MODULUS, PHASE_MIN_MODULUS,
};
pub use metal::MetalMirror;
pub use phase_design::{PhaseCoatingDesign, PhaseCoatingSpec, PhaseLayer, optimize_phase_coating};
pub use registry::MaterialRegistry;
pub use stack::{LayerSpec, LayerStack, quarter_wave_nm};
