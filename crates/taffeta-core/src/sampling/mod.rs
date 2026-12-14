//! Randomized quasi-Monte Carlo (Owen-scrambled Sobol) sampling and
//! stratification-preserving domain maps.
//!
//! This module provides the low-discrepancy point sequences and zero-rejection
//! domain mappings shared by stochastic waveguide sources and sampled
//! sequential analyses:
//!
//! - [`sobol`] — 32-bit Sobol sequences using the Joe–Kuo D6 direction numbers
//!   (up to [`MAX_SOBOL_DIMS`] dimensions) with hash-based Owen nested uniform
//!   scrambling, stateless point-by-index evaluation, and a Gray-code
//!   sequential iterator ([`SobolIter`]).
//! - [`maps`] — area- and measure-preserving maps from `[0, 1)^k` with no
//!   rejection: [`concentric_disk`] (Shirley–Chiu), [`rectangle`],
//!   [`field_cone`], [`wavelength_band`], and [`Spectrum`] (piecewise-linear
//!   inverse CDF).
//! - [`sequence`] — [`Sequence`] (`Pseudo` or `Sobol`) and [`SequenceIter`] so
//!   callers can switch between pseudo-random and scrambled Sobol streams
//!   under the same scramble seed.
//!
//! # Stratification guarantees
//!
//! All low-discrepancy stratification guarantees of the Sobol sequence hold
//! for runs of `2^m` points starting at index `0` (`index = 0..2^m`).
//! Non-power-of-two sample counts or strided subsequences break dyadic
//! elementary-interval stratification.

pub mod hero;
pub mod maps;
pub mod sequence;
pub mod sobol;
pub mod spectral;

pub use hero::{
    DEFAULT_HERO_WAVELENGTHS, HeroWavelengths, VISIBLE_LAMBDA_MAX_NM, VISIBLE_LAMBDA_MIN_NM, sample_shifted,
    sample_visible_wavelengths, visible_wavelengths_cdf, visible_wavelengths_pdf,
};
pub use maps::{Spectrum, concentric_disk, field_cone, rectangle, wavelength_band};
pub use sequence::{Sequence, SequenceIter};
pub use sobol::{MAX_SOBOL_DIMS, SobolIter, sobol_raw, sobol_scrambled, sobol_unscrambled};
pub use spectral::{
    DEFAULT_LINE_CUTOFF_FWHM, DiscreteSpacing, LineShape, SampleAllocation, SpacingAxis, SpectralLine, SpectralSource,
};
