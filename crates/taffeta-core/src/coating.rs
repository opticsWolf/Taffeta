// Follows Optiland, optiland/coatings.py (`BaseCoating`, `SimpleCoating`,
// `FresnelCoating`): translated, not copied.
//! Surface coatings: how much power is reflected and transmitted.
//!
//! A coating answers for one interface at one angle and wavelength. The
//! multilayer coatings in `taffeta-coatings` implement [`Coating`] over
//! navette; [`FresnelCoating`] is the bare interface. Polarization-resolved
//! (Jones) responses are planned; for now the tracer uses the unpolarized
//! average of the s and p values.

use crate::fresnel::{self, Index, Power};

/// Power reflectance and transmittance of a surface.
pub trait Coating: Send + Sync + core::fmt::Debug {
    /// Response for light arriving from `n1` onto `n2` with incidence cosine
    /// `cos_i`, at vacuum wavelength `wavelength_nm`.
    fn response(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index) -> Power;
}

/// The uncoated interface: Fresnel equations with complex indices.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct FresnelCoating;

impl Coating for FresnelCoating {
    fn response(&self, cos_i: f64, _wavelength_nm: f64, n1: Index, n2: Index) -> Power {
        fresnel::power(n1.re, n2, cos_i)
    }
}

/// Fixed reflectance and transmittance, independent of angle, wavelength
/// and polarization (Optiland's `SimpleCoating`). `R + T < 1` models loss.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IdealCoating {
    /// Power reflectance.
    pub reflectance: f64,
    /// Power transmittance.
    pub transmittance: f64,
}

impl IdealCoating {
    /// A lossless split with reflectance `r`.
    #[must_use]
    pub fn splitter(r: f64) -> Self {
        Self { reflectance: r, transmittance: 1.0 - r }
    }
}

impl Coating for IdealCoating {
    fn response(&self, _cos_i: f64, _wavelength_nm: f64, _n1: Index, _n2: Index) -> Power {
        let (r, t) = (self.reflectance, self.transmittance);
        Power { rs: r, rp: r, ts: t, tp: t }
    }
}
