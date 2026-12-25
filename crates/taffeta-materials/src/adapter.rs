//! The seam between navette's grid-based `Dispersion` and Taffeta's
//! [`Material`].
//!
//! [navette](https://crates.io/crates/navette) evaluates a whole wavelength
//! grid in one call —
//! [`Dispersion::nk`] — because that is
//! what a thin-film solve wants. Taffeta's [`Material`] answers one
//! wavelength at a time, because that is what a ray tracer wants.
//! [`NavetteMaterial`] is the adapter: it holds a model, a display name and an
//! optional validity range, evaluates one-point grids for `nk`, and hands the
//! whole grid to the model for
//! [`Material::nk_on`].
//!
//! Undefined results are NaN, as everywhere in Taffeta: a formula asked for a
//! wavelength inside an absorption resonance, or a table asked outside its
//! samples under the strict policy, gives NaN and
//! [`Material::nk_checked`]
//! turns that — and a declared out-of-range wavelength — into an error. The
//! adapter does not add a policy of its own.
//!
//! `BoxedDispersion` keeps a heterogenous catalog possible: the AGF parser
//! picks a model per formula code, so it returns one type behind a box, which
//! is itself a `Dispersion` and goes through the same adapter.

use std::fmt;

use navette::materials::Dispersion;
use ndarray::{Array1, ArrayView1};
use taffeta_core::fresnel::Index;
use taffeta_core::material::Material;

use crate::table::SampleTable;

/// Map a formula written for one wavelength over a whole grid, in nm.
pub(crate) fn map_nm<F>(wavelength_nm: ArrayView1<f64>, f: F) -> Array1<Index>
where
    F: Fn(f64) -> Index + Send + Sync,
{
    wavelength_nm.mapv(f)
}

/// A navette dispersion model with a display name and a validity range.
///
/// This is how every formula, table and catalog entry in this crate reaches a
/// tracer: `D` is any
/// [navette model](navette::materials::Dispersion) — a
/// [`navette::materials::Model`], a navette kernel wrapper, or one of this
/// crate's own `Dispersion` implementations for the formulas navette does not
/// carry.
///
/// `nk` evaluates a one-point grid; `nk_on` passes the whole grid in a single
/// call, which is what a thin-film solve asks for and where navette's
/// vectorised kernels pay off.
#[derive(Debug, Clone, PartialEq)]
pub struct NavetteMaterial<D> {
    name: String,
    model: D,
    validity_nm: Option<(f64, f64)>,
    stated_nd_vd: Option<(f64, f64)>,
    bulk_extinction: Option<SampleTable>,
}

impl<D: Dispersion> NavetteMaterial<D> {
    /// Wrap a model, without a declared validity range.
    #[must_use]
    pub fn new(name: impl Into<String>, model: D) -> Self {
        Self {
            name: name.into(),
            model,
            validity_nm: None,
            stated_nd_vd: None,
            bulk_extinction: None,
        }
    }

    /// Declare the wavelength range (nm) the model was fitted over.
    #[must_use]
    pub fn with_validity(mut self, lo_nm: f64, hi_nm: f64) -> Self {
        self.validity_nm = Some((lo_nm, hi_nm));
        self
    }

    /// Keep the `d`-line index and the Abbe number the model was fitted to; see
    /// [`Material::stated_nd_vd`].
    #[must_use]
    pub fn with_stated_nd_vd(mut self, nd: f64, vd: f64) -> Self {
        self.stated_nd_vd = Some((nd, vd));
        self
    }

    /// Keep the measured extinction of the bulk, which the model itself does not
    /// have; see [`Material::bulk_extinction`]. The index stays as it is.
    #[must_use]
    pub fn with_bulk_extinction(mut self, k: SampleTable) -> Self {
        self.bulk_extinction = Some(k);
        self
    }

    /// The wrapped model.
    #[must_use]
    pub fn model(&self) -> &D {
        &self.model
    }
}

impl<D: Dispersion + Send + Sync + fmt::Debug> Material for NavetteMaterial<D> {
    fn nk(&self, wavelength_nm: f64) -> Index {
        let grid = [wavelength_nm];
        self.model
            .nk(ArrayView1::from(&grid))
            .first()
            .copied()
            .unwrap_or(Index::new(f64::NAN, 0.0))
    }

    fn nk_on(&self, wavelengths_nm: &[f64]) -> Vec<Index> {
        if wavelengths_nm.is_empty() {
            return Vec::new();
        }
        // A view, not a copy: navette only reads the grid.
        self.model.nk(ArrayView1::from(wavelengths_nm)).to_vec()
    }

    fn name(&self) -> &str {
        &self.name
    }

    fn validity_nm(&self) -> Option<(f64, f64)> {
        self.validity_nm
    }

    fn bulk_extinction(&self, wavelength_nm: f64) -> f64 {
        match &self.bulk_extinction {
            Some(k) => k.value(wavelength_nm),
            None => self.nk(wavelength_nm).im,
        }
    }

    fn stated_nd_vd(&self) -> Option<(f64, f64)> {
        self.stated_nd_vd
    }
}

/// A wavelength-independent complex index, evaluated by navette's `konstant`
/// kernel.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct ConstantIndex {
    /// Real part `n`.
    pub n: f64,
    /// Extinction coefficient `k >= 0`; absorbing when positive.
    pub k: f64,
}

impl ConstantIndex {
    /// A non-absorbing index.
    #[must_use]
    pub fn real(n: f64) -> Self {
        Self { n, k: 0.0 }
    }

    /// An absorbing index.
    #[must_use]
    pub fn absorbing(n: f64, k: f64) -> Self {
        Self { n, k }
    }

    /// Wrap it as a named material.
    #[must_use]
    pub fn material(self, name: impl Into<String>) -> NavetteMaterial<Self> {
        NavetteMaterial::new(name, self)
    }
}

impl Dispersion for ConstantIndex {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        navette::materials::table::konstant_nk(wavelength_nm, self.n, self.k)
    }
}

/// One dispersion model behind a pointer, so a loader can return models of
/// different shapes from one function.
pub struct BoxedDispersion(Box<dyn Dispersion + Send + Sync>);

impl BoxedDispersion {
    /// Box a model.
    #[must_use]
    pub fn new<D: Dispersion + Send + Sync + 'static>(model: D) -> Self {
        Self(Box::new(model))
    }
}

impl fmt::Debug for BoxedDispersion {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str("BoxedDispersion")
    }
}

impl Dispersion for BoxedDispersion {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        self.0.nk(wavelength_nm)
    }
}

#[cfg(test)]
mod tests {
    use navette::materials::Model;

    use super::*;

    #[test]
    fn one_point_and_a_grid_agree() {
        let material = NavetteMaterial::new(
            "N-BK7",
            Model::Sellmeier {
                b: [1.039_612_12, 0.231_792_344, 1.010_469_45],
                c: [0.006_000_698_67, 0.020_017_914_4, 103.560_653],
            },
        );
        let grid = [400.0, 550.0, 700.0];
        let on_grid = material.nk_on(&grid);
        assert_eq!(on_grid.len(), 3);
        for (index, wavelength_nm) in on_grid.iter().zip(grid) {
            assert_eq!(*index, material.nk(wavelength_nm));
        }
        assert_eq!(material.validity_nm(), None);
        assert!(material.nk_on(&[]).is_empty());
    }

    #[test]
    fn the_adapter_reports_its_name_and_range() {
        let material = NavetteMaterial::new("test", ConstantIndex::real(1.5)).with_validity(400.0, 700.0);
        assert_eq!(material.name(), "test");
        assert_eq!(material.validity_nm(), Some((400.0, 700.0)));
        assert!(material.nk_checked(500.0).is_ok());
        assert!(material.nk_checked(800.0).is_err());
        assert_eq!(ConstantIndex::real(1.5).material("flat").n(600.0), 1.5);
    }

    #[test]
    fn a_boxed_model_still_evaluates() {
        let boxed = BoxedDispersion::new(ConstantIndex::absorbing(2.0, 0.1));
        let material = NavetteMaterial::new("boxed", boxed);
        let index = material.nk(500.0);
        assert!((index.re - 2.0).abs() < 1e-15 && (index.im - 0.1).abs() < 1e-15);
        assert_eq!(format!("{:?}", material.model()), "BoxedDispersion");
    }
}
