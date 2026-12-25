//! Gradient-index media: an index that varies with position.
//!
//! A [`GradientMedium`] is an ordinary [`Material`] — its base, which carries
//! the dispersion — plus a [`GradientProfile`] of the departure from it. The
//! position is measured in the local frame of the surface the medium starts
//! at: the origin is that surface's vertex and `z` runs along its axis.
//!
//! ```text
//! index form:          n(x, y, z)  = n_base + δ(x, y, z)
//! squared-index form:  n²(x, y, z) = n_base² + δ(x, y, z)
//!
//! δ = b·r + Σ R_i·r^2i + Σ X_i·x^i + Σ Y_i·y^i + Σ Z_i·z^i,   r² = x² + y²
//! ```
//!
//! [`Material::nk`] answers the index at the vertex. Code that knows about
//! gradients asks [`Material::gradient`] and evaluates the profile where the
//! ray is.

use std::sync::Arc;

use super::{Environment, Material};
use crate::error::{Error, Result};
use crate::fresnel::Index;
use crate::types::Vec3;

/// What the departure of a [`GradientProfile`] is added to.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum GradientForm {
    /// The departure is added to the index `n`.
    #[default]
    Index,
    /// The departure is added to the squared index `n²`.
    IndexSquared,
}

/// The departure of an index from its value at the vertex.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct GradientProfile {
    /// Whether the departure is added to `n` or to `n²`.
    pub form: GradientForm,
    /// Coefficient of `r`, in 1/mm.
    pub radial_linear: f64,
    /// Coefficients of `r², r⁴, …`, in 1/mm^2i.
    pub radial_even: Vec<f64>,
    /// Coefficients of `x, x², …`, in 1/mm^i.
    pub x: Vec<f64>,
    /// Coefficients of `y, y², …`, in 1/mm^i.
    pub y: Vec<f64>,
    /// Coefficients of `z, z², …`, in 1/mm^i.
    pub z: Vec<f64>,
}

/// `Σ a_i·v^i` for `i = 1, 2, …`, with its first two derivatives.
fn series(coefficients: &[f64], v: f64) -> (f64, f64, f64) {
    let (mut value, mut first, mut second) = (0.0, 0.0, 0.0);
    for &a in coefficients.iter().rev() {
        // Horner on `p(v) = v·(a₁ + v·(a₂ + …))`.
        let inner = a + value;
        let inner_first = first;
        let inner_second = second;
        value = v * inner;
        first = inner + v * inner_first;
        second = 2.0 * inner_first + v * inner_second;
    }
    (value, first, second)
}

impl GradientProfile {
    /// A radial profile `δ = Σ R_i·r^2i`.
    #[must_use]
    pub fn radial(form: GradientForm, radial_even: Vec<f64>) -> Self {
        Self {
            form,
            radial_even,
            ..Self::default()
        }
    }

    /// An axial profile `δ = Σ Z_i·z^i`.
    #[must_use]
    pub fn axial(form: GradientForm, z: Vec<f64>) -> Self {
        Self {
            form,
            z,
            ..Self::default()
        }
    }

    /// Checks that every coefficient is finite.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] otherwise.
    pub fn validate(&self) -> Result<()> {
        let all = self
            .radial_even
            .iter()
            .chain(&self.x)
            .chain(&self.y)
            .chain(&self.z)
            .chain(core::iter::once(&self.radial_linear));
        if all.into_iter().all(|a| a.is_finite()) {
            Ok(())
        } else {
            Err(Error::InvalidParameter("gradient coefficients must be finite".into()))
        }
    }

    /// Whether every coefficient is zero, so the medium is homogeneous.
    #[must_use]
    pub fn is_uniform(&self) -> bool {
        self.radial_linear == 0.0
            && [&self.radial_even, &self.x, &self.y, &self.z]
                .iter()
                .all(|terms| terms.iter().all(|&a| a == 0.0))
    }

    /// The departure `δ` and its gradient at the local point `p`.
    #[must_use]
    pub fn departure(&self, p: &Vec3) -> (f64, Vec3) {
        let r2 = p.x * p.x + p.y * p.y;
        let (radial, d_radial, _) = series(&self.radial_even, r2);
        let (x, dx, _) = series(&self.x, p.x);
        let (y, dy, _) = series(&self.y, p.y);
        let (z, dz, _) = series(&self.z, p.z);
        let mut value = radial + x + y + z;
        let mut slope = Vec3::new(2.0 * d_radial * p.x + dx, 2.0 * d_radial * p.y + dy, dz);
        if self.radial_linear != 0.0 {
            let r = r2.sqrt();
            value += self.radial_linear * r;
            // The gradient of `r` has no direction on the axis; its mean there
            // is zero.
            if r > 0.0 {
                slope.x += self.radial_linear * p.x / r;
                slope.y += self.radial_linear * p.y / r;
            }
        }
        (value, slope)
    }

    /// The index at the local point `p`, for a vertex index `n0`. NaN where
    /// the profile gives no real index.
    #[must_use]
    pub fn index(&self, n0: f64, p: &Vec3) -> f64 {
        let (departure, _) = self.departure(p);
        match self.form {
            GradientForm::Index => n0 + departure,
            GradientForm::IndexSquared => (n0 * n0 + departure).sqrt(),
        }
    }

    /// `n²` and `∇(n²)` at the local point `p`, which is what the ray
    /// equation reads.
    #[must_use]
    pub fn squared(&self, n0: f64, p: &Vec3) -> (f64, Vec3) {
        let (departure, slope) = self.departure(p);
        match self.form {
            GradientForm::Index => {
                let n = n0 + departure;
                (n * n, slope * (2.0 * n))
            }
            GradientForm::IndexSquared => (n0 * n0 + departure, slope),
        }
    }

    /// The index on the axis at depth `z`, with its transverse second
    /// derivatives `∂²n/∂x²` and `∂²n/∂y²`.
    ///
    /// This is the first-order description of the medium. Terms linear in `x`,
    /// `y` or `r` bend the axis rather than focus the light and are left out.
    #[must_use]
    pub fn on_axis(&self, n0: f64, z: f64) -> (f64, f64, f64) {
        let n = self.index(n0, &Vec3::new(0.0, 0.0, z));
        let quadratic = |terms: &[f64]| terms.get(1).copied().unwrap_or(0.0);
        let radial = self.radial_even.first().copied().unwrap_or(0.0);
        let (x, y) = (2.0 * (radial + quadratic(&self.x)), 2.0 * (radial + quadratic(&self.y)));
        match self.form {
            GradientForm::Index => (n, x, y),
            GradientForm::IndexSquared => (n, x / (2.0 * n), y / (2.0 * n)),
        }
    }
}

/// A material whose index varies with position.
#[derive(Debug, Clone)]
pub struct GradientMedium {
    name: String,
    base: Arc<dyn Material>,
    profile: GradientProfile,
}

impl GradientMedium {
    /// A gradient on a base material, which gives the index at the vertex at
    /// every wavelength.
    ///
    /// The departure itself is taken to be the same at all wavelengths.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if a coefficient is not finite, or the base
    /// is itself a gradient medium.
    pub fn new(name: impl Into<String>, base: Arc<dyn Material>, profile: GradientProfile) -> Result<Self> {
        profile.validate()?;
        if base.gradient().is_some() {
            return Err(Error::InvalidParameter(
                "the base of a gradient medium must be homogeneous".into(),
            ));
        }
        Ok(Self {
            name: name.into(),
            base,
            profile,
        })
    }

    /// The material at the vertex.
    #[must_use]
    pub fn base(&self) -> &Arc<dyn Material> {
        &self.base
    }

    /// The departure from it.
    #[must_use]
    pub fn profile(&self) -> &GradientProfile {
        &self.profile
    }
}

impl Material for GradientMedium {
    fn nk(&self, wavelength_nm: f64) -> Index {
        self.base.nk(wavelength_nm)
    }

    fn nk_env(&self, wavelength_nm: f64, env: &Environment) -> Index {
        self.base.nk_env(wavelength_nm, env)
    }

    fn bulk_extinction(&self, wavelength_nm: f64) -> f64 {
        self.base.bulk_extinction(wavelength_nm)
    }

    fn name(&self) -> &str {
        &self.name
    }

    fn validity_nm(&self) -> Option<(f64, f64)> {
        self.base.validity_nm()
    }

    fn gradient(&self) -> Option<&GradientProfile> {
        Some(&self.profile)
    }

    fn gradient_base(&self) -> Option<&Arc<dyn Material>> {
        Some(&self.base)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::material::Constant;

    fn profile(form: GradientForm) -> GradientProfile {
        GradientProfile {
            form,
            radial_linear: 1e-4,
            radial_even: vec![-2e-3, 1e-6],
            x: vec![1e-4, 2e-5],
            y: vec![-3e-4],
            z: vec![4e-4, -5e-6, 1e-7],
        }
    }

    #[test]
    fn the_gradient_of_the_squared_index_matches_differences() {
        for form in [GradientForm::Index, GradientForm::IndexSquared] {
            let g = profile(form);
            let p = Vec3::new(1.3, -0.7, 4.0);
            let (value, slope) = g.squared(1.6, &p);
            assert!((value.sqrt() - g.index(1.6, &p)).abs() < 1e-14);
            let h = 1e-5;
            for (axis, step) in [(0, Vec3::x()), (1, Vec3::y()), (2, Vec3::z())] {
                let up = g.squared(1.6, &(p + step * h)).0;
                let down = g.squared(1.6, &(p - step * h)).0;
                assert!((slope[axis] - (up - down) / (2.0 * h)).abs() < 1e-9);
            }
        }
    }

    #[test]
    fn a_gradient_medium_keeps_its_base_at_the_vertex() -> Result<()> {
        let medium = GradientMedium::new(
            "rod",
            Arc::new(Constant::real("base", 1.6)),
            GradientProfile::radial(GradientForm::Index, vec![-1e-3]),
        )?;
        assert_eq!(medium.n(550.0), 1.6);
        assert!(medium.gradient().is_some());
        assert!(GradientMedium::new("nested", Arc::new(medium), GradientProfile::default()).is_err());
        assert!(GradientProfile::default().is_uniform());
        Ok(())
    }
}
