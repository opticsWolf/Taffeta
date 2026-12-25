//! A catalogue material with an ISO 12123 index and dispersion shift.
//!
//! The shift follows the tolerancing design in `docs/plan-2026-12.md`:
//!
//! ```text
//! n'(λ) = n(λ) + Δn_d + (n(λ) − n_d)·k
//! ```
//!
//! where `n` is the base material, `n_d` its index at the helium d line and
//! `k` [`ShiftedMaterial::dispersion_scale`]. The scale is chosen so the
//! shifted Abbe number is `V_d·(1 + Δv_d %)` at the shifted `n_d`; the
//! imaginary part `k` of the complex index is left untouched, and the shape of
//! the dispersion curve (the partial dispersion) is preserved.

use std::sync::Arc;

use crate::error::{Error, Result};
use crate::fresnel::Index;
use crate::types::lines::{C, D, F};

use super::{Environment, Material};

/// A base material with a signed index shift at the d line and a dispersion
/// scale.
///
/// The formula is exact at the d line, where `n'(d) = n_d + Δn_d`, and the
/// `F−C` spread is multiplied by `1 + k`. Use
/// [`ShiftedMaterial::from_abbe_shift`] to construct one from the Format 1
/// `(delta_n, delta_vd_pct)` pair.
#[derive(Debug, Clone)]
pub struct ShiftedMaterial {
    /// The catalogue or constant material being shifted.
    pub base: Arc<dyn Material>,
    /// Signed index shift at the d line, `Δn_d`.
    pub delta_nd: f64,
    /// Multiplier `k` on the base material's dispersion departure
    /// `n(λ) − n_d`.
    pub dispersion_scale: f64,
}

impl ShiftedMaterial {
    /// A shift with explicit `Δn_d` and dispersion scale `k`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if either shift is not finite.
    pub fn new(base: Arc<dyn Material>, delta_nd: f64, dispersion_scale: f64) -> Result<Self> {
        if !delta_nd.is_finite() || !dispersion_scale.is_finite() {
            return Err(Error::InvalidParameter(format!(
                "a material shift must be finite, got Δn_d = {delta_nd} and dispersion scale {dispersion_scale}"
            )));
        }
        Ok(Self {
            base,
            delta_nd,
            dispersion_scale,
        })
    }

    /// The dispersion scale that turns a base material and an Abbe-number
    /// change in percent into the `k` of the shift formula.
    ///
    /// The shifted Abbe number is `V_d·(1 + delta_vd_pct / 100)` at the shifted
    /// `n_d`, with the shift fixed by
    ///
    /// ```text
    /// k = (n_d + Δn_d − 1) / ((n_d − 1)·(1 + Δv_d/100)) − 1.
    /// ```
    ///
    /// With a zero Abbe change, the scale compensates for the change in
    /// `n_d − 1` so the Abbe number stays fixed.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the shifts are not finite, if the base
    /// material has no finite dispersion (`V_d` is infinite or NaN), or if the
    /// Abbe change would divide by zero.
    pub fn dispersion_scale_for(base: &dyn Material, delta_nd: f64, delta_vd_pct: f64) -> Result<f64> {
        if !delta_nd.is_finite() || !delta_vd_pct.is_finite() {
            return Err(Error::InvalidParameter(format!(
                "a material shift must be finite, got Δn_d = {delta_nd} and ΔV_d = {delta_vd_pct} %"
            )));
        }
        if delta_nd == 0.0 && delta_vd_pct == 0.0 {
            return Ok(0.0);
        }
        let n_d = base.n(D);
        if !n_d.is_finite() {
            return Err(Error::InvalidParameter(format!(
                "{}: the base index at d is not finite (n_d = {n_d})",
                base.name()
            )));
        }
        let dispersion_factor = 1.0 + delta_vd_pct / 100.0;
        let denominator = (n_d - 1.0) * dispersion_factor;
        if !dispersion_factor.is_finite() || dispersion_factor == 0.0 || !denominator.is_finite() || denominator == 0.0
        {
            return Err(Error::InvalidParameter(format!(
                "{}: an Abbe-number change of {delta_vd_pct} % is not a finite scale",
                base.name()
            )));
        }
        if delta_vd_pct != 0.0 {
            let n_f = base.n(F);
            let n_c = base.n(C);
            let spread = n_f - n_c;
            if !(n_f.is_finite() && n_c.is_finite()) || spread == 0.0 || !spread.is_finite() {
                return Err(Error::InvalidParameter(format!(
                    "{}: the base material has no finite dispersion to scale (n_F − n_C = {spread})",
                    base.name()
                )));
            }
        }
        let scale = (n_d + delta_nd - 1.0) / denominator - 1.0;
        if !scale.is_finite() {
            return Err(Error::InvalidParameter(format!(
                "{}: the material shift does not produce a finite dispersion scale",
                base.name()
            )));
        }
        Ok(scale)
    }

    /// Builds a shift from the Format 1 pair `delta_n` and `delta_vd_pct`
    /// (percent), deriving the dispersion scale from the base material's d,
    /// F and C indices.
    ///
    /// # Errors
    /// See [`ShiftedMaterial::dispersion_scale_for`] and
    /// [`ShiftedMaterial::new`].
    pub fn from_abbe_shift(base: Arc<dyn Material>, delta_nd: f64, delta_vd_pct: f64) -> Result<Self> {
        let scale = Self::dispersion_scale_for(base.as_ref(), delta_nd, delta_vd_pct)?;
        Self::new(base, delta_nd, scale)
    }

    /// The shifted d-line index, `n_d + Δn_d`, or NaN if the base is undefined
    /// at the d line.
    #[must_use]
    pub fn n_d(&self) -> f64 {
        self.n(D)
    }

    fn is_identity(&self) -> bool {
        self.delta_nd == 0.0 && self.dispersion_scale == 0.0
    }

    /// Applies the shift to one base index, given the base index at the d line.
    #[inline]
    fn shift(&self, base: Index, base_n_d: f64) -> Index {
        if self.dispersion_scale == 0.0 {
            return Index::new(base.re + self.delta_nd, base.im);
        }
        Index::new(
            base.re + self.delta_nd + (base.re - base_n_d) * self.dispersion_scale,
            base.im,
        )
    }
}

impl Material for ShiftedMaterial {
    fn gradient(&self) -> Option<&super::GradientProfile> {
        self.base.gradient()
    }

    fn nk(&self, wavelength_nm: f64) -> Index {
        let index = self.base.nk(wavelength_nm);
        if self.is_identity() {
            return index;
        }
        let reference = if self.dispersion_scale == 0.0 {
            0.0
        } else {
            self.base.nk(D).re
        };
        self.shift(index, reference)
    }

    fn bulk_extinction(&self, wavelength_nm: f64) -> f64 {
        self.base.bulk_extinction(wavelength_nm)
    }

    fn nk_env(&self, wavelength_nm: f64, env: &Environment) -> Index {
        let index = self.base.nk_env(wavelength_nm, env);
        if self.is_identity() {
            return index;
        }
        let reference = if self.dispersion_scale == 0.0 {
            0.0
        } else {
            self.base.nk_env(D, env).re
        };
        self.shift(index, reference)
    }

    fn nk_on(&self, wavelengths_nm: &[f64]) -> Vec<Index> {
        let indices = self.base.nk_on(wavelengths_nm);
        if self.is_identity() {
            return indices;
        }
        let reference = if self.dispersion_scale == 0.0 {
            0.0
        } else {
            self.base.nk(D).re
        };
        indices.into_iter().map(|index| self.shift(index, reference)).collect()
    }

    fn name(&self) -> &str {
        self.base.name()
    }

    fn validity_nm(&self) -> Option<(f64, f64)> {
        self.base.validity_nm()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

    /// A simple linear-in-1/λ glass with an imaginary part, for exact checks.
    #[derive(Debug)]
    struct LinearGlass {
        a: f64,
        b: f64,
        extinction: f64,
    }

    impl Material for LinearGlass {
        fn nk(&self, wavelength_nm: f64) -> Index {
            Index::new(self.a + self.b / wavelength_nm, self.extinction)
        }

        fn name(&self) -> &str {
            "linear glass"
        }
    }

    fn base_material() -> Arc<dyn Material> {
        Arc::new(LinearGlass {
            a: 1.4,
            b: 60.0,
            extinction: 0.002,
        })
    }

    #[test]
    fn zero_shift_is_bit_identical_to_the_base() -> TestResult {
        let base = base_material();
        let shifted = ShiftedMaterial::new(Arc::clone(&base), 0.0, 0.0)?;
        for wavelength in [365.0, 486.1327, D, 656.2725, 1064.0] {
            let a = base.nk(wavelength);
            let b = shifted.nk(wavelength);
            assert_eq!(a.re.to_bits(), b.re.to_bits(), "real index at {wavelength} nm");
            assert_eq!(a.im.to_bits(), b.im.to_bits(), "imaginary index at {wavelength} nm");
        }
        let grid = [400.0, D, 700.0];
        assert_eq!(shifted.nk_on(&grid), base.nk_on(&grid));
        Ok(())
    }

    #[test]
    fn shifts_without_dispersion_work_outside_the_d_line_domain() -> TestResult {
        #[derive(Debug)]
        struct NarrowBand;

        impl Material for NarrowBand {
            fn nk(&self, wavelength_nm: f64) -> Index {
                Index::new(if wavelength_nm == 633.0 { -0.0 } else { f64::NAN }, 0.1)
            }

            fn name(&self) -> &str {
                "narrow band"
            }
        }

        let base: Arc<dyn Material> = Arc::new(NarrowBand);
        let identity = ShiftedMaterial::from_abbe_shift(Arc::clone(&base), 0.0, 0.0)?;
        assert_eq!(identity.n(633.0).to_bits(), (-0.0_f64).to_bits());
        assert_eq!(identity.nk_on(&[633.0])[0].re.to_bits(), (-0.0_f64).to_bits());
        let shifted = ShiftedMaterial::new(base, 0.01, 0.0)?;
        assert_eq!(shifted.nk(633.0), Index::new(0.01, 0.1));
        Ok(())
    }

    #[test]
    fn the_d_line_shift_is_exact_and_the_imaginary_part_is_untouched() -> TestResult {
        let base = base_material();
        let delta_n = 2.5e-4;
        let shifted = ShiftedMaterial::new(Arc::clone(&base), delta_n, 0.13)?;
        let expected_d = base.n(D) + delta_n;
        assert_eq!(shifted.n(D).to_bits(), expected_d.to_bits());
        assert_eq!(shifted.nk(D).im.to_bits(), base.nk(D).im.to_bits());
        assert!((shifted.n_d() - expected_d).abs() < 1e-15);
        // Off the d line the formula is exact as well.
        let wavelength = 486.1327;
        let expected = base.n(wavelength) + delta_n + (base.n(wavelength) - base.n(D)) * 0.13;
        assert!((shifted.n(wavelength) - expected).abs() < 1e-14);
        assert_eq!(shifted.nk(wavelength).im.to_bits(), base.nk(wavelength).im.to_bits());
        Ok(())
    }

    #[test]
    fn the_abbe_shift_scales_the_f_minus_c_spread() -> TestResult {
        let base = base_material();
        let delta_n = 0.0003;
        let delta_vd_pct = 2.5;
        let shifted = ShiftedMaterial::from_abbe_shift(Arc::clone(&base), delta_n, delta_vd_pct)?;
        let base_vd = (base.n(D) - 1.0) / (base.n(F) - base.n(C));
        let shifted_vd = (shifted.n(D) - 1.0) / (shifted.n(F) - shifted.n(C));
        let target = base_vd * (1.0 + delta_vd_pct / 100.0);
        assert!(
            (shifted_vd - target).abs() <= 1e-12 * target.abs(),
            "V_d = {shifted_vd}, target {target}"
        );
        let base_spread = base.n(F) - base.n(C);
        let shifted_spread = shifted.n(F) - shifted.n(C);
        let ratio = shifted_spread / base_spread;
        let expected_ratio = (base.n(D) + delta_n - 1.0) / ((base.n(D) - 1.0) * (1.0 + delta_vd_pct / 100.0));
        assert!(
            (ratio - expected_ratio).abs() < 1e-12,
            "spread ratio {ratio} vs {expected_ratio}"
        );
        // Partial dispersion is preserved because every departure is scaled by one k.
        let p_gf = |m: &dyn Material| {
            use crate::types::lines::G;
            (m.n(G) - m.n(F)) / (m.n(F) - m.n(C))
        };
        assert!((p_gf(&shifted) - p_gf(base.as_ref())).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn a_material_without_dispersion_is_refused_for_an_abbe_shift() {
        let flat: Arc<dyn Material> = Arc::new(super::super::Constant::real("flat", 1.5));
        assert!(ShiftedMaterial::from_abbe_shift(Arc::clone(&flat), 1e-4, 1.0).is_err());
        // A zero shift is always the identity, even for vacuum or a constant.
        let identity = ShiftedMaterial::from_abbe_shift(flat, 0.0, 0.0);
        assert!(identity.is_ok());
    }

    #[test]
    fn non_finite_or_degenerate_shifts_are_rejected() {
        let base = base_material();
        assert!(ShiftedMaterial::new(Arc::clone(&base), f64::NAN, 0.0).is_err());
        assert!(ShiftedMaterial::new(Arc::clone(&base), 0.0, f64::INFINITY).is_err());
        assert!(ShiftedMaterial::from_abbe_shift(Arc::clone(&base), 0.0, -100.0).is_err());
        assert!(ShiftedMaterial::from_abbe_shift(base, f64::NAN, 0.0).is_err());
    }
}
