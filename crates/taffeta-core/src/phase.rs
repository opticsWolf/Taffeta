// Follows Optiland, optiland/phase/base.py (`BasePhaseProfile`) and
// optiland/phase/radial.py: translated, not copied.
//! Phase profiles of diffractive surfaces.
//!
//! A profile gives the phase Φ(x, y) in radians that the first diffraction
//! order picks up; order `m` gets `m·Φ`. The tracer only needs ∇Φ, which
//! [`crate::snell::diffract`] turns into a direction.

use crate::types::Vec3;

/// Phase added by a diffractive surface, in the surface's local frame.
pub trait PhaseProfile: Send + Sync + core::fmt::Debug {
    /// Phase in radians for order +1 at local (x, y) mm.
    fn phase(&self, x: f64, y: f64, wavelength_nm: f64) -> f64;

    /// In-plane gradient ∇Φ in rad/mm for order +1 (z component zero).
    fn phase_gradient(&self, x: f64, y: f64, wavelength_nm: f64) -> Vec3;

    /// In-plane second partials `(∂²Φ/∂x², ∂²Φ/∂x∂y, ∂²Φ/∂y²)` in rad/mm² for
    /// order +1.
    ///
    /// Defaults to `(0, 0, 0)` (exact for constant-period gratings). Curved
    /// phase profiles such as [`RadialPhase`] override this with exact analytic
    /// derivatives for ray-differential transport.
    fn phase_hessian(&self, _x: f64, _y: f64, _wavelength_nm: f64) -> (f64, f64, f64) {
        (0.0, 0.0, 0.0)
    }

    /// Paraxial optical power of order +1 in 1/mm (0 for gratings).
    fn paraxial_power(&self, _wavelength_nm: f64) -> f64 {
        0.0
    }

    /// The grating prescription, when this phase is a [`LinearGrating`].
    fn linear_grating(&self) -> Option<&LinearGrating> {
        None
    }

    /// The radial prescription, when this phase is a [`RadialPhase`].
    fn radial_phase(&self) -> Option<&RadialPhase> {
        None
    }
}

/// A straight-line grating: period `Λ` and grating vector at `angle` from
/// local +x. `Φ = 2π (x cos α + y sin α) / Λ`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LinearGrating {
    /// Period in mm.
    pub period_mm: f64,
    /// Direction of the grating vector, radians from local +x.
    pub angle_rad: f64,
}

impl LinearGrating {
    /// Grating with the vector along local +x.
    #[must_use]
    pub const fn along_x(period_mm: f64) -> Self {
        Self {
            period_mm,
            angle_rad: 0.0,
        }
    }

    /// Grating vector magnitude 2π/Λ in rad/mm.
    #[must_use]
    pub fn k(&self) -> f64 {
        core::f64::consts::TAU / self.period_mm
    }
}

impl PhaseProfile for LinearGrating {
    fn linear_grating(&self) -> Option<&LinearGrating> {
        Some(self)
    }

    fn phase(&self, x: f64, y: f64, _wavelength_nm: f64) -> f64 {
        self.k() * (x * self.angle_rad.cos() + y * self.angle_rad.sin())
    }

    fn phase_gradient(&self, _x: f64, _y: f64, _wavelength_nm: f64) -> Vec3 {
        Vec3::new(self.angle_rad.cos(), self.angle_rad.sin(), 0.0) * self.k()
    }
}

/// Rotationally symmetric phase `Φ = Σ aᵢ (r/ρ)^(2i)`, i = 1, 2, …
/// (Zemax "binary 2" style), with `a` in radians and normalization radius ρ.
#[derive(Debug, Clone, PartialEq)]
pub struct RadialPhase {
    /// Coefficients a₁, a₂, … in radians.
    pub coefficients: Vec<f64>,
    /// Normalization radius ρ in mm.
    pub norm_radius_mm: f64,
}

impl RadialPhase {
    /// The quadratic phase of an ideal thin lens of focal length `f` (mm) at
    /// the design wavelength: `Φ = −π r² / (λ f)`.
    #[must_use]
    pub fn lens(focal_length_mm: f64, design_wavelength_nm: f64) -> Self {
        let lambda_mm = design_wavelength_nm * 1e-6;
        Self {
            coefficients: vec![-core::f64::consts::PI / (lambda_mm * focal_length_mm)],
            norm_radius_mm: 1.0,
        }
    }

    /// dΦ/d(r²).
    fn d_phase_d_r2(&self, r2: f64) -> f64 {
        let rho2 = self.norm_radius_mm * self.norm_radius_mm;
        let u = r2 / rho2;
        let mut sum = 0.0;
        let mut u_pow = 1.0; // u^(i-1)
        for (i, a) in self.coefficients.iter().enumerate() {
            sum += a * (i as f64 + 1.0) * u_pow;
            u_pow *= u;
        }
        sum / rho2
    }
    /// dΦ/d(r²) and d²Φ/d(r²)².
    fn d_phase_d_r2_and_second(&self, r2: f64) -> (f64, f64) {
        let rho2 = self.norm_radius_mm * self.norm_radius_mm;
        let u = r2 / rho2;
        let mut sum1 = 0.0;
        let mut sum2 = 0.0;
        let mut u_pow = 1.0; // u^(i-1)
        let mut u_pow2 = 1.0; // u^(i-2)
        for (idx, &a) in self.coefficients.iter().enumerate() {
            let i = idx as f64 + 1.0;
            sum1 += a * i * u_pow;
            u_pow *= u;
            if idx >= 1 {
                sum2 += a * i * (i - 1.0) * u_pow2;
                u_pow2 *= u;
            }
        }
        (sum1 / rho2, sum2 / (rho2 * rho2))
    }
}

impl PhaseProfile for RadialPhase {
    fn radial_phase(&self) -> Option<&RadialPhase> {
        Some(self)
    }

    fn phase(&self, x: f64, y: f64, _wavelength_nm: f64) -> f64 {
        let u = (x * x + y * y) / (self.norm_radius_mm * self.norm_radius_mm);
        let mut u_pow = u;
        let mut sum = 0.0;
        for a in &self.coefficients {
            sum += a * u_pow;
            u_pow *= u;
        }
        sum
    }

    fn phase_gradient(&self, x: f64, y: f64, _wavelength_nm: f64) -> Vec3 {
        // ∇Φ = dΦ/d(r²) · (2x, 2y)
        let g = 2.0 * self.d_phase_d_r2(x * x + y * y);
        Vec3::new(g * x, g * y, 0.0)
    }

    fn phase_hessian(&self, x: f64, y: f64, _wavelength_nm: f64) -> (f64, f64, f64) {
        let (fp, fpp) = self.d_phase_d_r2_and_second(x * x + y * y);
        let two_fp = 2.0 * fp;
        let four_fpp = 4.0 * fpp;
        (two_fp + four_fpp * x * x, four_fpp * x * y, two_fp + four_fpp * y * y)
    }

    fn paraxial_power(&self, wavelength_nm: f64) -> f64 {
        // A lens phase −π r²/(λ f) has a₁/ρ² = −π/(λ f).
        let a1 = self.coefficients.first().copied().unwrap_or(0.0);
        -a1 * wavelength_nm * 1e-6 / (core::f64::consts::PI * self.norm_radius_mm * self.norm_radius_mm)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grating_gradient_is_constant_k() {
        let g = LinearGrating {
            period_mm: 380e-6,
            angle_rad: core::f64::consts::FRAC_PI_2,
        };
        let v = g.phase_gradient(3.0, -2.0, 532.0);
        assert!(v.x.abs() < 1e-6 && (v.y - g.k()).abs() < 1e-9 && v.z == 0.0);
    }

    #[test]
    fn radial_gradient_matches_finite_difference() {
        let p = RadialPhase {
            coefficients: vec![-120.0, 15.0, -2.0],
            norm_radius_mm: 5.0,
        };
        let (x, y, h) = (1.7, -2.3, 1e-6);
        let gx = (p.phase(x + h, y, 550.0) - p.phase(x - h, y, 550.0)) / (2.0 * h);
        let gy = (p.phase(x, y + h, 550.0) - p.phase(x, y - h, 550.0)) / (2.0 * h);
        let g = p.phase_gradient(x, y, 550.0);
        assert!((g.x - gx).abs() < 1e-5 && (g.y - gy).abs() < 1e-5);
    }

    #[test]
    fn lens_phase_power() {
        let p = RadialPhase::lens(50.0, 550.0);
        assert!((p.paraxial_power(550.0) - 0.02).abs() < 1e-12);
        // Diffractive lenses scale with wavelength.
        assert!((p.paraxial_power(1100.0) - 0.04).abs() < 1e-12);
    }
}
