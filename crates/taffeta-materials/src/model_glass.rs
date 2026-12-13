// Adapted from OpticsLab @ c17e08a, crates/optics-glass/src/material.rs (MIT OR Apache-2.0).
//! Model glasses: a dispersion fitted from `n_d` and `V_d` alone.
//!
//! A lens design sometimes needs a glass that is only specified by its two
//! catalog numbers, `n_d` and `V_d`, plus an optional departure `ΔP_g,F` from
//! the normal line. [`ModelGlass`] fits a four-term extended Cauchy through
//! four indices built from those numbers — at the `d`, `C`, `F` and `g`
//! lines — so the model reproduces `n_d` and `V_d` exactly and follows
//! `P_g,F`.
//!
//! Changes from OpticsLab: the fit is a
//! [navette](navette::materials::Dispersion) model, not a variant of a private
//! `DispersionModel` enum, so it composes with
//! [`NavetteMaterial`](crate::NavetteMaterial) and with
//! [`Thermal`](crate::thermal::Thermal); the `unwrap_or` fallbacks are gone (a
//! silent `n_d` for a failed fit hid exactly the cases worth reporting), and
//! impossible inputs are errors instead of being clamped (`V_d` was `max(1.0)`).
//!
//! This is a fit, not a measurement. It is anchored at four lines, so it is
//! smooth and well behaved across the visible and unreliable far into the
//! infrared; give it a 400–700 nm validity unless the design only asks for
//! what was specified.

use navette::materials::Dispersion;
use ndarray::{Array1, ArrayView1};
use taffeta_core::error::{Error, Result};
use taffeta_core::fresnel::Index;
use taffeta_core::material::lines;

use crate::dispersion::ExtendedCauchy;

/// The slope of the normal line `P_g,F = 0.6438 − 0.001682·V_d`.
const NORMAL_LINE_INTERCEPT: f64 = 0.6438;
/// The slope of the normal line.
const NORMAL_LINE_SLOPE: f64 = 0.001682;

/// A glass defined by `n_d`, `V_d` and `ΔP_g,F`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ModelGlass {
    nd: f64,
    vd: f64,
    d_pgf: f64,
    fit: ExtendedCauchy,
}

impl ModelGlass {
    /// A model glass on the normal line.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `n_d` is not above 1 or `V_d` is not
    /// positive.
    pub fn new(nd: f64, vd: f64) -> Result<Self> {
        Self::with_partial_dispersion(nd, vd, 0.0)
    }

    /// A model glass `d_pgf` away from the normal line.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `n_d` is not above 1, `V_d` is not
    /// positive, any input is not finite, or the fit is not finite;
    /// [`Error::NumericalSingularity`] if the four anchor lines do not
    /// determine a distinct model.
    pub fn with_partial_dispersion(nd: f64, vd: f64, d_pgf: f64) -> Result<Self> {
        if !(nd.is_finite() && nd > 1.0) {
            return Err(Error::InvalidParameter(format!(
                "a model glass needs n_d > 1, got {nd}"
            )));
        }
        if !(vd.is_finite() && vd > 0.0) {
            return Err(Error::InvalidParameter(format!(
                "a model glass needs V_d > 0, got {vd}"
            )));
        }
        if !d_pgf.is_finite() {
            return Err(Error::InvalidParameter(format!("ΔP_g,F must be finite, got {d_pgf}")));
        }
        Ok(Self {
            nd,
            vd,
            d_pgf,
            fit: fit_cauchy(nd, vd, d_pgf)?,
        })
    }

    /// The specified `n_d`.
    #[must_use]
    pub fn nd(&self) -> f64 {
        self.nd
    }

    /// The specified `V_d`.
    #[must_use]
    pub fn vd(&self) -> f64 {
        self.vd
    }

    /// The specified `ΔP_g,F`.
    #[must_use]
    pub fn d_pgf(&self) -> f64 {
        self.d_pgf
    }

    /// The four-term Cauchy the fit produced.
    #[must_use]
    pub fn fit(&self) -> &ExtendedCauchy {
        &self.fit
    }
}

impl Dispersion for ModelGlass {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        self.fit.nk(wavelength_nm)
    }
}

/// Solve the four-point extended-Cauchy fit.
///
/// The four anchor indices come from the catalog numbers: `n_F − n_C =
/// (n_d − 1)/V_d`, `n_C` from a straight line in `1/λ²` between the `d` and
/// `C` lines, and `n_g = n_F + P_g,F·(n_F − n_C)`.
fn fit_cauchy(nd: f64, vd: f64, d_pgf: f64) -> Result<ExtendedCauchy> {
    let x = |nanometres: f64| {
        let micrometres = nanometres * 1e-3;
        1.0 / (micrometres * micrometres)
    };

    let (x_d, x_c, x_f, x_g) = (x(lines::D), x(lines::C), x(lines::F), x(lines::G));
    let delta_n = (nd - 1.0) / vd;
    // The share of the d-to-C index drop that a straight line in 1/λ² puts at
    // the C line.
    let fraction = (x_d - x_c) / (x_f - x_c);
    let n_c = nd - delta_n * fraction;
    let n_f = n_c + delta_n;
    let p_gf = NORMAL_LINE_INTERCEPT - NORMAL_LINE_SLOPE * vd + d_pgf;
    let n_g = n_f + p_gf * delta_n;

    // n = A + B·x + C·x² + D·x³ at the four lines.
    let rows = [
        [1.0, x_d, x_d * x_d, x_d * x_d * x_d],
        [1.0, x_c, x_c * x_c, x_c * x_c * x_c],
        [1.0, x_f, x_f * x_f, x_f * x_f * x_f],
        [1.0, x_g, x_g * x_g, x_g * x_g * x_g],
    ];
    let [a, b, c, d] = solve4(rows, [nd, n_c, n_f, n_g])?;
    if ![a, b, c, d].iter().all(|coefficient| coefficient.is_finite()) {
        return Err(Error::InvalidParameter(format!(
            "the model-glass fit for n_d = {nd} is not finite"
        )));
    }
    Ok(ExtendedCauchy::new(a, b, c, d))
}

/// Gaussian elimination with partial pivoting on a 4×4 system.
///
/// # Errors
/// [`Error::NumericalSingularity`] when a pivot vanishes, which means the
/// four anchor lines did not determine a distinct model.
fn solve4(mut rows: [[f64; 4]; 4], mut rhs: [f64; 4]) -> Result<[f64; 4]> {
    for column in 0..4 {
        let mut pivot_row = column;
        for row in column + 1..4 {
            if rows[row][column].abs() > rows[pivot_row][column].abs() {
                pivot_row = row;
            }
        }
        rows.swap(column, pivot_row);
        rhs.swap(column, pivot_row);
        let pivot = rows[column][column];
        if pivot.abs() < 1e-14 {
            return Err(Error::NumericalSingularity("model-glass fit is singular".into()));
        }
        for row in column + 1..4 {
            let factor = rows[row][column] / pivot;
            for entry in column..4 {
                rows[row][entry] -= factor * rows[column][entry];
            }
            rhs[row] -= factor * rhs[column];
        }
    }
    let mut solution = [0.0; 4];
    for row in (0..4).rev() {
        let mut sum = rhs[row];
        for (column, value) in solution.iter().enumerate().skip(row + 1) {
            sum -= rows[row][column] * value;
        }
        solution[row] = sum / rows[row][row];
    }
    Ok(solution)
}
