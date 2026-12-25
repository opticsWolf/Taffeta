//! Cross sections, and the gain coefficient they give at a wavelength.
//!
//! With the ion densities `N₂` in the upper and `N₁` in the lower manifold,
//!
//! ```text
//! g₀(λ) = σ_e(λ)·N₂ − σ_a(λ)·N₁
//! ```
//!
//! per mm, with the cross sections in mm² and the densities in mm⁻³. Published
//! tables are in cm² and cm⁻³: [`CrossSections::from_cm2`] converts the first,
//! and `N[mm⁻³] = N[cm⁻³]/1000`.
//!
//! This crate ships no table. The values belong to one host, one doping and one
//! temperature, so they have to come from the maker or a measurement.

use crate::error::{GainError, Result, positive};

/// `h·c/k_B` in nm·K, from the exact SI constants.
const HC_OVER_K: f64 = 6.626_070_15e-34 * 299_792_458.0 / 1.380_649e-23 * 1e9;

/// Effective emission and absorption cross sections over the vacuum wavelength.
///
/// Values between the entries are interpolated linearly. A wavelength outside
/// the table is an error, not a zero.
#[derive(Debug, Clone, PartialEq)]
pub struct CrossSections {
    wavelengths_nm: Vec<f64>,
    emission_mm2: Vec<f64>,
    absorption_mm2: Vec<f64>,
}

/// The two cross sections at one wavelength, in mm².
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CrossSection {
    /// Emission.
    pub emission_mm2: f64,
    /// Absorption.
    pub absorption_mm2: f64,
}

impl CrossSections {
    /// A table in mm².
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] if the lists differ in length, hold fewer
    /// than two entries, the wavelengths do not rise, or a value is negative or
    /// not finite.
    pub fn new(wavelengths_nm: Vec<f64>, emission_mm2: Vec<f64>, absorption_mm2: Vec<f64>) -> Result<Self> {
        let n = wavelengths_nm.len();
        if n < 2 || emission_mm2.len() != n || absorption_mm2.len() != n {
            return Err(GainError::InvalidParameter(format!(
                "a cross-section table needs at least two rows of three values, got {n}, {} and {}",
                emission_mm2.len(),
                absorption_mm2.len()
            )));
        }
        for &wavelength in &wavelengths_nm {
            positive(wavelength, "a wavelength of the cross-section table")?;
        }
        if wavelengths_nm.windows(2).any(|w| w[0] >= w[1]) {
            return Err(GainError::InvalidParameter(
                "the wavelengths of a cross-section table must rise".into(),
            ));
        }
        if !emission_mm2
            .iter()
            .chain(&absorption_mm2)
            .all(|v| v.is_finite() && *v >= 0.0)
        {
            return Err(GainError::InvalidParameter(
                "a cross section must be finite and not negative".into(),
            ));
        }
        Ok(Self {
            wavelengths_nm,
            emission_mm2,
            absorption_mm2,
        })
    }

    /// A table in cm², the unit of the literature.
    ///
    /// # Errors
    /// As [`Self::new`].
    pub fn from_cm2(wavelengths_nm: Vec<f64>, emission_cm2: &[f64], absorption_cm2: &[f64]) -> Result<Self> {
        let mm2 = |values: &[f64]| values.iter().map(|v| v * 100.0).collect();
        Self::new(wavelengths_nm, mm2(emission_cm2), mm2(absorption_cm2))
    }

    /// Measured absorption, with the emission from the McCumber relation at every
    /// entry.
    ///
    /// # Errors
    /// As [`Self::new`] and [`McCumber::ratio`].
    pub fn from_absorption(wavelengths_nm: Vec<f64>, absorption_mm2: Vec<f64>, relation: &McCumber) -> Result<Self> {
        let emission = scaled(&wavelengths_nm, &absorption_mm2, |nm| relation.ratio(nm))?;
        Self::new(wavelengths_nm, emission, absorption_mm2)
    }

    /// Measured emission, with the absorption from the McCumber relation at every
    /// entry.
    ///
    /// # Errors
    /// As [`Self::new`] and [`McCumber::ratio`].
    pub fn from_emission(wavelengths_nm: Vec<f64>, emission_mm2: Vec<f64>, relation: &McCumber) -> Result<Self> {
        let absorption = scaled(&wavelengths_nm, &emission_mm2, |nm| Ok(1.0 / relation.ratio(nm)?))?;
        Self::new(wavelengths_nm, emission_mm2, absorption)
    }

    /// The first and the last wavelength, nm.
    #[must_use]
    pub fn range_nm(&self) -> (f64, f64) {
        (
            self.wavelengths_nm[0],
            self.wavelengths_nm[self.wavelengths_nm.len() - 1],
        )
    }

    /// The cross sections at a wavelength.
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] outside the table.
    pub fn at(&self, wavelength_nm: f64) -> Result<CrossSection> {
        let (first, last) = self.range_nm();
        if !(first..=last).contains(&wavelength_nm) {
            return Err(GainError::InvalidParameter(format!(
                "the cross sections are known from {first} to {last} nm, not at {wavelength_nm} nm"
            )));
        }
        let upper = self
            .wavelengths_nm
            .partition_point(|&w| w < wavelength_nm)
            .clamp(1, self.wavelengths_nm.len() - 1);
        let (a, b) = (self.wavelengths_nm[upper - 1], self.wavelengths_nm[upper]);
        let part = (wavelength_nm - a) / (b - a);
        let read = |values: &[f64]| values[upper - 1] * (1.0 - part) + values[upper] * part;
        Ok(CrossSection {
            emission_mm2: read(&self.emission_mm2),
            absorption_mm2: read(&self.absorption_mm2),
        })
    }
}

fn scaled(wavelengths: &[f64], values: &[f64], ratio: impl Fn(f64) -> Result<f64>) -> Result<Vec<f64>> {
    wavelengths
        .iter()
        .zip(values)
        .map(|(&nm, v)| Ok(ratio(nm)? * v))
        .collect()
}

/// The McCumber relation between emission and absorption,
///
/// ```text
/// σ_e(λ)/σ_a(λ) = (Z₁/Z₂)·exp[(h·c/λ₀ − h·c/λ)/(k_B·T)]
/// ```
///
/// with the zero-line wavelength `λ₀`, between the lowest levels of the two
/// manifolds, and their partition functions `Z₁` (lower) and `Z₂` (upper).
///
/// It assumes that each manifold is in thermal equilibrium. Far from the zero
/// line the exponential magnifies the noise of the measured side.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct McCumber {
    zero_line_nm: f64,
    partition_ratio: f64,
    temperature_k: f64,
}

impl McCumber {
    /// The relation for a zero line, a ratio `Z₁/Z₂` and a temperature in K.
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] for a value that is not positive.
    pub fn new(zero_line_nm: f64, partition_ratio: f64, temperature_k: f64) -> Result<Self> {
        Ok(Self {
            zero_line_nm: positive(zero_line_nm, "the zero-line wavelength")?,
            partition_ratio: positive(partition_ratio, "the partition ratio")?,
            temperature_k: positive(temperature_k, "the temperature")?,
        })
    }

    /// `σ_e/σ_a` at a wavelength.
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] if the wavelength is not positive or the
    /// ratio leaves the range of an `f64`.
    pub fn ratio(&self, wavelength_nm: f64) -> Result<f64> {
        positive(wavelength_nm, "the wavelength")?;
        let exponent = HC_OVER_K / self.temperature_k * (1.0 / self.zero_line_nm - 1.0 / wavelength_nm);
        positive(
            self.partition_ratio * exponent.exp(),
            "the McCumber ratio at this wavelength",
        )
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    /// Two manifolds of Stark levels in thermal equilibrium, line by line: the
    /// relation has to come out of the Boltzmann factors.
    #[test]
    fn mccumber_follows_from_boltzmann_populations() {
        // Wavenumbers in cm⁻¹ above the lowest level of each manifold.
        let (lower, upper) = ([0.0, 560.0, 610.0, 790.0], [0.0, 320.0, 650.0]);
        let zero = 10_300.0;
        let kelvin = 300.0;
        let kt = 0.695_034_8 * kelvin;
        let sum = |levels: &[f64]| levels.iter().map(|e| (-e / kt).exp()).sum::<f64>();
        let relation = McCumber::new(1e7 / zero, sum(&lower) / sum(&upper), kelvin).unwrap();
        for l in lower {
            for u in upper {
                let emission = (-u / kt).exp() / sum(&upper);
                let absorption = (-l / kt).exp() / sum(&lower);
                let found = relation.ratio(1e7 / (zero + u - l)).unwrap();
                let want = emission / absorption;
                assert!((found - want).abs() < 2e-6 * want, "{l} {u}: {found} {want}");
            }
        }
    }

    #[test]
    fn a_table_is_linear_between_and_closed_outside() {
        let table =
            CrossSections::from_cm2(vec![1000.0, 1010.0, 1040.0], &[1e-20, 3e-20, 0.0], &[4e-21, 0.0, 0.0]).unwrap();
        let middle = table.at(1005.0).unwrap();
        assert!((middle.emission_mm2 - 2e-18).abs() < 1e-32 && (middle.absorption_mm2 - 2e-19).abs() < 1e-33);
        assert!((table.at(1000.0).unwrap().emission_mm2 - 1e-18).abs() < 1e-33);
        assert_eq!(table.at(1040.0).unwrap().emission_mm2, 0.0);
        assert!(table.at(999.9).is_err() && table.at(1040.1).is_err() && table.at(f64::NAN).is_err());
    }

    #[test]
    fn the_relation_runs_both_ways() {
        let relation = McCumber::new(970.0, 0.9, 295.0).unwrap();
        let wavelengths = vec![940.0, 970.0, 1030.0];
        let one = CrossSections::from_absorption(wavelengths.clone(), vec![8e-19, 7e-19, 1e-20], &relation).unwrap();
        let emission: Vec<f64> = wavelengths.iter().map(|&w| one.at(w).unwrap().emission_mm2).collect();
        assert!((emission[1] - 0.9 * 7e-19).abs() < 1e-33);
        let two = CrossSections::from_emission(wavelengths, emission, &relation).unwrap();
        for w in [940.0, 970.0, 1030.0] {
            let (a, b) = (one.at(w).unwrap().absorption_mm2, two.at(w).unwrap().absorption_mm2);
            assert!((a - b).abs() < 1e-14 * a);
        }
    }

    #[test]
    fn bad_tables_are_refused() {
        let new = |w: &[f64], e: &[f64], a: &[f64]| CrossSections::new(w.to_vec(), e.to_vec(), a.to_vec());
        assert!(new(&[1.0], &[1.0], &[1.0]).is_err());
        assert!(new(&[1.0, 2.0], &[1.0], &[1.0, 1.0]).is_err());
        assert!(new(&[2.0, 1.0], &[1.0, 1.0], &[1.0, 1.0]).is_err());
        assert!(new(&[1.0, 2.0], &[-1.0, 1.0], &[1.0, 1.0]).is_err());
        assert!(McCumber::new(970.0, 1.0, 0.0).is_err());
    }
}
