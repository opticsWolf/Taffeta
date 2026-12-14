//! Spatial CIE XYZ maps and display-metrology colour-uniformity metrics.

use navette::color::common::{xyz_to_lab, xyz_to_uv_prime};
use navette::color::delta_e_2000::delta_e_2000_single;

use crate::ColorError;
use crate::cie::{Observer, cmf};
use crate::display::xyz_to_display_rgb;

/// Default relative luminance threshold (`1e-6` of the map's peak `Y`) below
/// which cells are excluded from chromaticity metrics.
pub const DEFAULT_RELATIVE_LUMINANCE_THRESHOLD: f64 = 1e-6;

/// Display-metrology just-noticeable difference (JND) threshold in CIE 1976
/// UCS `Δu′v′` (IEC 62341 / ICDM IDMS 1.03 convention).
pub const DEFAULT_JND_DELTA_UV_PRIME: f64 = 0.004;

/// Display-metrology just-noticeable difference (JND) threshold in CIEDE2000
/// `ΔE₀₀`.
pub const DEFAULT_JND_DELTA_E2000: f64 = 1.0;

/// Compute CIEDE2000 (`ΔE₀₀`) between `sample_xyz` and `reference_xyz`, both
/// converted to CIELAB against `white_xyz` (using `k_L = k_C = k_H = 1.0`).
#[must_use]
pub fn delta_e2000_xyz(sample_xyz: [f64; 3], reference_xyz: [f64; 3], white_xyz: [f64; 3]) -> f64 {
    let mut sample_lab = [[0.0; 3]];
    let mut ref_lab = [[0.0; 3]];
    xyz_to_lab(&[sample_xyz], &white_xyz, &mut sample_lab);
    xyz_to_lab(&[reference_xyz], &white_xyz, &mut ref_lab);
    delta_e_2000_single(&sample_lab[0], &ref_lab[0], 1.0, 1.0, 1.0)
}

/// Reference white specification for chromaticity-uniformity metrics.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ReferenceWhite {
    /// Chromaticity of the mean XYZ of all included (non-dark) cells.
    MapMean,
    /// Chromaticity of an explicit CIE XYZ white point.
    Xyz([f64; 3]),
    /// Explicit CIE 1976 `(u′, v′)` chromaticity coordinates.
    UvPrime(f64, f64),
}

/// Summary of `Δu′v′` chromaticity uniformity across an [`XyzMap`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ChromaticityUniformity {
    /// Maximum `Δu′v′` over all included cells.
    pub max_delta_uv_prime: f64,
    /// Mean `Δu′v′` over all included cells.
    pub mean_delta_uv_prime: f64,
    /// Reference `(u′, v′)` used for the comparison.
    pub reference_uv_prime: (f64, f64),
    /// Number of dark cells excluded because `Y` fell below threshold.
    pub excluded_cells: usize,
}

/// Per-cell difference map (`Δu′v′` or `ΔE₀₀`) with dark-cell exclusion count.
#[derive(Clone, Debug, PartialEq)]
pub struct DeltaMap {
    /// Row-major per-cell values (`None` for excluded dark cells).
    pub values: Vec<Option<f64>>,
    /// Number of dark cells excluded because `Y` fell below threshold.
    pub excluded_cells: usize,
}

/// Luminance uniformity summary across an [`XyzMap`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LuminanceUniformity {
    /// Minimum `Y` across all cells.
    pub min_y: f64,
    /// Maximum `Y` across all cells.
    pub max_y: f64,
    /// Mean `Y` across all cells.
    pub mean_y: f64,
    /// Ratio `min_y / max_y` (`0.0` if `max_y <= 0.0`).
    pub min_over_max: f64,
}

/// Row-major `nx × ny` grid of CIE XYZ tristimulus values.
#[derive(Clone, Debug, PartialEq)]
pub struct XyzMap {
    /// Number of columns.
    pub nx: usize,
    /// Number of rows.
    pub ny: usize,
    /// Row-major `[iy * nx + ix]` CIE XYZ values.
    pub xyz: Vec<[f64; 3]>,
}

impl XyzMap {
    /// Wrap an existing row-major XYZ buffer of length `nx * ny`.
    pub fn from_xyz(nx: usize, ny: usize, xyz: Vec<[f64; 3]>) -> Result<Self, ColorError> {
        let expected = nx * ny;
        if xyz.len() != expected {
            return Err(ColorError::LengthMismatch {
                context: "XyzMap::from_xyz",
                expected,
                actual: xyz.len(),
            });
        }
        Ok(Self { nx, ny, xyz })
    }

    /// Accumulate per-wavelength energy maps into an [`XyzMap`], weighting each
    /// wavelength by `cmf(observer, λ)`.
    pub fn from_spectral_maps(
        wavelengths_nm: &[f64],
        maps: &[&[f64]],
        nx: usize,
        ny: usize,
        observer: Observer,
    ) -> Result<Self, ColorError> {
        if wavelengths_nm.len() != maps.len() {
            return Err(ColorError::LengthMismatch {
                context: "XyzMap::from_spectral_maps wavelengths vs maps",
                expected: wavelengths_nm.len(),
                actual: maps.len(),
            });
        }
        let n_cells = nx * ny;
        let mut xyz = vec![[0.0; 3]; n_cells];
        for (&wl, &map) in wavelengths_nm.iter().zip(maps.iter()) {
            if map.len() != n_cells {
                return Err(ColorError::LengthMismatch {
                    context: "XyzMap::from_spectral_maps cell count",
                    expected: n_cells,
                    actual: map.len(),
                });
            }
            let c = cmf(observer, wl);
            for (acc, &e) in xyz.iter_mut().zip(map.iter()) {
                acc[0] += e * c[0];
                acc[1] += e * c[1];
                acc[2] += e * c[2];
            }
        }
        Ok(Self { nx, ny, xyz })
    }

    /// Accumulate per-wavelength energy maps with quadrature weights into an
    /// [`XyzMap`], weighting each wavelength by `weight * cmf(observer, λ)`.
    pub fn from_weighted_spectral_maps(
        wavelengths_nm: &[f64],
        weights: &[f64],
        maps: &[&[f64]],
        nx: usize,
        ny: usize,
        observer: Observer,
    ) -> Result<Self, ColorError> {
        if wavelengths_nm.len() != weights.len() {
            return Err(ColorError::LengthMismatch {
                context: "XyzMap::from_weighted_spectral_maps wavelengths vs weights",
                expected: wavelengths_nm.len(),
                actual: weights.len(),
            });
        }
        if wavelengths_nm.len() != maps.len() {
            return Err(ColorError::LengthMismatch {
                context: "XyzMap::from_weighted_spectral_maps wavelengths vs maps",
                expected: wavelengths_nm.len(),
                actual: maps.len(),
            });
        }
        let n_cells = nx * ny;
        let mut xyz = vec![[0.0; 3]; n_cells];
        for ((&wl, &w), &map) in wavelengths_nm.iter().zip(weights.iter()).zip(maps.iter()) {
            if map.len() != n_cells {
                return Err(ColorError::LengthMismatch {
                    context: "XyzMap::from_weighted_spectral_maps cell count",
                    expected: n_cells,
                    actual: map.len(),
                });
            }
            let c = cmf(observer, wl);
            let wc = [w * c[0], w * c[1], w * c[2]];
            for (acc, &e) in xyz.iter_mut().zip(map.iter()) {
                acc[0] += e * wc[0];
                acc[1] += e * wc[1];
                acc[2] += e * wc[2];
            }
        }
        Ok(Self { nx, ny, xyz })
    }

    fn y_cutoff(&self, relative_threshold: f64) -> f64 {
        let max_y = self
            .xyz
            .iter()
            .map(|c| c[1])
            .fold(0.0_f64, |a, b| if b > a { b } else { a });
        if max_y <= 0.0 {
            return f64::INFINITY;
        }
        max_y * relative_threshold.max(0.0)
    }

    fn resolve_reference_uv_prime(&self, reference: ReferenceWhite, cutoff: f64) -> (f64, f64) {
        match reference {
            ReferenceWhite::UvPrime(u, v) => (u, v),
            ReferenceWhite::Xyz(w) => xyz_to_uv_prime(&w),
            ReferenceWhite::MapMean => {
                let mut sum = [0.0; 3];
                let mut count = 0usize;
                for c in &self.xyz {
                    if c[1] > 0.0 && c[1] >= cutoff {
                        sum[0] += c[0];
                        sum[1] += c[1];
                        sum[2] += c[2];
                        count += 1;
                    }
                }
                if count == 0 { (0.0, 0.0) } else { xyz_to_uv_prime(&sum) }
            }
        }
    }

    /// Compute `Δu′v′` uniformity against `reference` using
    /// [`DEFAULT_RELATIVE_LUMINANCE_THRESHOLD`].
    pub fn max_delta_uv_prime(&self, reference: ReferenceWhite) -> ChromaticityUniformity {
        self.max_delta_uv_prime_with_threshold(reference, DEFAULT_RELATIVE_LUMINANCE_THRESHOLD)
    }

    /// Compute `Δu′v′` uniformity against `reference`, excluding cells with
    /// `Y < relative_threshold * max(Y)`.
    pub fn max_delta_uv_prime_with_threshold(
        &self,
        reference: ReferenceWhite,
        relative_threshold: f64,
    ) -> ChromaticityUniformity {
        let cutoff = self.y_cutoff(relative_threshold);
        let ref_uv = self.resolve_reference_uv_prime(reference, cutoff);

        let mut max_d = 0.0_f64;
        let mut sum_d = 0.0_f64;
        let mut included = 0usize;
        let mut excluded = 0usize;

        for c in &self.xyz {
            if c[1] <= 0.0 || c[1] < cutoff {
                excluded += 1;
                continue;
            }
            let (u, v) = xyz_to_uv_prime(c);
            let d = (u - ref_uv.0).hypot(v - ref_uv.1);
            if d > max_d {
                max_d = d;
            }
            sum_d += d;
            included += 1;
        }

        ChromaticityUniformity {
            max_delta_uv_prime: max_d,
            mean_delta_uv_prime: if included > 0 { sum_d / included as f64 } else { 0.0 },
            reference_uv_prime: ref_uv,
            excluded_cells: excluded,
        }
    }

    /// Compute per-cell `Δu′v′` against `reference` using
    /// [`DEFAULT_RELATIVE_LUMINANCE_THRESHOLD`].
    pub fn delta_uv_prime_map(&self, reference: ReferenceWhite) -> DeltaMap {
        self.delta_uv_prime_map_with_threshold(reference, DEFAULT_RELATIVE_LUMINANCE_THRESHOLD)
    }

    /// Compute per-cell `Δu′v′` against `reference`, excluding cells with
    /// `Y < relative_threshold * max(Y)`.
    pub fn delta_uv_prime_map_with_threshold(&self, reference: ReferenceWhite, relative_threshold: f64) -> DeltaMap {
        let cutoff = self.y_cutoff(relative_threshold);
        let ref_uv = self.resolve_reference_uv_prime(reference, cutoff);
        let mut excluded = 0usize;
        let values = self
            .xyz
            .iter()
            .map(|c| {
                if c[1] <= 0.0 || c[1] < cutoff {
                    excluded += 1;
                    None
                } else {
                    let (u, v) = xyz_to_uv_prime(c);
                    Some((u - ref_uv.0).hypot(v - ref_uv.1))
                }
            })
            .collect();
        DeltaMap {
            values,
            excluded_cells: excluded,
        }
    }

    /// Compute per-cell CIEDE2000 (`ΔE₀₀`) against `reference_white` via navette,
    /// using [`DEFAULT_RELATIVE_LUMINANCE_THRESHOLD`].
    ///
    /// `reference_white` is both the CIELAB white point and the colour each
    /// cell is compared with, so it must be in the map's own units: a cell
    /// with the reference's chromaticity at half its Y has a non-zero ΔE₀₀,
    /// from lightness alone. For a chromaticity-only figure, use
    /// [`XyzMap::delta_uv_prime_map`].
    pub fn delta_e2000_map(&self, reference_white: [f64; 3]) -> DeltaMap {
        self.delta_e2000_map_with_threshold(reference_white, DEFAULT_RELATIVE_LUMINANCE_THRESHOLD)
    }

    /// Compute per-cell CIEDE2000 (`ΔE₀₀`) against `reference_white` via navette,
    /// excluding cells with `Y < relative_threshold * max(Y)`.
    pub fn delta_e2000_map_with_threshold(&self, reference_white: [f64; 3], relative_threshold: f64) -> DeltaMap {
        let cutoff = self.y_cutoff(relative_threshold);
        let mut ref_lab = [[0.0; 3]];
        xyz_to_lab(&[reference_white], &reference_white, &mut ref_lab);

        let mut cell_lab = [[0.0; 3]];
        let mut excluded = 0usize;
        let values = self
            .xyz
            .iter()
            .map(|c| {
                if c[1] <= 0.0 || c[1] < cutoff {
                    excluded += 1;
                    None
                } else {
                    xyz_to_lab(&[*c], &reference_white, &mut cell_lab);
                    Some(delta_e_2000_single(&cell_lab[0], &ref_lab[0], 1.0, 1.0, 1.0))
                }
            })
            .collect();

        DeltaMap {
            values,
            excluded_cells: excluded,
        }
    }

    /// Compute per-cell CIEDE2000 (`ΔE₀₀`) between `self` and `reference` cell
    /// by cell, converting both maps to CIELAB against the same
    /// `reference_white`.
    ///
    /// Cells where `reference` has `Y < DEFAULT_RELATIVE_LUMINANCE_THRESHOLD *
    /// max(reference Y)` are excluded (`None`).
    ///
    /// # Errors
    /// Returns [`ColorError::LengthMismatch`] if `self` and `reference` have
    /// different cell counts.
    pub fn delta_e2000_against(&self, reference: &Self, reference_white: [f64; 3]) -> Result<DeltaMap, ColorError> {
        if self.xyz.len() != reference.xyz.len() {
            return Err(ColorError::LengthMismatch {
                context: "XyzMap::delta_e2000_against",
                expected: reference.xyz.len(),
                actual: self.xyz.len(),
            });
        }
        let cutoff = reference.y_cutoff(DEFAULT_RELATIVE_LUMINANCE_THRESHOLD);
        let mut est_lab = [[0.0; 3]];
        let mut ref_lab = [[0.0; 3]];
        let mut excluded = 0usize;
        let values = self
            .xyz
            .iter()
            .zip(reference.xyz.iter())
            .map(|(e, r)| {
                if r[1] <= 0.0 || r[1] < cutoff {
                    excluded += 1;
                    None
                } else {
                    xyz_to_lab(&[*e], &reference_white, &mut est_lab);
                    xyz_to_lab(&[*r], &reference_white, &mut ref_lab);
                    Some(delta_e_2000_single(&est_lab[0], &ref_lab[0], 1.0, 1.0, 1.0))
                }
            })
            .collect();
        Ok(DeltaMap {
            values,
            excluded_cells: excluded,
        })
    }

    /// Compute luminance (`Y`) uniformity across all cells in the map.
    pub fn luminance_uniformity(&self) -> LuminanceUniformity {
        if self.xyz.is_empty() {
            return LuminanceUniformity {
                min_y: 0.0,
                max_y: 0.0,
                mean_y: 0.0,
                min_over_max: 0.0,
            };
        }
        let mut min_y = f64::INFINITY;
        let mut max_y = f64::NEG_INFINITY;
        let mut sum_y = 0.0;
        for c in &self.xyz {
            let y = c[1];
            if y < min_y {
                min_y = y;
            }
            if y > max_y {
                max_y = y;
            }
            sum_y += y;
        }
        let min_over_max = if max_y > 0.0 { min_y / max_y } else { 0.0 };
        LuminanceUniformity {
            min_y,
            max_y,
            mean_y: sum_y / self.xyz.len() as f64,
            min_over_max,
        }
    }

    /// Convert the map to gamma-encoded sRGB `[0, 1]` pixels for plotting,
    /// auto-exposed so the brightest cell has `Y = 1.0`.
    pub fn display_rgb_image(&self) -> Vec<[f64; 3]> {
        let max_y = self
            .xyz
            .iter()
            .map(|c| c[1])
            .fold(0.0_f64, |a, b| if b > a { b } else { a });
        let exposure = if max_y > 0.0 { 1.0 / max_y } else { 0.0 };
        self.display_rgb_image_with_exposure(exposure)
    }

    /// Convert the map to gamma-encoded sRGB `[0, 1]` pixels with an explicit
    /// linear `exposure` scale factor.
    pub fn display_rgb_image_with_exposure(&self, exposure: f64) -> Vec<[f64; 3]> {
        self.xyz.iter().map(|&c| xyz_to_display_rgb(c, exposure)).collect()
    }
}
