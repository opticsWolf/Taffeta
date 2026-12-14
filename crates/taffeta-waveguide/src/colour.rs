//! Per-cell eyebox colour metrics, photometric calibration, uncertainty
//! quantification, and smooth colour map reconstruction.
//!
//! Built on hero-wavelength spectral tracing ([`crate::hero`]), CIE
//! colourimetry ([`taffeta_color`]), L5 shared-bandwidth adaptive KDE
//! ([`taffeta_core::irradiance::AdaptiveKde::estimate_channels`]), and M1
//! spectral beam quadrature ([`crate::hero::BeamSpectralXyz`]).
//!
//! # Units
//!
//! - **Per-cell CIE XYZ ([`ColourMap::xyz`]):** integrated tristimulus values
//!   per eyebox cell, in `[source flux units] × CMF` per cell. When
//!   [`PhotometricCalibration`] is supplied with `source_flux_w` in watts,
//!   every cell's `[X, Y, Z]` is scaled to absolute `W · CMF` per cell.
//! - **Photometric channel ([`ColourMap::luminance`]):**
//!   - Without calibration ([`PhotometricUnit::RelativeXyzY`]): raw per-cell
//!     `Y` (`[source flux units] × ȳ`).
//!   - With `source_flux_w` and cell area ([`PhotometricUnit::IlluminanceLux`]):
//!     photopic illuminance in **lux** (`lm/m²`), computed via
//!     `KM_PHOTOPIC * Y * 1e6 / cell_area_mm2` (`KM_PHOTOPIC = 683.002` lm/W,
//!     `1 m² = 10⁶ mm²`).
//!   - With `source_flux_w`, cell area, and `solid_angle_sr`
//!     ([`PhotometricUnit::LuminanceCdM2`]): virtual-image luminance in
//!     **cd/m²**, computed via [`taffeta_color::luminance_cd_m2`].
//!
//! # Uncertainty method
//!
//! When built from `B >= 2` independent hero batches
//! ([`Eyebox::colour_map_from_hero_batches`]), the point estimates are computed
//! on the **pooled mean XYZ map** (avoiding finite-sample Jensen bias in
//! nonlinear metrics such as `Δu′v′`, `ΔE₀₀`, and `max`).
//!
//! - Per-cell `[X, Y, Z]` and luminance standard errors are the exact batch
//!   sample standard errors of the mean `sqrt(s² / B)` (identically equal to
//!   the leave-one-batch-out jackknife for linear quantities).
//! - Per-cell `u′`, `v′`, `ΔE₀₀` standard errors and every summary-metric
//!   standard error are computed by the **leave-one-batch-out jackknife** over
//!   the `B` batch XYZ maps, which automatically captures within-cell
//!   `Cov(X, Y, Z)` and cross-cell covariance (for `MapMean` white points)
//!   without needing analytical CIEDE2000 derivatives.
//! - 95 % confidence intervals use the Student-t critical value
//!   `t_{0.975, B-1}` ([`taffeta_core::irradiance::student_t_95`]).

use taffeta_color::{
    DEFAULT_JND_DELTA_E2000, DEFAULT_JND_DELTA_UV_PRIME, DEFAULT_RELATIVE_LUMINANCE_THRESHOLD, KM_PHOTOPIC, Observer,
    XyzMap, cct_mccamy_checked, cmf, delta_e2000_xyz, illuminant_d65, luminance_cd_m2, spectrum_to_xyz, uv_prime, xy,
};
use taffeta_core::Vec2;
use taffeta_core::irradiance::{AdaptiveKde, MapGrid, SubBin, deposit_with, student_t_95};

use crate::error::{Error, Result};
use crate::eyebox::Eyebox;
use crate::hero::{BeamSpectralXyz, HeroTraceResult};
use crate::scene::Scene;
use crate::source::WavelengthDomain;

/// Reference white specification for per-cell `Δu′v′` and `ΔE₀₀` maps.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum ColourWhite {
    /// Mean XYZ of all included (non-dark) cells of the map (default).
    #[default]
    MapMean,
    /// Chromaticity of the source's white point `xyz` (in arbitrary positive
    /// scale). For `ΔE₀₀`, scaled so its `Y` matches the map's mean included
    /// `Y` (standard display-metrology white-point normalisation).
    SourceWhite([f64; 3]),
    /// Explicit CIE XYZ white point in the map's own units (used directly for
    /// both `Δu′v′` and `ΔE₀₀` without rescaling `Y`).
    ExplicitXyz([f64; 3]),
    /// Explicit CIE 1976 `(u′, v′)` chromaticity coordinates. For `ΔE₀₀`,
    /// converted to CIE XYZ at the map's mean included `Y`.
    ExplicitUvPrime(f64, f64),
}

impl ColourWhite {
    /// CIE standard illuminant D65 source white under `observer`.
    #[must_use]
    pub fn d65(observer: Observer) -> Self {
        let (wl, spd) = illuminant_d65();
        let xyz = spectrum_to_xyz(wl, spd, observer).unwrap_or([0.95047, 1.0, 1.08883]);
        Self::SourceWhite(xyz)
    }

    /// Computes the source white XYZ of a [`WavelengthDomain`] under `observer`.
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if the domain has zero visible
    /// luminance (`Y <= 0`).
    pub fn from_wavelength_domain(domain: &WavelengthDomain, observer: Observer) -> Result<Self> {
        let xyz = match domain {
            WavelengthDomain::Fixed(wl) => cmf(observer, *wl),
            WavelengthDomain::Band { min_nm, max_nm } => {
                let n = 500_usize;
                #[allow(clippy::cast_precision_loss)]
                let step = (max_nm - min_nm) / n as f64;
                let wls: Vec<f64> = (0..=n)
                    .map(|i| {
                        #[allow(clippy::cast_precision_loss)]
                        let t = i as f64;
                        min_nm + t * step
                    })
                    .collect();
                let power = vec![1.0 / (max_nm - min_nm); n + 1];
                spectrum_to_xyz(&wls, &power, observer).map_err(|e| Error::InvalidParameter(e.to_string()))?
            }
            WavelengthDomain::Spectrum(spec) => {
                let wls = spec.wavelengths();
                let power: Vec<f64> = wls.iter().map(|&wl| spec.pdf(wl)).collect();
                spectrum_to_xyz(wls, &power, observer).map_err(|e| Error::InvalidParameter(e.to_string()))?
            }
            WavelengthDomain::Spectral(src) => {
                let spec = src.spectrum();
                let wls = spec.wavelengths();
                let power: Vec<f64> = wls.iter().map(|&wl| spec.pdf(wl)).collect();
                spectrum_to_xyz(wls, &power, observer).map_err(|e| Error::InvalidParameter(e.to_string()))?
            }
        };
        if !(xyz[1].is_finite() && xyz[1] > 0.0) {
            return Err(Error::InvalidParameter(
                "wavelength domain has zero visible luminance (Y <= 0)".into(),
            ));
        }
        Ok(Self::SourceWhite(xyz))
    }
}

/// Physical unit of [`ColourMap::luminance`] and [`ColourSummary`] luminance
/// figures.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PhotometricUnit {
    /// Uncalibrated per-cell CIE `Y` (`[traced flux] × ȳ`).
    #[default]
    RelativeXyzY,
    /// Photopic illuminance in lux (`lm/m²`).
    IlluminanceLux,
    /// Virtual-image luminance in `cd/m²` (nits).
    LuminanceCdM2,
}

/// Photometric calibration converting traced radiometric flux into absolute
/// `W · CMF` per cell, illuminance (`lux`), and optionally luminance (`cd/m²`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PhotometricCalibration {
    /// Multiplier in watts per unit of traced source flux (e.g. the source's
    /// radiant power in W when `StochasticSource` uses its default
    /// `total_flux = 1.0`, or `1.0` when `total_flux` is already in watts).
    pub source_flux_w: f64,
    /// Explicit cell area in mm²; if `None`, uses `eyebox.grid().cell_area()`.
    pub cell_area_mm2: Option<f64>,
    /// Optional field solid angle at the eyebox in steradians. When `Some`,
    /// converts illuminance (lux) to virtual-image luminance (`cd/m²`) via
    /// [`taffeta_color::luminance_cd_m2`].
    pub solid_angle_sr: Option<f64>,
}

impl PhotometricCalibration {
    /// Creates an illuminance calibration (lux) from `source_flux_w` (watts),
    /// using the eyebox grid's own cell area.
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if `source_flux_w` is not finite and
    /// positive.
    pub fn lux(source_flux_w: f64) -> Result<Self> {
        let cal = Self {
            source_flux_w,
            cell_area_mm2: None,
            solid_angle_sr: None,
        };
        cal.validate()?;
        Ok(cal)
    }

    /// Sets an explicit cell area in mm².
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if `cell_area_mm2` is not finite and
    /// positive.
    pub fn with_cell_area_mm2(mut self, cell_area_mm2: f64) -> Result<Self> {
        self.cell_area_mm2 = Some(cell_area_mm2);
        self.validate()?;
        Ok(self)
    }

    /// Sets the field solid angle at the eyebox in steradians, switching the
    /// photometric readout from lux to `cd/m²`.
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if `solid_angle_sr` is not finite
    /// and positive.
    pub fn with_solid_angle_sr(mut self, solid_angle_sr: f64) -> Result<Self> {
        self.solid_angle_sr = Some(solid_angle_sr);
        self.validate()?;
        Ok(self)
    }

    /// Validates all fields.
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if any supplied quantity is not
    /// finite and strictly positive.
    pub fn validate(&self) -> Result<()> {
        if !(self.source_flux_w.is_finite() && self.source_flux_w > 0.0) {
            return Err(Error::InvalidParameter(format!(
                "source_flux_w must be finite and positive, got {}",
                self.source_flux_w
            )));
        }
        if let Some(area) = self.cell_area_mm2
            && !(area.is_finite() && area > 0.0)
        {
            return Err(Error::InvalidParameter(format!(
                "cell_area_mm2 must be finite and positive, got {area}"
            )));
        }
        if let Some(omega) = self.solid_angle_sr
            && !(omega.is_finite() && omega > 0.0)
        {
            return Err(Error::InvalidParameter(format!(
                "solid_angle_sr must be finite and positive, got {omega}"
            )));
        }
        Ok(())
    }
}

/// Spatial estimator used to reconstruct per-cell XYZ from hero detector hits.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ColourEstimator {
    /// Histogram / cloud-in-cell binning (fast, zero bandwidth bias).
    Binned(SubBin),
    /// L5 adaptive Gaussian KDE applied to `[X, Y, Z]` with **one shared
    /// bandwidth set** derived from `X + Y + Z` so no false chroma appears at
    /// luminance edges.
    AdaptiveKde(AdaptiveKde),
}

impl Default for ColourEstimator {
    fn default() -> Self {
        Self::Binned(SubBin::Nearest)
    }
}

/// Configuration for building a [`ColourMap`] from hero or beam results.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ColourReportConfig {
    /// CIE standard colorimetric observer (default [`Observer::Cie1931_2deg`]).
    pub observer: Observer,
    /// Reference white for `Δu′v′` and `ΔE₀₀` (default [`ColourWhite::MapMean`]).
    pub white: ColourWhite,
    /// Relative luminance threshold (`Y < threshold * max(Y)`) below which dark
    /// cells are excluded from chromaticity metrics (default
    /// [`DEFAULT_RELATIVE_LUMINANCE_THRESHOLD`] = `1e-6`).
    pub relative_luminance_threshold: f64,
    /// JND threshold for `Δu′v′` fraction-under-JND summary (default
    /// [`DEFAULT_JND_DELTA_UV_PRIME`] = `0.004`).
    pub jnd_delta_uv_prime: f64,
    /// JND threshold for `ΔE₀₀` fraction-under-JND summary (default
    /// [`DEFAULT_JND_DELTA_E2000`] = `1.0`).
    pub jnd_delta_e2000: f64,
    /// Optional photometric calibration (`lux` or `cd/m²`).
    pub calibration: Option<PhotometricCalibration>,
    /// Spatial estimator for hero hit accumulation (default
    /// [`ColourEstimator::Binned`] with [`SubBin::Nearest`]).
    pub estimator: ColourEstimator,
}

impl Default for ColourReportConfig {
    fn default() -> Self {
        Self {
            observer: Observer::Cie1931_2deg,
            white: ColourWhite::MapMean,
            relative_luminance_threshold: DEFAULT_RELATIVE_LUMINANCE_THRESHOLD,
            jnd_delta_uv_prime: DEFAULT_JND_DELTA_UV_PRIME,
            jnd_delta_e2000: DEFAULT_JND_DELTA_E2000,
            calibration: None,
            estimator: ColourEstimator::default(),
        }
    }
}

impl ColourReportConfig {
    /// Sets the CIE observer.
    #[must_use]
    pub const fn with_observer(mut self, observer: Observer) -> Self {
        self.observer = observer;
        self
    }

    /// Sets the reference white point.
    #[must_use]
    pub const fn with_white(mut self, white: ColourWhite) -> Self {
        self.white = white;
        self
    }

    /// Sets the relative luminance dark-cell exclusion threshold.
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if `threshold` is negative or
    /// non-finite.
    pub fn with_relative_luminance_threshold(mut self, threshold: f64) -> Result<Self> {
        if !(threshold.is_finite() && threshold >= 0.0) {
            return Err(Error::InvalidParameter(format!(
                "relative_luminance_threshold must be finite and non-negative, got {threshold}"
            )));
        }
        self.relative_luminance_threshold = threshold;
        Ok(self)
    }

    /// Sets the `Δu′v′` JND threshold (default `0.004`).
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if `jnd` is not finite and positive.
    pub fn with_jnd_delta_uv_prime(mut self, jnd: f64) -> Result<Self> {
        if !(jnd.is_finite() && jnd > 0.0) {
            return Err(Error::InvalidParameter(format!(
                "jnd_delta_uv_prime must be finite and positive, got {jnd}"
            )));
        }
        self.jnd_delta_uv_prime = jnd;
        Ok(self)
    }

    /// Sets the `ΔE₀₀` JND threshold (default `1.0`).
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if `jnd` is not finite and positive.
    pub fn with_jnd_delta_e2000(mut self, jnd: f64) -> Result<Self> {
        if !(jnd.is_finite() && jnd > 0.0) {
            return Err(Error::InvalidParameter(format!(
                "jnd_delta_e2000 must be finite and positive, got {jnd}"
            )));
        }
        self.jnd_delta_e2000 = jnd;
        Ok(self)
    }

    /// Sets the photometric calibration.
    #[must_use]
    pub const fn with_calibration(mut self, calibration: PhotometricCalibration) -> Self {
        self.calibration = Some(calibration);
        self
    }

    /// Sets the spatial estimator (binned or L5 adaptive KDE).
    #[must_use]
    pub const fn with_estimator(mut self, estimator: ColourEstimator) -> Self {
        self.estimator = estimator;
        self
    }

    /// Validates all configuration parameters.
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if any parameter is invalid.
    pub fn validate(&self) -> Result<()> {
        if !(self.relative_luminance_threshold.is_finite() && self.relative_luminance_threshold >= 0.0) {
            return Err(Error::InvalidParameter(format!(
                "relative_luminance_threshold must be finite and non-negative, got {}",
                self.relative_luminance_threshold
            )));
        }
        if !(self.jnd_delta_uv_prime.is_finite() && self.jnd_delta_uv_prime > 0.0) {
            return Err(Error::InvalidParameter(format!(
                "jnd_delta_uv_prime must be finite and positive, got {}",
                self.jnd_delta_uv_prime
            )));
        }
        if !(self.jnd_delta_e2000.is_finite() && self.jnd_delta_e2000 > 0.0) {
            return Err(Error::InvalidParameter(format!(
                "jnd_delta_e2000 must be finite and positive, got {}",
                self.jnd_delta_e2000
            )));
        }
        if let Some(cal) = &self.calibration {
            cal.validate()?;
        }
        if let ColourEstimator::AdaptiveKde(kde) = self.estimator {
            kde.validate()?;
        }
        match self.white {
            ColourWhite::MapMean => {}
            ColourWhite::SourceWhite(w) | ColourWhite::ExplicitXyz(w) => {
                if !(w[0].is_finite() && w[1].is_finite() && w[2].is_finite() && w[1] > 0.0) {
                    return Err(Error::InvalidParameter(format!(
                        "reference white XYZ must be finite with Y > 0, got {w:?}"
                    )));
                }
            }
            ColourWhite::ExplicitUvPrime(u, v) => {
                if !(u.is_finite() && v.is_finite() && u >= 0.0 && v > 0.0) {
                    return Err(Error::InvalidParameter(format!(
                        "reference white (u′, v′) must be finite with u′ >= 0 and v′ > 0, got ({u}, {v})"
                    )));
                }
            }
        }
        Ok(())
    }
}

/// Point estimate with standard error and two-sided Student-t 95 % confidence
/// interval.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConfidenceInterval {
    /// Point estimate evaluated on the pooled mean map.
    pub value: f64,
    /// Estimated standard error (`0.0` when deterministic / single batch).
    pub se: f64,
    /// Half-width `t_{0.975, df} * se` of the 95 % confidence interval.
    pub half_width_95: f64,
    /// Lower bound `value - half_width_95`.
    pub lower_95: f64,
    /// Upper bound `value + half_width_95`.
    pub upper_95: f64,
}

impl ConfidenceInterval {
    /// Builds a 95 % confidence interval from `value`, `se`, and `t_critical`.
    #[must_use]
    pub fn new(value: f64, se: f64, t_critical: f64) -> Self {
        let half = se * t_critical;
        Self {
            value,
            se,
            half_width_95: half,
            lower_95: value - half,
            upper_95: value + half,
        }
    }
}

/// Display-metrology summary statistics across all included eyebox cells.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ColourSummary {
    /// Resolved reference white CIE XYZ (in the map's units).
    pub reference_xyz: [f64; 3],
    /// Resolved reference white CIE 1931 `(x, y)`.
    pub reference_xy: [f64; 2],
    /// Resolved reference white CIE 1976 `(u′, v′)`.
    pub reference_uv_prime: (f64, f64),
    /// Maximum `Δu′v′` over included cells.
    pub max_delta_uv_prime: f64,
    /// Mean `Δu′v′` over included cells.
    pub mean_delta_uv_prime: f64,
    /// 95th percentile of `Δu′v′` over included cells.
    pub p95_delta_uv_prime: f64,
    /// Fraction of included cells with `Δu′v′ <= jnd_delta_uv_prime`.
    pub fraction_under_jnd_uv_prime: f64,
    /// Maximum `ΔE₀₀` over included cells.
    pub max_delta_e2000: f64,
    /// Mean `ΔE₀₀` over included cells.
    pub mean_delta_e2000: f64,
    /// 95th percentile of `ΔE₀₀` over included cells.
    pub p95_delta_e2000: f64,
    /// Fraction of included cells with `ΔE₀₀ <= jnd_delta_e2000`.
    pub fraction_under_jnd_e2000: f64,
    /// Minimum luminance/illuminance over included cells (in [`Self::luminance_unit`]).
    pub min_luminance: f64,
    /// Maximum luminance/illuminance over included cells (in [`Self::luminance_unit`]).
    pub max_luminance: f64,
    /// Mean luminance/illuminance over included cells (in [`Self::luminance_unit`]).
    pub mean_luminance: f64,
    /// Ratio `min_luminance / max_luminance` over included cells (`0.0` if none).
    pub luminance_min_over_max: f64,
    /// Physical unit of [`Self::min_luminance`], [`Self::max_luminance`], and
    /// [`Self::mean_luminance`].
    pub luminance_unit: PhotometricUnit,
    /// Number of included (non-dark) cells.
    pub included_cells: usize,
    /// Number of dark cells excluded by the relative luminance threshold.
    pub excluded_cells: usize,
    /// Total cells in the eyebox grid (`nx * ny`).
    pub total_cells: usize,
    /// `Δu′v′` JND threshold used for [`Self::fraction_under_jnd_uv_prime`].
    pub jnd_delta_uv_prime: f64,
    /// `ΔE₀₀` JND threshold used for [`Self::fraction_under_jnd_e2000`].
    pub jnd_delta_e2000: f64,
}

/// Per-cell standard errors across `B >= 2` independent hero batches.
#[derive(Debug, Clone, PartialEq)]
pub struct ColourCellUncertainty {
    /// Number of independent batches.
    pub batches: usize,
    /// Two-sided Student-t 95 % critical value (`df = batches - 1`).
    pub t_critical_95: f64,
    /// Per-cell standard error of mean `[X, Y, Z]` (in map XYZ units).
    pub xyz_se: Vec<[f64; 3]>,
    /// Per-cell jackknife standard error of `u′` (`None` for excluded dark cells).
    pub u_prime_se: Vec<Option<f64>>,
    /// Per-cell jackknife standard error of `v′` (`None` for excluded dark cells).
    pub v_prime_se: Vec<Option<f64>>,
    /// Per-cell jackknife standard error of `ΔE₀₀` (`None` for excluded dark cells).
    pub delta_e2000_se: Vec<Option<f64>>,
    /// Per-cell standard error of [`ColourMap::luminance`].
    pub luminance_se: Vec<f64>,
}

/// 95 % confidence intervals on every [`ColourSummary`] metric across `B >= 2`
/// independent batches (leave-one-batch-out jackknife).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ColourSummaryUncertainty {
    /// Number of independent batches.
    pub batches: usize,
    /// Two-sided Student-t 95 % critical value (`df = batches - 1`).
    pub t_critical_95: f64,
    /// CI on [`ColourSummary::max_delta_uv_prime`].
    pub max_delta_uv_prime: ConfidenceInterval,
    /// CI on [`ColourSummary::mean_delta_uv_prime`].
    pub mean_delta_uv_prime: ConfidenceInterval,
    /// CI on [`ColourSummary::p95_delta_uv_prime`].
    pub p95_delta_uv_prime: ConfidenceInterval,
    /// CI on [`ColourSummary::fraction_under_jnd_uv_prime`].
    pub fraction_under_jnd_uv_prime: ConfidenceInterval,
    /// CI on [`ColourSummary::max_delta_e2000`].
    pub max_delta_e2000: ConfidenceInterval,
    /// CI on [`ColourSummary::mean_delta_e2000`].
    pub mean_delta_e2000: ConfidenceInterval,
    /// CI on [`ColourSummary::p95_delta_e2000`].
    pub p95_delta_e2000: ConfidenceInterval,
    /// CI on [`ColourSummary::fraction_under_jnd_e2000`].
    pub fraction_under_jnd_e2000: ConfidenceInterval,
    /// CI on [`ColourSummary::min_luminance`].
    pub min_luminance: ConfidenceInterval,
    /// CI on [`ColourSummary::max_luminance`].
    pub max_luminance: ConfidenceInterval,
    /// CI on [`ColourSummary::mean_luminance`].
    pub mean_luminance: ConfidenceInterval,
    /// CI on [`ColourSummary::luminance_min_over_max`].
    pub luminance_min_over_max: ConfidenceInterval,
}

/// Complete per-cell eyebox colour-uniformity and photometry report.
#[derive(Debug, Clone, PartialEq)]
pub struct ColourMap {
    /// Detector grid definition.
    pub grid: MapGrid,
    /// Number of grid columns.
    pub nx: usize,
    /// Number of grid rows.
    pub ny: usize,
    /// CIE observer used for tristimulus accumulation.
    pub observer: Observer,
    /// Row-major (`iy * nx + ix`) per-cell CIE XYZ values (in `[traced flux] ×
    /// CMF` per cell, or `W · CMF` per cell when calibrated).
    pub xyz: Vec<[f64; 3]>,
    /// Row-major per-cell CIE 1931 `(x, y)` chromaticity (`None` for excluded
    /// dark cells).
    pub xy: Vec<Option<[f64; 2]>>,
    /// Row-major per-cell CIE 1976 `(u′, v′)` chromaticity (`None` for excluded
    /// dark cells).
    pub uv_prime: Vec<Option<(f64, f64)>>,
    /// Row-major per-cell McCamy correlated colour temperature in Kelvin
    /// (`None` for excluded dark cells or singular denominator).
    pub cct_k: Vec<Option<f64>>,
    /// Row-major flag: `true` iff the cell is included and its chromaticity
    /// lies inside McCamy's valid range (`2000–12 500 K` and within `0.05`
    /// CIE 1960 `Δuv` of the Planckian locus).
    pub cct_valid: Vec<bool>,
    /// Row-major per-cell `Δu′v′` against the resolved reference white (`None`
    /// for excluded dark cells).
    pub delta_uv_prime: Vec<Option<f64>>,
    /// Row-major per-cell CIEDE2000 (`ΔE₀₀`) against the resolved reference
    /// white (`None` for excluded dark cells).
    pub delta_e2000: Vec<Option<f64>>,
    /// Row-major per-cell luminance / illuminance in
    /// [`ColourSummary::luminance_unit`].
    pub luminance: Vec<f64>,
    /// Row-major dark-cell exclusion mask (`true` = excluded).
    pub excluded: Vec<bool>,
    /// Display-metrology summary metrics over included cells.
    pub summary: ColourSummary,
    /// Per-cell standard errors when built from `B >= 2` batches; `None` for
    /// single-batch or deterministic maps.
    pub cell_uncertainty: Option<ColourCellUncertainty>,
    /// 95 % confidence intervals on every summary metric when built from
    /// `B >= 2` batches; `None` for single-batch or deterministic maps.
    pub summary_uncertainty: Option<ColourSummaryUncertainty>,
    /// Sum of CIE XYZ deposited inside the eyebox grid.
    pub in_grid_xyz: [f64; 3],
    /// Sum of CIE XYZ that landed on the detector outside the eyebox extent.
    pub outside_xyz: [f64; 3],
    /// Total CIE XYZ delivered to the detector (`in_grid_xyz + outside_xyz`).
    pub delivered_xyz: [f64; 3],
    /// Radiometric energy deposited inside the eyebox grid.
    pub in_grid_energy: f64,
    /// Radiometric energy that landed on the detector outside the eyebox extent.
    pub outside_energy: f64,
    /// Total radiometric energy delivered to the detector
    /// (`in_grid_energy + outside_energy`).
    pub delivered_energy: f64,
    /// Diagnostic notices (e.g. KDE smoothing lower-bound notice).
    pub warnings: Vec<String>,
}

impl ColourMap {
    /// Returns a plain [`XyzMap`] view of [`Self::xyz`].
    #[must_use]
    pub fn xyz_map(&self) -> XyzMap {
        XyzMap {
            nx: self.nx,
            ny: self.ny,
            xyz: self.xyz.clone(),
        }
    }

    /// Converts [`Self::xyz`] to auto-exposed gamma-encoded sRGB `[0, 1]`
    /// pixels for plotting.
    #[must_use]
    pub fn display_rgb_image(&self) -> Vec<[f64; 3]> {
        self.xyz_map().display_rgb_image()
    }

    /// Computes per-cell CIEDE2000 (`ΔE₀₀`) between `self` and `reference`
    /// using `reference`'s resolved reference white.
    ///
    /// # Errors
    /// Returns [`Error::ShapeMismatch`] if the two maps have different cell
    /// counts.
    pub fn delta_e2000_against(&self, reference: &Self) -> Result<taffeta_color::DeltaMap> {
        self.xyz_map()
            .delta_e2000_against(&reference.xyz_map(), reference.summary.reference_xyz)
            .map_err(|e| Error::ShapeMismatch(e.to_string()))
    }

    /// Builds a [`ColourMap`] directly from a pre-accumulated [`XyzMap`] and
    /// accounting totals.
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if `config` or `grid` is invalid, or
    /// [`Error::ShapeMismatch`] if `xyz_map` dimensions do not match `grid`.
    pub fn from_xyz_map(
        grid: MapGrid,
        xyz_map: XyzMap,
        outside_xyz: [f64; 3],
        in_grid_energy: f64,
        outside_energy: f64,
        config: &ColourReportConfig,
    ) -> Result<Self> {
        grid.validate()?;
        config.validate()?;
        if xyz_map.nx != grid.nx || xyz_map.ny != grid.ny || xyz_map.xyz.len() != grid.len() {
            return Err(Error::ShapeMismatch(format!(
                "XyzMap ({} × {}) does not match MapGrid ({} × {})",
                xyz_map.nx, xyz_map.ny, grid.nx, grid.ny
            )));
        }

        let (flux_scale, lum_scale, lum_unit) = calibration_scales(&grid, config.calibration);
        let mut xyz = xyz_map.xyz;
        if flux_scale != 1.0 {
            for c in &mut xyz {
                c[0] *= flux_scale;
                c[1] *= flux_scale;
                c[2] *= flux_scale;
            }
        }
        let in_grid_xyz = sum_xyz(&xyz);
        let scaled_outside_xyz = [
            outside_xyz[0] * flux_scale,
            outside_xyz[1] * flux_scale,
            outside_xyz[2] * flux_scale,
        ];
        let delivered_xyz = [
            in_grid_xyz[0] + scaled_outside_xyz[0],
            in_grid_xyz[1] + scaled_outside_xyz[1],
            in_grid_xyz[2] + scaled_outside_xyz[2],
        ];
        let scaled_in_energy = in_grid_energy * flux_scale;
        let scaled_out_energy = outside_energy * flux_scale;

        Ok(assemble_colour_map(
            grid,
            xyz,
            in_grid_xyz,
            scaled_outside_xyz,
            delivered_xyz,
            scaled_in_energy,
            scaled_out_energy,
            lum_scale,
            lum_unit,
            config,
            Vec::new(),
        ))
    }
}

/// Raw per-batch accumulation output before scaling and colour metrics.
struct RawXyzBatch {
    xyz: Vec<[f64; 3]>,
    in_grid_xyz: [f64; 3],
    outside_xyz: [f64; 3],
    in_grid_energy: f64,
    outside_energy: f64,
    warnings: Vec<String>,
}

/// Neumaier compensated accumulator for `< 1e-14` energy/XYZ closure.
#[derive(Debug, Default, Clone, Copy)]
struct Neumaier {
    sum: f64,
    comp: f64,
}

impl Neumaier {
    #[inline]
    fn add(&mut self, value: f64) {
        let t = self.sum + value;
        if self.sum.abs() >= value.abs() {
            self.comp += (self.sum - t) + value;
        } else {
            self.comp += (value - t) + self.sum;
        }
        self.sum = t;
    }

    #[inline]
    fn total(self) -> f64 {
        self.sum + self.comp
    }
}

fn sum_xyz(cells: &[[f64; 3]]) -> [f64; 3] {
    let mut s = [Neumaier::default(); 3];
    for c in cells {
        s[0].add(c[0]);
        s[1].add(c[1]);
        s[2].add(c[2]);
    }
    [s[0].total(), s[1].total(), s[2].total()]
}

fn calibration_scales(grid: &MapGrid, calibration: Option<PhotometricCalibration>) -> (f64, f64, PhotometricUnit) {
    let Some(cal) = calibration else {
        return (1.0, 1.0, PhotometricUnit::RelativeXyzY);
    };
    let area_mm2 = cal.cell_area_mm2.unwrap_or_else(|| grid.cell_area());
    // Y (in W * CMF) -> illuminance in lux = KM_PHOTOPIC * Y * 1e6 / area_mm2.
    let lux_per_y = KM_PHOTOPIC * 1.0e6 / area_mm2;
    if let Some(omega) = cal.solid_angle_sr {
        let cd_m2_per_y = luminance_cd_m2(lux_per_y, omega);
        (cal.source_flux_w, cd_m2_per_y, PhotometricUnit::LuminanceCdM2)
    } else {
        (cal.source_flux_w, lux_per_y, PhotometricUnit::IlluminanceLux)
    }
}

fn compute_excluded_mask(xyz: &[[f64; 3]], relative_threshold: f64) -> Vec<bool> {
    let max_y = xyz.iter().map(|c| c[1]).fold(0.0_f64, |a, b| if b > a { b } else { a });
    if max_y <= 0.0 {
        return vec![true; xyz.len()];
    }
    let cutoff = max_y * relative_threshold.max(0.0);
    xyz.iter().map(|c| c[1] <= 0.0 || c[1] < cutoff).collect()
}

fn resolve_reference_white(
    xyz: &[[f64; 3]],
    excluded: &[bool],
    white: ColourWhite,
) -> ([f64; 3], [f64; 2], (f64, f64)) {
    let mut sum = [0.0; 3];
    let mut included = 0_usize;
    for (c, &ex) in xyz.iter().zip(excluded) {
        if !ex {
            sum[0] += c[0];
            sum[1] += c[1];
            sum[2] += c[2];
            included += 1;
        }
    }
    let mean_xyz = if included > 0 {
        #[allow(clippy::cast_precision_loss)]
        let inv = 1.0 / included as f64;
        [sum[0] * inv, sum[1] * inv, sum[2] * inv]
    } else {
        [0.0; 3]
    };

    match white {
        ColourWhite::MapMean => {
            if included == 0 {
                ([0.0; 3], [0.0, 0.0], (0.0, 0.0))
            } else {
                (mean_xyz, xy(mean_xyz), uv_prime(mean_xyz))
            }
        }
        ColourWhite::SourceWhite(w) => {
            let ref_xy = xy(w);
            let ref_uv = uv_prime(w);
            let ref_xyz = if included > 0 && w[1] > 0.0 {
                let s = mean_xyz[1] / w[1];
                [w[0] * s, w[1] * s, w[2] * s]
            } else {
                w
            };
            (ref_xyz, ref_xy, ref_uv)
        }
        ColourWhite::ExplicitXyz(w) => (w, xy(w), uv_prime(w)),
        ColourWhite::ExplicitUvPrime(u, v) => {
            let denom = 6.0 * u - 16.0 * v + 12.0;
            let (x, y) = if denom.abs() > 1e-12 {
                (9.0 * u / denom, 4.0 * v / denom)
            } else {
                (0.0, 0.0)
            };
            let target_y = if included > 0 && mean_xyz[1] > 0.0 {
                mean_xyz[1]
            } else {
                1.0
            };
            let ref_xyz = if y > 1e-12 {
                [target_y * x / y, target_y, target_y * (1.0 - x - y) / y]
            } else {
                [0.0, target_y, 0.0]
            };
            (ref_xyz, [x, y], (u, v))
        }
    }
}

fn percentile_95(sorted: &[f64]) -> f64 {
    let m = sorted.len();
    if m == 0 {
        return 0.0;
    }
    if m == 1 {
        return sorted[0];
    }
    #[allow(clippy::cast_precision_loss)]
    let pos = 0.95 * (m - 1) as f64;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let lo = pos.floor() as usize;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let hi = (pos.ceil() as usize).min(m - 1);
    #[allow(clippy::cast_precision_loss)]
    let frac = pos - lo as f64;
    sorted[lo] + frac * (sorted[hi] - sorted[lo])
}

#[allow(clippy::too_many_arguments)]
fn compute_summary_and_deltas(
    xyz: &[[f64; 3]],
    excluded: &[bool],
    lum_scale: f64,
    lum_unit: PhotometricUnit,
    config: &ColourReportConfig,
) -> (ColourSummary, Vec<Option<f64>>, Vec<Option<f64>>) {
    let (ref_xyz, ref_xy, ref_uv) = resolve_reference_white(xyz, excluded, config.white);
    let n = xyz.len();
    let mut duv_map = Vec::with_capacity(n);
    let mut de_map = Vec::with_capacity(n);
    let mut duv_vals = Vec::with_capacity(n);
    let mut de_vals = Vec::with_capacity(n);

    let mut max_duv = 0.0_f64;
    let mut sum_duv = 0.0_f64;
    let mut under_jnd_uv = 0_usize;

    let mut max_de = 0.0_f64;
    let mut sum_de = 0.0_f64;
    let mut under_jnd_de = 0_usize;

    let mut min_lum = f64::INFINITY;
    let mut max_lum = 0.0_f64;
    let mut sum_lum = 0.0_f64;
    let mut included = 0_usize;

    let can_de = ref_xyz[1] > 0.0;

    for (&c, &ex) in xyz.iter().zip(excluded) {
        if ex {
            duv_map.push(None);
            de_map.push(None);
            continue;
        }
        let (u, v) = uv_prime(c);
        let duv = (u - ref_uv.0).hypot(v - ref_uv.1);
        let de = if can_de {
            delta_e2000_xyz(c, ref_xyz, ref_xyz)
        } else {
            0.0
        };
        duv_map.push(Some(duv));
        de_map.push(Some(de));
        duv_vals.push(duv);
        de_vals.push(de);

        if duv > max_duv {
            max_duv = duv;
        }
        sum_duv += duv;
        if duv <= config.jnd_delta_uv_prime {
            under_jnd_uv += 1;
        }

        if de > max_de {
            max_de = de;
        }
        sum_de += de;
        if de <= config.jnd_delta_e2000 {
            under_jnd_de += 1;
        }

        let lum = c[1] * lum_scale;
        if lum < min_lum {
            min_lum = lum;
        }
        if lum > max_lum {
            max_lum = lum;
        }
        sum_lum += lum;
        included += 1;
    }

    duv_vals.sort_by(f64::total_cmp);
    de_vals.sort_by(f64::total_cmp);

    let (mean_duv, p95_duv, frac_uv, mean_de, p95_de, frac_de, min_l, max_l, mean_l, min_over_max) = if included > 0 {
        #[allow(clippy::cast_precision_loss)]
        let inv_n = 1.0 / included as f64;
        #[allow(clippy::cast_precision_loss)]
        let f_uv = under_jnd_uv as f64 * inv_n;
        #[allow(clippy::cast_precision_loss)]
        let f_de = under_jnd_de as f64 * inv_n;
        (
            sum_duv * inv_n,
            percentile_95(&duv_vals),
            f_uv,
            sum_de * inv_n,
            percentile_95(&de_vals),
            f_de,
            min_lum,
            max_lum,
            sum_lum * inv_n,
            if max_lum > 0.0 { min_lum / max_lum } else { 0.0 },
        )
    } else {
        (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    };

    let summary = ColourSummary {
        reference_xyz: ref_xyz,
        reference_xy: ref_xy,
        reference_uv_prime: ref_uv,
        max_delta_uv_prime: max_duv,
        mean_delta_uv_prime: mean_duv,
        p95_delta_uv_prime: p95_duv,
        fraction_under_jnd_uv_prime: frac_uv,
        max_delta_e2000: max_de,
        mean_delta_e2000: mean_de,
        p95_delta_e2000: p95_de,
        fraction_under_jnd_e2000: frac_de,
        min_luminance: min_l,
        max_luminance: max_l,
        mean_luminance: mean_l,
        luminance_min_over_max: min_over_max,
        luminance_unit: lum_unit,
        included_cells: included,
        excluded_cells: n - included,
        total_cells: n,
        jnd_delta_uv_prime: config.jnd_delta_uv_prime,
        jnd_delta_e2000: config.jnd_delta_e2000,
    };

    (summary, duv_map, de_map)
}

#[allow(clippy::too_many_arguments)]
fn assemble_colour_map(
    grid: MapGrid,
    xyz: Vec<[f64; 3]>,
    in_grid_xyz: [f64; 3],
    outside_xyz: [f64; 3],
    delivered_xyz: [f64; 3],
    in_grid_energy: f64,
    outside_energy: f64,
    lum_scale: f64,
    lum_unit: PhotometricUnit,
    config: &ColourReportConfig,
    warnings: Vec<String>,
) -> ColourMap {
    let n = xyz.len();
    let excluded = compute_excluded_mask(&xyz, config.relative_luminance_threshold);
    let (summary, delta_uv_prime, delta_e2000) =
        compute_summary_and_deltas(&xyz, &excluded, lum_scale, lum_unit, config);

    let mut xy_map = Vec::with_capacity(n);
    let mut uv_map = Vec::with_capacity(n);
    let mut cct_k = Vec::with_capacity(n);
    let mut cct_valid = Vec::with_capacity(n);
    let mut luminance = Vec::with_capacity(n);

    for (&c, &ex) in xyz.iter().zip(&excluded) {
        luminance.push(c[1] * lum_scale);
        if ex {
            xy_map.push(None);
            uv_map.push(None);
            cct_k.push(None);
            cct_valid.push(false);
        } else {
            let c_xy = xy(c);
            let c_uv = uv_prime(c);
            let (cct, valid) = cct_mccamy_checked(c_xy);
            xy_map.push(Some(c_xy));
            uv_map.push(Some(c_uv));
            cct_k.push(cct);
            cct_valid.push(valid);
        }
    }

    ColourMap {
        grid,
        nx: grid.nx,
        ny: grid.ny,
        observer: config.observer,
        xyz,
        xy: xy_map,
        uv_prime: uv_map,
        cct_k,
        cct_valid,
        delta_uv_prime,
        delta_e2000,
        luminance,
        excluded,
        summary,
        cell_uncertainty: None,
        summary_uncertainty: None,
        in_grid_xyz,
        outside_xyz,
        delivered_xyz,
        in_grid_energy,
        outside_energy,
        delivered_energy: in_grid_energy + outside_energy,
        warnings,
    }
}

/// Online Welford variance accumulator for leave-one-out jackknife values.
#[derive(Debug, Default, Clone, Copy)]
struct JackWelford {
    count: usize,
    mean: f64,
    m2: f64,
}

impl JackWelford {
    #[inline]
    fn push(&mut self, x: f64) {
        self.count += 1;
        #[allow(clippy::cast_precision_loss)]
        let c = self.count as f64;
        let delta = x - self.mean;
        self.mean += delta / c;
        self.m2 += delta * (x - self.mean);
    }

    #[inline]
    fn jackknife_se(self) -> f64 {
        if self.count < 2 {
            return 0.0;
        }
        #[allow(clippy::cast_precision_loss)]
        let b = self.count as f64;
        (((b - 1.0) / b) * self.m2).sqrt()
    }
}

fn assemble_batched_colour_map(
    grid: MapGrid,
    raw_batches: Vec<RawXyzBatch>,
    config: &ColourReportConfig,
) -> Result<ColourMap> {
    let b = raw_batches.len();
    if b < 2 {
        return Err(Error::InvalidParameter(format!(
            "colour map uncertainty requires at least 2 independent batches, got {b}"
        )));
    }
    let (flux_scale, lum_scale, lum_unit) = calibration_scales(&grid, config.calibration);
    let n_cells = grid.len();
    #[allow(clippy::cast_precision_loss)]
    let bf = b as f64;
    let inv_b = 1.0 / bf;

    // Scale each batch and accumulate totals.
    let mut batches_xyz: Vec<Vec<[f64; 3]>> = Vec::with_capacity(b);
    let mut sum_xyz_cells = vec![[0.0_f64; 3]; n_cells];
    let mut sum_in_xyz = [Neumaier::default(); 3];
    let mut sum_out_xyz = [Neumaier::default(); 3];
    let mut sum_in_e = Neumaier::default();
    let mut sum_out_e = Neumaier::default();
    let mut warnings = Vec::new();

    for (batch_idx, mut raw) in raw_batches.into_iter().enumerate() {
        if batch_idx == 0 {
            warnings = raw.warnings;
        }
        if flux_scale != 1.0 {
            for c in &mut raw.xyz {
                c[0] *= flux_scale;
                c[1] *= flux_scale;
                c[2] *= flux_scale;
            }
        }
        for (dst, &src) in sum_xyz_cells.iter_mut().zip(&raw.xyz) {
            dst[0] += src[0];
            dst[1] += src[1];
            dst[2] += src[2];
        }
        for ch in 0..3 {
            sum_in_xyz[ch].add(raw.in_grid_xyz[ch] * flux_scale);
            sum_out_xyz[ch].add(raw.outside_xyz[ch] * flux_scale);
        }
        sum_in_e.add(raw.in_grid_energy * flux_scale);
        sum_out_e.add(raw.outside_energy * flux_scale);
        batches_xyz.push(raw.xyz);
    }

    let mean_xyz: Vec<[f64; 3]> = sum_xyz_cells
        .iter()
        .map(|s| [s[0] * inv_b, s[1] * inv_b, s[2] * inv_b])
        .collect();
    let in_grid_xyz = [
        sum_in_xyz[0].total() * inv_b,
        sum_in_xyz[1].total() * inv_b,
        sum_in_xyz[2].total() * inv_b,
    ];
    let outside_xyz = [
        sum_out_xyz[0].total() * inv_b,
        sum_out_xyz[1].total() * inv_b,
        sum_out_xyz[2].total() * inv_b,
    ];
    let delivered_xyz = [
        in_grid_xyz[0] + outside_xyz[0],
        in_grid_xyz[1] + outside_xyz[1],
        in_grid_xyz[2] + outside_xyz[2],
    ];
    let in_grid_energy = sum_in_e.total() * inv_b;
    let outside_energy = sum_out_e.total() * inv_b;

    let mut map = assemble_colour_map(
        grid,
        mean_xyz,
        in_grid_xyz,
        outside_xyz,
        delivered_xyz,
        in_grid_energy,
        outside_energy,
        lum_scale,
        lum_unit,
        config,
        warnings,
    );

    // Per-cell XYZ and luminance SE via exact two-pass sample variance over batches.
    let denom = bf * (bf - 1.0);
    let mut xyz_se = vec![[0.0_f64; 3]; n_cells];
    let mut luminance_se = vec![0.0_f64; n_cells];
    for i in 0..n_cells {
        let m = map.xyz[i];
        let mut ss = [0.0_f64; 3];
        for batch in &batches_xyz {
            let v = batch[i];
            ss[0] += (v[0] - m[0]).powi(2);
            ss[1] += (v[1] - m[1]).powi(2);
            ss[2] += (v[2] - m[2]).powi(2);
        }
        let se = [(ss[0] / denom).sqrt(), (ss[1] / denom).sqrt(), (ss[2] / denom).sqrt()];
        xyz_se[i] = se;
        luminance_se[i] = se[1] * lum_scale;
    }

    // Leave-one-batch-out jackknife for nonlinear per-cell (u′, v′, ΔE00) and
    // all 12 summary metrics, keeping the pooled map's dark-cell exclusion mask
    // fixed so every included cell has B valid LOO evaluations.
    let inv_bm1 = 1.0 / (bf - 1.0);
    let mut loo_xyz = vec![[0.0_f64; 3]; n_cells];
    let mut u_jack = vec![JackWelford::default(); n_cells];
    let mut v_jack = vec![JackWelford::default(); n_cells];
    let mut de_jack = vec![JackWelford::default(); n_cells];

    let mut s_max_duv = JackWelford::default();
    let mut s_mean_duv = JackWelford::default();
    let mut s_p95_duv = JackWelford::default();
    let mut s_f_uv = JackWelford::default();
    let mut s_max_de = JackWelford::default();
    let mut s_mean_de = JackWelford::default();
    let mut s_p95_de = JackWelford::default();
    let mut s_f_de = JackWelford::default();
    let mut s_min_l = JackWelford::default();
    let mut s_max_l = JackWelford::default();
    let mut s_mean_l = JackWelford::default();
    let mut s_mm_l = JackWelford::default();

    for batch in &batches_xyz {
        for i in 0..n_cells {
            let s = sum_xyz_cells[i];
            let v = batch[i];
            loo_xyz[i] = [
                (s[0] - v[0]) * inv_bm1,
                (s[1] - v[1]) * inv_bm1,
                (s[2] - v[2]) * inv_bm1,
            ];
        }
        let (loo_summary, _, loo_de) = compute_summary_and_deltas(&loo_xyz, &map.excluded, lum_scale, lum_unit, config);

        for i in 0..n_cells {
            if !map.excluded[i] {
                let (u, v) = uv_prime(loo_xyz[i]);
                u_jack[i].push(u);
                v_jack[i].push(v);
                if let Some(de) = loo_de[i] {
                    de_jack[i].push(de);
                }
            }
        }

        s_max_duv.push(loo_summary.max_delta_uv_prime);
        s_mean_duv.push(loo_summary.mean_delta_uv_prime);
        s_p95_duv.push(loo_summary.p95_delta_uv_prime);
        s_f_uv.push(loo_summary.fraction_under_jnd_uv_prime);
        s_max_de.push(loo_summary.max_delta_e2000);
        s_mean_de.push(loo_summary.mean_delta_e2000);
        s_p95_de.push(loo_summary.p95_delta_e2000);
        s_f_de.push(loo_summary.fraction_under_jnd_e2000);
        s_min_l.push(loo_summary.min_luminance);
        s_max_l.push(loo_summary.max_luminance);
        s_mean_l.push(loo_summary.mean_luminance);
        s_mm_l.push(loo_summary.luminance_min_over_max);
    }

    let u_prime_se: Vec<Option<f64>> = map
        .excluded
        .iter()
        .enumerate()
        .map(|(i, &ex)| if ex { None } else { Some(u_jack[i].jackknife_se()) })
        .collect();
    let v_prime_se: Vec<Option<f64>> = map
        .excluded
        .iter()
        .enumerate()
        .map(|(i, &ex)| if ex { None } else { Some(v_jack[i].jackknife_se()) })
        .collect();
    let delta_e2000_se: Vec<Option<f64>> = map
        .excluded
        .iter()
        .enumerate()
        .map(|(i, &ex)| if ex { None } else { Some(de_jack[i].jackknife_se()) })
        .collect();

    let t_crit = student_t_95(b - 1);
    let s = &map.summary;

    map.cell_uncertainty = Some(ColourCellUncertainty {
        batches: b,
        t_critical_95: t_crit,
        xyz_se,
        u_prime_se,
        v_prime_se,
        delta_e2000_se,
        luminance_se,
    });
    map.summary_uncertainty = Some(ColourSummaryUncertainty {
        batches: b,
        t_critical_95: t_crit,
        max_delta_uv_prime: ConfidenceInterval::new(s.max_delta_uv_prime, s_max_duv.jackknife_se(), t_crit),
        mean_delta_uv_prime: ConfidenceInterval::new(s.mean_delta_uv_prime, s_mean_duv.jackknife_se(), t_crit),
        p95_delta_uv_prime: ConfidenceInterval::new(s.p95_delta_uv_prime, s_p95_duv.jackknife_se(), t_crit),
        fraction_under_jnd_uv_prime: ConfidenceInterval::new(
            s.fraction_under_jnd_uv_prime,
            s_f_uv.jackknife_se(),
            t_crit,
        ),
        max_delta_e2000: ConfidenceInterval::new(s.max_delta_e2000, s_max_de.jackknife_se(), t_crit),
        mean_delta_e2000: ConfidenceInterval::new(s.mean_delta_e2000, s_mean_de.jackknife_se(), t_crit),
        p95_delta_e2000: ConfidenceInterval::new(s.p95_delta_e2000, s_p95_de.jackknife_se(), t_crit),
        fraction_under_jnd_e2000: ConfidenceInterval::new(s.fraction_under_jnd_e2000, s_f_de.jackknife_se(), t_crit),
        min_luminance: ConfidenceInterval::new(s.min_luminance, s_min_l.jackknife_se(), t_crit),
        max_luminance: ConfidenceInterval::new(s.max_luminance, s_max_l.jackknife_se(), t_crit),
        mean_luminance: ConfidenceInterval::new(s.mean_luminance, s_mean_l.jackknife_se(), t_crit),
        luminance_min_over_max: ConfidenceInterval::new(s.luminance_min_over_max, s_mm_l.jackknife_se(), t_crit),
    });

    Ok(map)
}

fn accumulate_hero_raw<'a, const N: usize>(
    eyebox: &Eyebox,
    scene: &Scene,
    results: impl Iterator<Item = &'a HeroTraceResult<N>>,
    config: &ColourReportConfig,
) -> Result<RawXyzBatch> {
    let Some(det) = scene.surface(eyebox.detector) else {
        return Err(Error::InvalidParameter(format!(
            "no surface with id {}",
            eyebox.detector
        )));
    };
    let grid = eyebox.grid();
    let frame = &det.surface.frame;

    match config.estimator {
        ColourEstimator::Binned(sub_bin) => {
            let mut xyz = vec![[0.0_f64; 3]; grid.len()];
            let mut in_xyz = [Neumaier::default(); 3];
            let mut out_xyz = [Neumaier::default(); 3];
            let mut in_e = Neumaier::default();
            let mut out_e = Neumaier::default();

            for res in results {
                for hit in &res.detector_hits {
                    if hit.surface != eyebox.detector {
                        continue;
                    }
                    let local = frame.to_local_point(hit.point);
                    let pt = Vec2::new(local.x, local.y);
                    let c = hit.xyz(config.observer);
                    let e = hit.total_energy();
                    let inside = deposit_with(&grid, sub_bin, pt, |cell, weight| {
                        xyz[cell][0] += c[0] * weight;
                        xyz[cell][1] += c[1] * weight;
                        xyz[cell][2] += c[2] * weight;
                    });
                    if inside {
                        in_xyz[0].add(c[0]);
                        in_xyz[1].add(c[1]);
                        in_xyz[2].add(c[2]);
                        in_e.add(e);
                    } else {
                        out_xyz[0].add(c[0]);
                        out_xyz[1].add(c[1]);
                        out_xyz[2].add(c[2]);
                        out_e.add(e);
                    }
                }
            }

            Ok(RawXyzBatch {
                xyz,
                in_grid_xyz: [in_xyz[0].total(), in_xyz[1].total(), in_xyz[2].total()],
                outside_xyz: [out_xyz[0].total(), out_xyz[1].total(), out_xyz[2].total()],
                in_grid_energy: in_e.total(),
                outside_energy: out_e.total(),
                warnings: Vec::new(),
            })
        }
        ColourEstimator::AdaptiveKde(kde) => {
            let mut points: Vec<(Vec2, [f64; 3])> = Vec::new();
            let mut in_e = Neumaier::default();
            let mut out_e = Neumaier::default();

            for res in results {
                for hit in &res.detector_hits {
                    if hit.surface != eyebox.detector {
                        continue;
                    }
                    let local = frame.to_local_point(hit.point);
                    let pt = Vec2::new(local.x, local.y);
                    let c = hit.xyz(config.observer);
                    let e = hit.total_energy();
                    if pt.x.is_finite() && pt.y.is_finite() && grid.contains(pt) {
                        in_e.add(e);
                    } else {
                        out_e.add(e);
                    }
                    points.push((pt, c));
                }
            }

            let kde_map = kde.estimate_channels(&grid, &points)?;
            Ok(RawXyzBatch {
                xyz: kde_map.cell_totals,
                in_grid_xyz: kde_map.in_grid_totals,
                outside_xyz: kde_map.outside_totals,
                in_grid_energy: in_e.total(),
                outside_energy: out_e.total(),
                warnings: kde_map.warnings,
            })
        }
    }
}

impl Eyebox {
    /// Builds a complete per-cell [`ColourMap`] from hero-wavelength trace
    /// results (scalar or polarized) in one call.
    ///
    /// Uses `config.estimator` ([`ColourEstimator::Binned`] or
    /// [`ColourEstimator::AdaptiveKde`] with shared bandwidth across X, Y, Z),
    /// applies optional [`PhotometricCalibration`], excludes dark cells below
    /// `config.relative_luminance_threshold * max(Y)`, and computes per-cell
    /// `xy`, `u′v′`, McCamy CCT (with validity mask), `Δu′v′`, `ΔE₀₀`,
    /// luminance/illuminance, and display-metrology summary metrics.
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if the detector surface is not in
    /// `scene` or any configuration parameter is invalid.
    pub fn colour_map_from_hero<const N: usize>(
        &self,
        scene: &Scene,
        results: &[HeroTraceResult<N>],
        config: &ColourReportConfig,
    ) -> Result<ColourMap> {
        let grid = self.grid();
        grid.validate()?;
        config.validate()?;
        let raw = accumulate_hero_raw(self, scene, results.iter(), config)?;
        let (flux_scale, lum_scale, lum_unit) = calibration_scales(&grid, config.calibration);
        let mut xyz = raw.xyz;
        if flux_scale != 1.0 {
            for c in &mut xyz {
                c[0] *= flux_scale;
                c[1] *= flux_scale;
                c[2] *= flux_scale;
            }
        }
        let in_grid_xyz = [
            raw.in_grid_xyz[0] * flux_scale,
            raw.in_grid_xyz[1] * flux_scale,
            raw.in_grid_xyz[2] * flux_scale,
        ];
        let outside_xyz = [
            raw.outside_xyz[0] * flux_scale,
            raw.outside_xyz[1] * flux_scale,
            raw.outside_xyz[2] * flux_scale,
        ];
        let delivered_xyz = [
            in_grid_xyz[0] + outside_xyz[0],
            in_grid_xyz[1] + outside_xyz[1],
            in_grid_xyz[2] + outside_xyz[2],
        ];
        Ok(assemble_colour_map(
            grid,
            xyz,
            in_grid_xyz,
            outside_xyz,
            delivered_xyz,
            raw.in_grid_energy * flux_scale,
            raw.outside_energy * flux_scale,
            lum_scale,
            lum_unit,
            config,
            raw.warnings,
        ))
    }

    /// Builds a [`ColourMap`] with per-cell standard errors and 95 % summary
    /// confidence intervals from `B >= 2` independent hero trace batches
    /// (scalar or polarized).
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if `batches.len() < 2`, the detector
    /// surface is not in `scene`, or any configuration parameter is invalid.
    pub fn colour_map_from_hero_batches<const N: usize>(
        &self,
        scene: &Scene,
        batches: &[Vec<HeroTraceResult<N>>],
        config: &ColourReportConfig,
    ) -> Result<ColourMap> {
        let grid = self.grid();
        grid.validate()?;
        config.validate()?;
        if batches.len() < 2 {
            return Err(Error::InvalidParameter(format!(
                "colour_map_from_hero_batches requires at least 2 batches, got {}",
                batches.len()
            )));
        }
        let mut raw_batches = Vec::with_capacity(batches.len());
        for batch in batches {
            raw_batches.push(accumulate_hero_raw(self, scene, batch.iter(), config)?);
        }
        assemble_batched_colour_map(grid, raw_batches, config)
    }

    /// Builds a [`ColourMap`] from unpolarized polarized-hero trace pairs
    /// ([`crate::Tracer::trace_hero_polarized_unpolarized`]).
    ///
    /// # Errors
    /// See [`Self::colour_map_from_hero`].
    pub fn colour_map_from_hero_unpolarized<const N: usize>(
        &self,
        scene: &Scene,
        results: &[[HeroTraceResult<N>; 2]],
        config: &ColourReportConfig,
    ) -> Result<ColourMap> {
        let grid = self.grid();
        grid.validate()?;
        config.validate()?;
        let raw = accumulate_hero_raw(self, scene, results.iter().flat_map(|pair| pair.iter()), config)?;
        let (flux_scale, lum_scale, lum_unit) = calibration_scales(&grid, config.calibration);
        let mut xyz = raw.xyz;
        if flux_scale != 1.0 {
            for c in &mut xyz {
                c[0] *= flux_scale;
                c[1] *= flux_scale;
                c[2] *= flux_scale;
            }
        }
        let in_grid_xyz = [
            raw.in_grid_xyz[0] * flux_scale,
            raw.in_grid_xyz[1] * flux_scale,
            raw.in_grid_xyz[2] * flux_scale,
        ];
        let outside_xyz = [
            raw.outside_xyz[0] * flux_scale,
            raw.outside_xyz[1] * flux_scale,
            raw.outside_xyz[2] * flux_scale,
        ];
        let delivered_xyz = [
            in_grid_xyz[0] + outside_xyz[0],
            in_grid_xyz[1] + outside_xyz[1],
            in_grid_xyz[2] + outside_xyz[2],
        ];
        Ok(assemble_colour_map(
            grid,
            xyz,
            in_grid_xyz,
            outside_xyz,
            delivered_xyz,
            raw.in_grid_energy * flux_scale,
            raw.outside_energy * flux_scale,
            lum_scale,
            lum_unit,
            config,
            raw.warnings,
        ))
    }

    /// Builds a [`ColourMap`] with per-cell standard errors and 95 % summary
    /// confidence intervals from `B >= 2` independent batches of unpolarized
    /// polarized-hero trace pairs.
    ///
    /// # Errors
    /// See [`Self::colour_map_from_hero_batches`].
    pub fn colour_map_from_hero_unpolarized_batches<const N: usize>(
        &self,
        scene: &Scene,
        batches: &[Vec<[HeroTraceResult<N>; 2]>],
        config: &ColourReportConfig,
    ) -> Result<ColourMap> {
        let grid = self.grid();
        grid.validate()?;
        config.validate()?;
        if batches.len() < 2 {
            return Err(Error::InvalidParameter(format!(
                "colour_map_from_hero_unpolarized_batches requires at least 2 batches, got {}",
                batches.len()
            )));
        }
        let mut raw_batches = Vec::with_capacity(batches.len());
        for batch in batches {
            raw_batches.push(accumulate_hero_raw(
                self,
                scene,
                batch.iter().flat_map(|pair| pair.iter()),
                config,
            )?);
        }
        assemble_batched_colour_map(grid, raw_batches, config)
    }

    /// Builds a deterministic per-cell [`ColourMap`] from an M1 spectral beam
    /// quadrature result ([`crate::BeamTracer::trace_spectral_xyz`]).
    ///
    /// Uses exact polygon-cell integration over the eyebox grid (`config.estimator`
    /// is ignored because M1 beams are already analytically integrated).
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if `config` or the eyebox grid is
    /// invalid.
    pub fn colour_map_from_beam(&self, beam_xyz: &BeamSpectralXyz, config: &ColourReportConfig) -> Result<ColourMap> {
        let grid = self.grid();
        grid.validate()?;
        config.validate()?;
        let xyz_map = beam_xyz.xyz_map(
            self.extent_x_mm,
            self.extent_y_mm,
            self.bins_x,
            self.bins_y,
            config.observer,
        )?;
        let in_grid_xyz = sum_xyz(&xyz_map.xyz);
        let mut total_xyz = [0.0_f64; 3];
        let mut total_energy = 0.0_f64;
        for (wl, w, res) in &beam_xyz.per_wavelength {
            let c = cmf(config.observer, *wl);
            let ew = res.delivered * (*w);
            total_xyz[0] += ew * c[0];
            total_xyz[1] += ew * c[1];
            total_xyz[2] += ew * c[2];
            total_energy += ew;
        }
        let outside_xyz = [
            (total_xyz[0] - in_grid_xyz[0]).max(0.0),
            (total_xyz[1] - in_grid_xyz[1]).max(0.0),
            (total_xyz[2] - in_grid_xyz[2]).max(0.0),
        ];
        // Compute in-grid radiometric energy by summing cell maps across quadrature wavelengths.
        let mut in_grid_energy = 0.0_f64;
        for (_, w, res) in &beam_xyz.per_wavelength {
            let cell_e = crate::beam::eyebox::cell_map(
                &res.detector_beams,
                self.extent_x_mm,
                self.extent_y_mm,
                self.bins_x,
                self.bins_y,
            );
            in_grid_energy += cell_e.iter().sum::<f64>() * (*w);
        }
        let outside_energy = (total_energy - in_grid_energy).max(0.0);

        ColourMap::from_xyz_map(grid, xyz_map, outside_xyz, in_grid_energy, outside_energy, config)
    }
}
