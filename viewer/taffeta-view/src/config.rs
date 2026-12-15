//! Viewer controls backed by the waveguide solver configurations.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use taffeta_waveguide::{
    BeamConfig, CutoffPolicy, CvCoefficient, DEFAULT_WINDOW_SIZE, HeroConfig, MergePolicy,
    RouletteSampling, Sequence, SpectralSource, TraceConfig, TraceMode, WavelengthDomain,
};

use crate::hero::HeroSettings;
use crate::preferences::ConfigDocument;

/// Colour trace path.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Solver {
    /// Individual sampled rays.
    Stochastic,
    /// Polygon beams with spectral quadrature.
    Beam,
    /// Correlated spectral companions.
    Hero,
}

macro_rules! options {
    ($name:ident: $($variant:ident => $label:literal),+ $(,)?) => {
        impl $name {
            /// Values and labels in order of display.
            pub const OPTIONS: &'static [(Self, &'static str)] = &[$((Self::$variant, $label)),+];
        }
    };
}
options!(Solver: Stochastic => "Stochastic", Beam => "Beam tracer", Hero => "Hero");

/// Viewer selection for wavelength sampling support.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Domain {
    /// Use the selected source spectrum as-is.
    Source,
    /// Trace monochromatic light.
    Fixed,
    /// Sample uniformly over a wavelength interval.
    Band,
}
options!(Domain: Source => "Source spectrum", Fixed => "Fixed wavelength", Band => "Uniform band");

/// Serializable mapping of beam merge modes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Merge {
    /// No merge.
    None,
    /// Exact path signatures.
    Signature,
    /// Geometric merge.
    Geometry,
    /// Adaptive geometric merge.
    AutoGeometry,
    /// Adaptive signature merge.
    AutoSignature,
}
options!(Merge: None => "None", Signature => "Signature", Geometry => "Geometry", AutoGeometry => "Auto geometry", AutoSignature => "Auto signature");

impl From<Merge> for MergePolicy {
    fn from(value: Merge) -> Self {
        match value {
            Merge::None => Self::None,
            Merge::Signature => Self::Signature,
            Merge::Geometry => Self::Geometry,
            Merge::AutoGeometry => Self::auto_geometry(),
            Merge::AutoSignature => Self::auto_signature(),
        }
    }
}

/// Serializable roulette proposals alongside deterministic branching.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Branching {
    /// Exact branching.
    Deterministic,
    /// Weighted lottery.
    Plain,
    /// Look ahead for the detector.
    EyeboxAware,
    /// Train a proposal on pilot rays.
    Guided,
}
options!(Branching: Deterministic => "Deterministic", Plain => "Plain roulette", EyeboxAware => "Eyebox-aware roulette", Guided => "Guided roulette");

/// Variance correction for a polarized monochromatic stochastic trace.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum ControlVariate {
    /// Trace without a control.
    #[default]
    Off,
    /// Use the scalar beam result with a unit coefficient.
    Unit,
    /// Train coefficients on two independent pilot batches.
    Pilot,
}
options!(ControlVariate: Off => "Off", Unit => "Unit coefficient", Pilot => "Pilot optimal");

/// Form controls used to determine applicability and validation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Control {
    /// Number of launches or quadrature nodes.
    Rays,
    /// Seed for sampling and per-ray branching.
    Seed,
    /// Energy cutoff.
    Cutoff,
    /// Maximum depth.
    Depth,
    /// Maximum interactions.
    Interactions,
    /// Draw pseudo-random points instead of Sobol points.
    Pseudo,
    /// Branching proposal.
    Branching,
    /// Roulette at the cutoff.
    RouletteCutoff,
    /// Weight-window ratio, zero disables.
    Window,
    /// Control-variate baseline.
    ControlVariate,
    /// Merge policy.
    Merge,
    /// Wavelength domain.
    Domain,
    /// Fixed wavelength or band minimum.
    MinNm,
    /// Band maximum.
    MaxNm,
    /// Propagate polarization.
    Polarized,
}

/// Serializable viewer controls. Optical solver settings are converted at submission time.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Settings {
    /// Trace algorithm.
    pub solver: Solver,
    /// Launch count per independent batch, or the beam quadrature count.
    pub rays: usize,
    /// Base seed.
    pub seed: u64,
    /// Absolute ray cutoff or relative beam cutoff.
    pub cutoff: f64,
    /// Branch depth cap.
    pub depth: u32,
    /// Total interaction cap.
    pub interactions: usize,
    /// Pseudo-random sampling instead of Sobol.
    pub pseudo: bool,
    /// Branching choice.
    pub branching: Branching,
    /// Use unbiased cutoffs under roulette.
    pub roulette_cutoff: bool,
    /// Weight-window ratio, zero disables.
    pub window: f64,
    /// Control-variate option for the polarized monochromatic stochastic solver.
    pub control_variate: ControlVariate,
    /// Beam merge strategy.
    pub merge: Merge,
    /// Wavelength support.
    pub domain: Domain,
    /// Fixed wavelength or lower band bound in nm.
    pub min_nm: f64,
    /// Upper band bound in nm.
    pub max_nm: f64,
    /// Propagate polarization.
    pub polarized: bool,
    /// Spectral batches for the hero tracer.
    pub hero: HeroSettings,
}

impl Default for Settings {
    fn default() -> Self {
        let trace = TraceConfig::default();
        let beam = BeamConfig::default();
        Self {
            solver: Solver::Hero,
            rays: 1024,
            seed: trace.seed,
            cutoff: trace.energy_cutoff,
            depth: trace.max_depth,
            interactions: trace.max_interactions,
            pseudo: Sequence::default() == Sequence::Pseudo,
            branching: Branching::Deterministic,
            roulette_cutoff: trace.cutoff_policy == CutoffPolicy::Roulette,
            window: 0.0,
            control_variate: ControlVariate::Off,
            merge: if beam.merge == MergePolicy::None {
                Merge::None
            } else {
                Merge::AutoGeometry
            },
            domain: Domain::Source,
            min_nm: 532.0,
            max_nm: 780.0,
            polarized: beam.polarized,
            hero: HeroSettings::default(),
        }
    }
}

impl Settings {
    /// Settings for the selected solver from its library defaults.
    pub fn defaults(solver: Solver) -> Self {
        let mut settings = Self {
            solver,
            ..Self::default()
        };
        if solver == Solver::Beam {
            let beam = BeamConfig::default();
            settings.rays = 64;
            settings.cutoff = beam.energy_cutoff;
            settings.depth = beam.max_depth;
            settings.interactions = beam.max_interactions;
        }
        settings
    }

    /// Disabled reason in the current solver, if any.
    pub fn disabled(&self, option: Control) -> Option<&'static str> {
        match option {
            Control::ControlVariate if self.solver != Solver::Stochastic => {
                Some("Requires the stochastic ray tracer.")
            }
            Control::ControlVariate if !self.polarized => {
                Some("Enable polarization to use a scalar control.")
            }
            Control::ControlVariate if self.domain != Domain::Fixed => {
                Some("The beam control requires a fixed wavelength.")
            }
            Control::ControlVariate if self.branching == Branching::Deterministic => {
                Some("Select a roulette branching mode.")
            }
            Control::Seed
            | Control::Pseudo
            | Control::Branching
            | Control::RouletteCutoff
            | Control::Window
                if self.solver == Solver::Beam =>
            {
                Some("Polygon quadrature does not sample ray branches.")
            }
            Control::Window | Control::RouletteCutoff
                if self.branching == Branching::Deterministic =>
            {
                Some("Select a roulette branching mode first.")
            }
            Control::Merge if self.solver != Solver::Beam => {
                Some("Only the beam tracer merges polygons.")
            }
            Control::MinNm | Control::MaxNm if self.domain == Domain::Source => {
                Some("Wavelengths come from the selected spectrum.")
            }
            Control::MaxNm if self.domain == Domain::Fixed => {
                Some("A fixed wavelength uses one value.")
            }
            _ => None,
        }
    }

    /// Check bounds before sending values to the engine.
    pub fn validate(&self) -> Result<(), &'static str> {
        if self.solver == Solver::Beam && !(1..=1024).contains(&self.rays) {
            return Err("Beam quadrature nodes must be in 1–1024.");
        }
        if self.solver != Solver::Beam && !(1..=16_384).contains(&self.rays) {
            return Err("Ray launches must be in 1–16384.");
        }
        if !(0.0..=1.0).contains(&self.cutoff) {
            return Err("Cutoff must be in 0–1.");
        }
        if !(1..=1024).contains(&self.depth) {
            return Err("Depth must be in 1–1024.");
        }
        if !(1..=10_000_000).contains(&self.interactions) {
            return Err("Interactions must be in 1–10000000.");
        }
        if self.disabled(Control::Window).is_none()
            && self.window != 0.0
            && !(1.0..=100.0).contains(&self.window)
        {
            return Err("Weight window must be 0 (off) or in 1–100.");
        }
        if self.domain != Domain::Source && !(1.0..=100_000.0).contains(&self.min_nm) {
            return Err("First wavelength must be in 1–100000 nm.");
        }
        if self.domain == Domain::Band
            && (!(1.0..=100_000.0).contains(&self.max_nm) || self.max_nm <= self.min_nm)
        {
            return Err("Band maximum must exceed its minimum and be at most 100000 nm.");
        }
        if self.solver == Solver::Hero {
            self.hero.validate()?;
            if self.rays * self.hero.batches > 131_072 {
                return Err("The hero launch count across all batches must be at most 131072.");
            }
        }
        if self.coefficient().is_some()
            && self.sequence() == Sequence::Sobol
            && !self.rays.is_power_of_two()
        {
            return Err("The Sobol control variate requires a power-of-two launch count.");
        }
        Ok(())
    }

    /// Engine tracing configuration.
    pub fn trace(&self, detector: usize) -> TraceConfig {
        TraceConfig {
            mode: if self.branching == Branching::Deterministic {
                TraceMode::Deterministic
            } else {
                TraceMode::RussianRoulette
            },
            roulette_sampling: match self.branching {
                Branching::Deterministic | Branching::EyeboxAware => RouletteSampling::EyeboxAware,
                Branching::Plain => RouletteSampling::Plain,
                Branching::Guided => RouletteSampling::Guided,
            },
            cutoff_policy: if self.roulette_cutoff {
                CutoffPolicy::Roulette
            } else {
                CutoffPolicy::Truncate
            },
            energy_cutoff: self.cutoff,
            max_depth: self.depth,
            seed: self.seed,
            max_interactions: self.interactions,
            eyebox: Some(detector),
            ..TraceConfig::default()
        }
    }

    /// Engine beam configuration.
    pub fn beam(&self, detector: usize) -> BeamConfig {
        BeamConfig::default()
            .with_eyebox(detector)
            .with_merge(self.merge.into())
            .with_energy_cutoff(self.cutoff)
            .with_max_depth(self.depth)
            .with_max_interactions(self.interactions)
            .with_polarized(self.polarized)
    }

    /// Engine spectral dispersion configuration.
    pub fn hero(&self) -> HeroConfig {
        HeroConfig::default().with_policy(self.hero.dispersion())
    }

    /// Source distribution used for launch wavelengths.
    pub fn wavelength(&self, source: SpectralSource) -> WavelengthDomain {
        match self.domain {
            Domain::Source => WavelengthDomain::Spectral(source),
            Domain::Fixed => WavelengthDomain::Fixed(self.min_nm),
            Domain::Band => WavelengthDomain::Band {
                min_nm: self.min_nm,
                max_nm: self.max_nm,
            },
        }
    }

    /// Point sequence used for spatial and wavelength sampling.
    pub fn sequence(&self) -> Sequence {
        if self.pseudo {
            Sequence::Pseudo
        } else {
            Sequence::Sobol
        }
    }

    /// Ratio to use for a supported, enabled weight window.
    pub fn window_size(&self) -> Option<f64> {
        (self.disabled(Control::Window).is_none() && self.window != 0.0).then_some(self.window)
    }

    /// Control-variate coefficient for a supported, enabled mode.
    pub fn coefficient(&self) -> Option<CvCoefficient> {
        if self.disabled(Control::ControlVariate).is_some() {
            return None;
        }
        match self.control_variate {
            ControlVariate::Off => None,
            ControlVariate::Unit => Some(CvCoefficient::Unit),
            ControlVariate::Pilot => Some(CvCoefficient::PilotOptimal { pilot_batches: 2 }),
        }
    }
}

/// Default ratio displayed in the weight-window help.
pub const WINDOW_DEFAULT: f64 = DEFAULT_WINDOW_SIZE;

/// Saved named configurations.
#[derive(Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct TracePresets {
    /// Names and associated configurations.
    pub entries: BTreeMap<String, Settings>,
}

impl ConfigDocument for TracePresets {
    const FILE_NAME: &'static str = "traces.json";
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn presets_round_trip() -> serde_json::Result<()> {
        let presets = TracePresets {
            entries: [
                ("Beam".into(), Settings::defaults(Solver::Beam)),
                (
                    "Ray".into(),
                    Settings {
                        seed: u64::MAX,
                        pseudo: true,
                        ..Settings::defaults(Solver::Stochastic)
                    },
                ),
            ]
            .into(),
        };
        assert_eq!(
            presets,
            serde_json::from_slice(&serde_json::to_vec(&presets)?)?
        );
        Ok(())
    }

    #[test]
    fn solver_applicability() {
        let mut settings = Settings::defaults(Solver::Beam);
        assert!(settings.disabled(Control::Merge).is_none());
        assert!(settings.disabled(Control::Seed).is_some());
        assert!(settings.disabled(Control::Window).is_some());
        settings.solver = Solver::Stochastic;
        assert!(settings.disabled(Control::Merge).is_some());
        assert!(settings.disabled(Control::Pseudo).is_none());
        assert!(settings.disabled(Control::Window).is_some());
        settings.branching = Branching::Plain;
        assert!(settings.disabled(Control::Window).is_none());
        settings.solver = Solver::Hero;
        assert!(settings.disabled(Control::Window).is_none());
        assert!(settings.disabled(Control::Polarized).is_none());
        settings.domain = Domain::Fixed;
        assert!(settings.disabled(Control::MinNm).is_none());
        assert!(settings.disabled(Control::MaxNm).is_some());
    }
}
