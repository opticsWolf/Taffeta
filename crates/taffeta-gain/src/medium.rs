//! A pumped medium, and what one pass through it does to the light.

use std::sync::Arc;

use taffeta_core::{Frame, Vec3};

use crate::error::{GainError, Result, positive};
use crate::pump::Pump;
use crate::saturation::Saturation;
use crate::spectral::CrossSections;

/// Nanometres per millimetre.
const NM_PER_MM: f64 = 1e6;

/// How the light is amplified.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum GainModel {
    /// A fixed energy factor for every pass (G1).
    ///
    /// A pass is one straight run between two surfaces of the medium, whatever
    /// its length. It is bookkeeping for laying out a chain. A ray that bounces
    /// inside a slab collects the factor on every leg.
    PerPass {
        /// Energy out over energy in, positive.
        factor: f64,
    },
    /// Small-signal gain with a place (G2): the local gain is `g₀·β(r)`, and a
    /// pass multiplies the energy by `exp(g₀·∫β ds)` along its own chord.
    SmallSignal {
        /// The peak gain `g₀` per mm. Negative for an absorbing dopant.
        peak_per_mm: f64,
        /// The pump shape `β`.
        pump: Pump,
    },
    /// Gain from cross sections (G3): `g(r, λ) = σ_e(λ)·N₂(r) − σ_a(λ)·N₁(r)`.
    ///
    /// The pump moves ions from the lower to the upper manifold, so
    /// `N₂(r) = N₂·β(r)` and `N₁(r) = N₁ + N₂ − N₂(r)`: where the pump does not
    /// reach, all ions are below and absorb.
    Spectral {
        /// The cross sections.
        cross_sections: Arc<CrossSections>,
        /// `N₂` per mm³ where the pump is one.
        upper_per_mm3: f64,
        /// `N₁` per mm³ where the pump is one.
        lower_per_mm3: f64,
        /// The pump shape `β`.
        pump: Pump,
    },
}

/// The passive loss of the host material, which acts together with the gain.
///
/// The tracers apply bulk absorption only when asked to: by default a material's
/// `k` only enters their Fresnel coefficients. A pumped element therefore brings
/// its host loss with it.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub enum HostLoss {
    /// `4πk/λ` with the material's own extinction coefficient `k`: the imaginary
    /// part of its index, or in a trace with bulk absorption its bulk extinction,
    /// which for a catalogue glass is the measured one. The default.
    #[default]
    Material,
    /// No loss, whatever the material says.
    None,
    /// A given absorption coefficient, per mm.
    PerMm(f64),
}

impl HostLoss {
    /// Absorption coefficient per mm in a material of extinction `k`.
    ///
    /// A negative `k` gives a negative value: a medium that amplifies.
    #[must_use]
    pub fn per_mm(&self, k: f64, wavelength_nm: f64) -> f64 {
        match *self {
            Self::Material if k == 0.0 => 0.0,
            Self::Material => 4.0 * core::f64::consts::PI * k * NM_PER_MM / wavelength_nm,
            Self::None => 0.0,
            Self::PerMm(alpha) => alpha,
        }
    }
}

/// What one pass does: the gain and the loss, as exponents.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Pass {
    /// `∫g ds` along the pass. Negative where the dopant absorbs.
    pub gain: f64,
    /// `∫α ds` of the host along the pass.
    pub loss: f64,
    /// Estimated absolute error of [`Self::gain`] from quadrature; zero where the
    /// integral is a closed form.
    pub error: f64,
}

/// The energies of one pass. `energy = before + gained − absorbed`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Booked {
    /// Energy leaving the medium.
    pub energy: f64,
    /// Energy the light took from the medium.
    pub gained: f64,
    /// Energy the medium took from the light.
    pub absorbed: f64,
}

impl Pass {
    /// Energy out over energy in. Gain and loss multiply.
    #[must_use]
    pub fn factor(&self) -> f64 {
        (self.gain - self.loss).exp()
    }

    /// Applies the pass to `energy` and splits the change into gain and loss.
    ///
    /// The light is amplified and absorbed all along the way, so the two shares
    /// are `∫g·E ds` and `∫α·E ds`. With the ratio of `g` to `α` constant along
    /// the pass these are `gain·S` and `loss·S`, where `S = E·(e^x − 1)/x` and
    /// `x = gain − loss`. That split is used for every pump shape. The sum is
    /// exact in any case; for a pump that varies along the ray only the division
    /// between the two entries is approximate.
    #[must_use]
    pub fn apply(&self, energy: f64) -> Booked {
        let x = self.gain - self.loss;
        let mean = if x == 0.0 { energy } else { energy * (x.exp_m1() / x) };
        let up = self.gain.max(0.0) + (-self.loss).max(0.0);
        let down = self.loss.max(0.0) + (-self.gain).max(0.0);
        Booked {
            energy: energy * x.exp(),
            gained: up * mean,
            absorbed: down * mean,
        }
    }
}

/// A pumped medium: a gain model and the host's passive loss.
///
/// Positions are local to the element. The pump's axis is local `z`, and the
/// origin is wherever the element is placed ([`PlacedGain`]).
#[derive(Debug, Clone, PartialEq)]
pub struct GainMedium {
    model: GainModel,
    host: HostLoss,
    saturation: Option<Saturation>,
}

impl GainMedium {
    /// A constant energy factor per pass (G1).
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] if `factor` is not positive and finite.
    pub fn per_pass(factor: f64) -> Result<Self> {
        positive(factor, "the gain factor per pass")?;
        Ok(Self::of(GainModel::PerPass { factor }))
    }

    /// A small-signal gain of `peak_per_mm` where the pump is one (G2).
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] if `peak_per_mm` is not finite.
    pub fn small_signal(peak_per_mm: f64, pump: Pump) -> Result<Self> {
        if !peak_per_mm.is_finite() {
            return Err(GainError::InvalidParameter(format!(
                "the small-signal gain must be finite, got {peak_per_mm} per mm"
            )));
        }
        Ok(Self::of(GainModel::SmallSignal { peak_per_mm, pump }))
    }

    /// Gain from cross sections and the ion densities where the pump is one (G3).
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] for a density that is negative or not
    /// finite, or a pump grid that asks for more ions in the upper manifold than
    /// there are, or for fewer than none.
    pub fn spectral(
        cross_sections: Arc<CrossSections>,
        upper_per_mm3: f64,
        lower_per_mm3: f64,
        pump: Pump,
    ) -> Result<Self> {
        for density in [upper_per_mm3, lower_per_mm3] {
            if !(density.is_finite() && density >= 0.0) {
                return Err(GainError::InvalidParameter(format!(
                    "an ion density must be finite and not negative, got {density} per mm³"
                )));
            }
        }
        if let Pump::Grid(grid) = &pump {
            let ions = upper_per_mm3 + lower_per_mm3;
            if let Some(bad) = grid
                .values()
                .iter()
                .find(|&&v| v < 0.0 || v * upper_per_mm3 > ions * (1.0 + 1e-12))
            {
                return Err(GainError::InvalidParameter(format!(
                    "a pump cell of {bad} puts {} of {ions} ions per mm³ into the upper manifold",
                    bad * upper_per_mm3
                )));
            }
        }
        Ok(Self::of(GainModel::Spectral {
            cross_sections,
            upper_per_mm3,
            lower_per_mm3,
            pump,
        }))
    }

    fn of(model: GainModel) -> Self {
        Self {
            model,
            host: HostLoss::default(),
            saturation: None,
        }
    }

    /// Lets strong light use up the gain (G4).
    ///
    /// Such a medium needs the fluence of the light and the order of the passes,
    /// so a trace of single rays refuses it. Use
    /// `taffeta_seq::amplify`, or an [`Amplifier`](crate::Amplifier)
    /// directly.
    ///
    /// # Errors
    /// [`GainError::Unsupported`] for a constant factor per pass, and
    /// [`GainError::InvalidParameter`] for a grid or a saturation fluence that is
    /// not positive, or a missing one that no cross section can stand in for.
    pub fn with_saturation(mut self, saturation: Saturation) -> Result<Self> {
        saturation.validate(&self.model)?;
        self.saturation = Some(saturation);
        Ok(self)
    }

    /// How the medium saturates; `None` for a small-signal medium.
    #[must_use]
    pub fn saturation(&self) -> Option<&Saturation> {
        self.saturation.as_ref()
    }

    /// An error if the medium saturates, for a trace that knows no fluence.
    ///
    /// # Errors
    /// [`GainError::Unsupported`].
    pub fn require_small_signal(&self, name: &str) -> Result<()> {
        if self.saturation.is_none() {
            return Ok(());
        }
        Err(GainError::Unsupported(format!(
            "'{name}' saturates, and a single ray does not know the fluence of the beam; send a pulse through \
             a sequential system with `amplify`"
        )))
    }

    /// The gain coefficient `g` at a point of the element, per mm, without the
    /// host's loss.
    ///
    /// # Errors
    /// [`GainError::Unsupported`] for a constant factor per pass, and
    /// [`GainError::InvalidParameter`] for a wavelength outside the
    /// cross-section table.
    pub fn gain_per_mm(&self, point: &Vec3, wavelength_nm: f64) -> Result<f64> {
        match &self.model {
            GainModel::PerPass { .. } => Err(GainError::Unsupported(
                "a constant factor per pass has no gain per mm".into(),
            )),
            GainModel::SmallSignal { peak_per_mm, pump } => Ok(peak_per_mm * pump.at(point)),
            GainModel::Spectral {
                cross_sections,
                upper_per_mm3,
                lower_per_mm3,
                pump,
            } => {
                let sigma = cross_sections.at(wavelength_nm)?;
                let upper = upper_per_mm3 * pump.at(point);
                Ok(sigma.emission_mm2 * upper - sigma.absorption_mm2 * (upper_per_mm3 + lower_per_mm3 - upper))
            }
        }
    }

    /// Sets the host's passive loss.
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] for a coefficient that is negative or not
    /// finite.
    pub fn with_host_loss(mut self, host: HostLoss) -> Result<Self> {
        if let HostLoss::PerMm(alpha) = host
            && !(alpha.is_finite() && alpha >= 0.0)
        {
            return Err(GainError::InvalidParameter(format!(
                "the host loss must be finite and not negative, got {alpha} per mm"
            )));
        }
        self.host = host;
        Ok(self)
    }

    /// The gain model.
    #[must_use]
    pub fn model(&self) -> &GainModel {
        &self.model
    }

    /// The host's passive loss.
    #[must_use]
    pub fn host_loss(&self) -> HostLoss {
        self.host
    }

    /// Whether the gain counts passes instead of millimetres.
    #[must_use]
    pub fn counts_passes(&self) -> bool {
        matches!(self.model, GainModel::PerPass { .. })
    }

    /// The pass from `from` to `to`, both in the element's local frame, in a host
    /// of extinction coefficient `k`. For a medium that saturates this is the
    /// pass of weak light through the fresh store.
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] for a wavelength, a point or a `k` that is
    /// not finite, and for a wavelength outside the cross-section table.
    pub fn pass(&self, from: &Vec3, to: &Vec3, wavelength_nm: f64, k: f64) -> Result<Pass> {
        positive(wavelength_nm, "the wavelength")?;
        let length = (to - from).norm();
        if !(length.is_finite() && k.is_finite()) {
            return Err(GainError::InvalidParameter(
                "a pass needs finite end points and a finite extinction coefficient".into(),
            ));
        }
        let loss = self.host.per_mm(k, wavelength_nm) * length;
        let (gain, error) = match &self.model {
            GainModel::PerPass { factor } => (factor.ln(), 0.0),
            GainModel::SmallSignal { peak_per_mm, pump } => {
                let chord = pump.along_chord(from, to);
                (peak_per_mm * chord.value, (peak_per_mm * chord.error).abs())
            }
            GainModel::Spectral {
                cross_sections,
                upper_per_mm3,
                lower_per_mm3,
                pump,
            } => {
                let sigma = cross_sections.at(wavelength_nm)?;
                let chord = pump.along_chord(from, to);
                // g = β·N₂·(σ_e + σ_a) − σ_a·(N₁ + N₂).
                let pumped = upper_per_mm3 * (sigma.emission_mm2 + sigma.absorption_mm2);
                let idle = sigma.absorption_mm2 * (upper_per_mm3 + lower_per_mm3);
                (pumped * chord.value - idle * length, pumped * chord.error)
            }
        };
        Ok(Pass { gain, loss, error })
    }
}

/// A pumped medium in its place.
#[derive(Debug, Clone)]
pub struct PlacedGain {
    /// Name of the element, for messages.
    pub name: String,
    /// The medium.
    pub medium: Arc<GainMedium>,
    /// The element's frame in global coordinates.
    pub frame: Frame,
}

impl PlacedGain {
    /// `medium` as the element `name`, with its local axes at `frame`.
    #[must_use]
    pub fn new(name: impl Into<String>, medium: Arc<GainMedium>, frame: Frame) -> Self {
        Self {
            name: name.into(),
            medium,
            frame,
        }
    }

    /// The pass between two global points.
    ///
    /// # Errors
    /// As [`GainMedium::pass`].
    pub fn pass(&self, from: &Vec3, to: &Vec3, wavelength_nm: f64, k: f64) -> Result<Pass> {
        self.medium.pass(
            &self.frame.to_local_point(*from),
            &self.frame.to_local_point(*to),
            wavelength_nm,
            k,
        )
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn the_ledger_of_a_pass_closes_and_splits_like_the_two_integrals() {
        // Independent of `apply`: step dE = (g − α)·E ds in small pieces.
        let pass = Pass {
            gain: 1.3,
            loss: 0.4,
            error: 0.0,
        };
        let steps = 200_000;
        let ds = 1.0 / f64::from(steps);
        let (mut e, mut up, mut down) = (2.0, 0.0, 0.0);
        for _ in 0..steps {
            let mid = e * (1.0 + 0.5 * ds * 0.9);
            up += 1.3 * mid * ds;
            down += 0.4 * mid * ds;
            e += 0.9 * mid * ds;
        }
        let booked = pass.apply(2.0);
        assert!((booked.energy - e).abs() < 1e-9);
        assert!((booked.gained - up).abs() < 1e-9);
        assert!((booked.absorbed - down).abs() < 1e-9);
        assert!((2.0 + booked.gained - booked.absorbed - booked.energy).abs() < 1e-14);
    }

    #[test]
    fn equal_gain_and_loss_exchange_energy_without_changing_it() {
        let booked = Pass {
            gain: 0.7,
            loss: 0.7,
            error: 0.0,
        }
        .apply(3.0);
        assert_eq!(booked.energy, 3.0);
        assert!((booked.gained - 2.1).abs() < 1e-15 && (booked.absorbed - 2.1).abs() < 1e-15);
    }

    #[test]
    fn the_host_loss_is_the_materials_k() {
        let medium = GainMedium::per_pass(2.0).unwrap();
        let pass = medium
            .pass(&Vec3::zeros(), &Vec3::new(0.0, 0.0, 10.0), 1000.0, 1e-6)
            .unwrap();
        // α = 4πk/λ = 4π·1e-6/1e-3 mm = 0.01257 per mm.
        assert!((pass.loss - 0.125_663_706_143_591_7).abs() < 1e-15);
        assert!((pass.factor() - 2.0 * (-0.125_663_706_143_591_7_f64).exp()).abs() < 1e-14);
        let lossless = medium.with_host_loss(HostLoss::None).unwrap();
        let pass = lossless
            .pass(&Vec3::zeros(), &Vec3::new(0.0, 0.0, 10.0), 1000.0, 1e-6)
            .unwrap();
        assert_eq!(pass.loss, 0.0);
    }

    #[test]
    fn bad_numbers_are_refused() {
        for factor in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(GainMedium::per_pass(factor).is_err(), "{factor}");
        }
        let medium = GainMedium::per_pass(2.0).unwrap();
        assert!(medium.clone().with_host_loss(HostLoss::PerMm(-0.1)).is_err());
        let z = Vec3::zeros();
        assert!(medium.pass(&z, &z, -1.0, 0.0).is_err());
        assert!(medium.pass(&z, &Vec3::new(f64::NAN, 0.0, 0.0), 1000.0, 0.0).is_err());
    }
}
