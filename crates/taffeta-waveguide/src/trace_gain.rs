//! Cold-path instantiation of the `GAIN = true` waveguide trace loops.
//!
//! Kept in its own module, as `trace_diff.rs` is for the differentials: the
//! passive loops are compiled with `GAIN = false` and hold no gain code at all.

use taffeta_core::Ray;
use taffeta_core::Vec3;
use taffeta_core::differential::RayDifferential;
use taffeta_core::polarization::{ComplexField, JonesVector};
use taffeta_gain::{GainError, HostLoss, Pass};

use crate::error::{Error, Result};
use crate::eyebox::Eyebox;
use crate::guide::Sampling;
use crate::trace::{LoopScratch, PolarizedTraceResult, TraceMode, TraceResult, Tracer};

/// Interactions one probe ray may spend.
const PROBE_INTERACTIONS: usize = 100_000;

impl Tracer<'_> {
    /// Looks for a runaway before a roulette batch of `count` rays, which would
    /// not notice one; see [`crate::gain`]. `ray(i)` is the i-th ray of the
    /// batch.
    ///
    /// A probe that meets its work limit gives no verdict.
    pub(crate) fn probe_gain(
        &self,
        count: usize,
        state: Option<&JonesVector>,
        ray: impl Fn(usize) -> Ray,
    ) -> Result<()> {
        if self.gain.is_none() || self.config.mode == TraceMode::Deterministic || count == 0 {
            return Ok(());
        }
        let mut config = self.config.clone();
        config.mode = TraceMode::Deterministic;
        config.max_paths = 0;
        config.max_interactions = config.max_interactions.min(PROBE_INTERACTIONS);
        let tracer = self.sibling(&config);
        let mut picks = vec![0, count / 2, count - 1];
        picks.dedup();
        for index in picks {
            let ray = ray(index);
            let probed = match state {
                Some(state) => tracer.trace_one_polarized(&ray, state, 0).map(|_| ()),
                None => tracer.trace_one(&ray, 0).map(|_| ()),
            };
            match probed {
                Err(Error::Gain(GainError::Unfinished(_))) | Ok(()) => {}
                Err(error @ Error::Gain(_)) => return Err(error),
                // Any other fault belongs to a branch the batch may never take;
                // the batch reports its own.
                Err(_) => {}
            }
        }
        Ok(())
    }

    /// Checks that the gain belongs to this scene.
    pub(crate) fn check_gain(&self) -> Result<()> {
        self.gain.map_or(Ok(()), |gain| gain.check(self.scene))
    }

    /// Whether light changes between two surfaces.
    #[inline]
    pub(crate) fn acts_in_bulk(&self) -> bool {
        self.gain.is_some() || self.config.bulk_absorption
    }

    /// What the medium does on the run that ends on surface `id`, and whether it
    /// can amplify. `k` is the imaginary part of its index. `None` where it does
    /// nothing.
    pub(crate) fn medium_pass(
        &self,
        id: usize,
        front_face: bool,
        (from, to): (&Vec3, &Vec3),
        wavelength_nm: f64,
        k: f64,
    ) -> Result<Option<(Pass, bool)>> {
        let k = if self.config.bulk_absorption {
            self.scene.surfaces()[id].bulk_extinction(front_face, wavelength_nm)
        } else {
            k
        };
        if let Some(gain) = self.gain
            && let Some(pass) = gain.pass(id, front_face, from, to, wavelength_nm, k)?
        {
            return Ok(Some((pass, true)));
        }
        if !self.config.bulk_absorption || k == 0.0 {
            return Ok(None);
        }
        let pass = Pass {
            loss: HostLoss::Material.per_mm(k, wavelength_nm) * (to - from).norm(),
            ..Pass::default()
        };
        Ok(Some((pass, k < 0.0)))
    }

    #[cold]
    #[inline(never)]
    pub(crate) fn trace_one_with_gain_cold(
        &self,
        scratch: &mut LoopScratch,
        ray: &Ray,
        diff: Option<&RayDifferential>,
        seed: u64,
        sampling: Sampling<'_>,
        eyebox: Option<&Eyebox>,
    ) -> Result<TraceResult> {
        self.check_gain()?;
        match (self.config.roulette_cutoff(), self.has_weight_window(), diff.is_some()) {
            (true, false, false) => {
                self.trace_one_loop::<true, false, false, true>(scratch, ray, diff, seed, sampling, eyebox)
            }
            (false, false, false) => {
                self.trace_one_loop::<false, false, false, true>(scratch, ray, diff, seed, sampling, eyebox)
            }
            (true, true, false) => {
                self.trace_one_loop::<true, true, false, true>(scratch, ray, diff, seed, sampling, eyebox)
            }
            (false, true, false) => {
                self.trace_one_loop::<false, true, false, true>(scratch, ray, diff, seed, sampling, eyebox)
            }
            (true, false, true) => {
                self.trace_one_loop::<true, false, true, true>(scratch, ray, diff, seed, sampling, eyebox)
            }
            (false, false, true) => {
                self.trace_one_loop::<false, false, true, true>(scratch, ray, diff, seed, sampling, eyebox)
            }
            (true, true, true) => {
                self.trace_one_loop::<true, true, true, true>(scratch, ray, diff, seed, sampling, eyebox)
            }
            (false, true, true) => {
                self.trace_one_loop::<false, true, true, true>(scratch, ray, diff, seed, sampling, eyebox)
            }
        }
    }

    #[cold]
    #[inline(never)]
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn trace_polarized_with_gain_cold(
        &self,
        scratch: &mut LoopScratch,
        ray: &Ray,
        state: Option<JonesVector>,
        field: Option<ComplexField>,
        diff: Option<&RayDifferential>,
        seed: u64,
        sampling: Sampling<'_>,
        eyebox: Option<&Eyebox>,
    ) -> Result<PolarizedTraceResult> {
        self.check_gain()?;
        macro_rules! run {
            ($cutoff:literal, $window:literal, $diff:literal) => {
                self.trace_polarized_loop::<$cutoff, $window, $diff, true>(
                    scratch, ray, state, field, diff, seed, sampling, eyebox,
                )
            };
        }
        match (self.config.roulette_cutoff(), self.has_weight_window(), diff.is_some()) {
            (true, false, false) => run!(true, false, false),
            (false, false, false) => run!(false, false, false),
            (true, true, false) => run!(true, true, false),
            (false, true, false) => run!(false, true, false),
            (true, false, true) => run!(true, false, true),
            (false, false, true) => run!(false, false, true),
            (true, true, true) => run!(true, true, true),
            (false, true, true) => run!(false, true, true),
        }
    }
}
