//! Cold-path instantiation of the `DIFFERENTIALS = true` waveguide trace loops.
//!
//! Kept in its own module so `trace.rs`'s codegen unit only monomorphizes the
//! default `DIFFERENTIALS = false` loops, preserving `main`'s exact inlining
//! and layout on the off-path.

use taffeta_core::Ray;
use taffeta_core::differential::RayDifferential;
use taffeta_core::polarization::{ComplexField, JonesVector};

use crate::error::Result;
use crate::eyebox::Eyebox;
use crate::guide::Sampling;
use crate::trace::{LoopScratch, PolarizedTraceResult, TraceResult, Tracer};

impl Tracer<'_> {
    #[cold]
    #[inline(never)]
    pub(crate) fn trace_one_with_diff_cold(
        &self,
        scratch: &mut LoopScratch,
        ray: &Ray,
        differential: &RayDifferential,
        seed: u64,
        sampling: Sampling<'_>,
        eyebox: Option<&Eyebox>,
    ) -> Result<TraceResult> {
        if self.acts_in_bulk() {
            return self.trace_one_with_gain_cold(scratch, ray, Some(differential), seed, sampling, eyebox);
        }
        match (self.config.roulette_cutoff(), self.has_weight_window()) {
            (true, false) => self.trace_one_loop::<true, false, true, false>(
                scratch,
                ray,
                Some(differential),
                seed,
                sampling,
                eyebox,
            ),
            (false, false) => self.trace_one_loop::<false, false, true, false>(
                scratch,
                ray,
                Some(differential),
                seed,
                sampling,
                eyebox,
            ),
            (true, true) => {
                self.trace_one_loop::<true, true, true, false>(scratch, ray, Some(differential), seed, sampling, eyebox)
            }
            (false, true) => self.trace_one_loop::<false, true, true, false>(
                scratch,
                ray,
                Some(differential),
                seed,
                sampling,
                eyebox,
            ),
        }
    }

    #[cold]
    #[inline(never)]
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn trace_polarized_with_diff_cold(
        &self,
        scratch: &mut LoopScratch,
        ray: &Ray,
        state: Option<JonesVector>,
        field: Option<ComplexField>,
        differential: &RayDifferential,
        seed: u64,
        sampling: Sampling<'_>,
        eyebox: Option<&Eyebox>,
    ) -> Result<PolarizedTraceResult> {
        if self.acts_in_bulk() {
            return self.trace_polarized_with_gain_cold(
                scratch,
                ray,
                state,
                field,
                Some(differential),
                seed,
                sampling,
                eyebox,
            );
        }
        match (self.config.roulette_cutoff(), self.has_weight_window()) {
            (true, false) => self.trace_polarized_loop::<true, false, true, false>(
                scratch,
                ray,
                state,
                field,
                Some(differential),
                seed,
                sampling,
                eyebox,
            ),
            (false, false) => self.trace_polarized_loop::<false, false, true, false>(
                scratch,
                ray,
                state,
                field,
                Some(differential),
                seed,
                sampling,
                eyebox,
            ),
            (true, true) => self.trace_polarized_loop::<true, true, true, false>(
                scratch,
                ray,
                state,
                field,
                Some(differential),
                seed,
                sampling,
                eyebox,
            ),
            (false, true) => self.trace_polarized_loop::<false, true, true, false>(
                scratch,
                ray,
                state,
                field,
                Some(differential),
                seed,
                sampling,
                eyebox,
            ),
        }
    }
}
