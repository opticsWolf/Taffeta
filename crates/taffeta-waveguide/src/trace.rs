// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-geometric/src/nseq.rs (MIT OR Apache-2.0)
// for the roulette branch selection, and from OpticsLab @ c17e08a,
// crates/optics-nonseq/src/trace.rs (MIT OR Apache-2.0) for the ledger.
//! The branching tracer: a work stack of weighted rays.
//!
//! One input ray becomes a tree. Every interaction returns *all* of its
//! weighted branches (Taffeta's [`Interaction`](taffeta_core::Interaction)
//! contract), and the tracer pushes each of them back onto a stack with its
//! weight already folded into the ray's energy. Nothing is thrown away and
//! nothing is guessed, so a trace is an exact statement about the geometry —
//! which is what makes the energy ledger close in [`TraceMode::Deterministic`]
//! mode:
//!
//! ```text
//! delivered + absorbed + cutoff + escaped = input
//! ```
//!
//! `delivered` is energy removed at a [`SurfaceRole::Detector`] surface,
//! `absorbed` is energy removed anywhere else (an absorbing interaction, a
//! coating's `R + T < 1`, an interaction that produced no branch at all),
//! `cutoff` is energy dropped because a branch fell below
//! [`TraceConfig::energy_cutoff`] or the depth limit, and `escaped` is energy
//! that left the scene. Because each split deposits `parent − Σ children` in
//! the absorbed bucket, the four numbers add up to the input whatever the
//! interactions do, up to `f64` rounding of the summation.
//!
//! # Two modes
//!
//! [`TraceMode::Deterministic`] follows every branch: the result is exact and
//! the cost is exponential in the branching depth.
//!
//! [`TraceMode::RussianRoulette`] follows one branch per interaction: the
//! branches are drawn with probability proportional to their weight and the
//! chosen one carries the *whole* non-absorbed energy, exactly the scheme of
//! the collected `nseq.rs`. Its expectation is the deterministic result and
//! its variance falls as `1/√n`; the absorbed share of each split is deposited
//! deterministically, so the ledger still closes for every individual trace.
//! Each ray draws from its own xoshiro256\*\* stream seeded from
//! [`TraceConfig::seed`] and the ray index, so a batch is reproducible
//! whatever the thread count.
//!
//! # Parallelism
//!
//! [`Tracer::trace`] maps over the input rays with rayon and collects in input
//! order, so results are in a fixed order and — with per-ray streams — bitwise
//! identical from run to run.

use rayon::prelude::*;

use taffeta_core::interaction::BranchKind;
use taffeta_core::{Outgoing, Ray, Vec3};

use crate::error::Result;
use crate::path::{PathRecord, PathStep};
use crate::rng::Rng;
use crate::scene::{Scene, SurfaceRole};

/// How much branching the tracer performs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum TraceMode {
    /// Follow every branch: exact, and exponential in the branching depth.
    #[default]
    Deterministic,
    /// Draw one branch per interaction with probability proportional to its
    /// weight, and carry the whole non-absorbed energy down it. Unbiased.
    RussianRoulette,
}

/// Limits and mode of a trace.
#[derive(Debug, Clone, PartialEq)]
pub struct TraceConfig {
    /// Branching mode.
    pub mode: TraceMode,
    /// A branch carrying less than this absolute energy is dropped.
    pub energy_cutoff: f64,
    /// Maximum number of interactions along one branch.
    pub max_depth: u32,
    /// Distance in mm the next surface must lie beyond, to avoid re-hitting
    /// the surface a ray just left.
    pub t_min: f64,
    /// Base seed of the per-ray random streams.
    pub seed: u64,
    /// Interactions recorded in [`TraceResult::paths`]; 0 records nothing.
    pub max_paths: usize,
    /// Safety cap on the interactions of one trace; the branches left when it
    /// is reached count as cutoff.
    pub max_interactions: usize,
}

impl Default for TraceConfig {
    fn default() -> Self {
        Self {
            mode: TraceMode::Deterministic,
            energy_cutoff: 1e-12,
            max_depth: 64,
            t_min: 1e-9,
            seed: 0x5EED_0001,
            max_paths: 0,
            max_interactions: 1_000_000,
        }
    }
}

impl TraceConfig {
    /// A deterministic configuration with the default limits.
    #[must_use]
    pub fn deterministic() -> Self {
        Self::default()
    }

    /// A roulette configuration with the given base seed.
    #[must_use]
    pub fn roulette(seed: u64) -> Self {
        Self { mode: TraceMode::RussianRoulette, seed, ..Self::default() }
    }

    /// Records up to `count` paths per trace.
    #[must_use]
    pub fn recording(mut self, count: usize) -> Self {
        self.max_paths = count;
        self
    }

    /// Sets the depth limit.
    #[must_use]
    pub fn with_max_depth(mut self, depth: u32) -> Self {
        self.max_depth = depth;
        self
    }
}

/// Energy that reached a detector surface.
#[derive(Debug, Clone, PartialEq)]
pub struct DetectorHit {
    /// Surface index in the scene.
    pub surface: usize,
    /// Global hit point in mm.
    pub point: Vec3,
    /// Energy removed at the detector.
    pub energy: f64,
    /// Total-internal-reflection steps before it arrived.
    pub tir_count: u32,
    /// Number of interactions before it arrived.
    pub depth: u32,
}

/// What one input ray became.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TraceResult {
    /// Energy of the input ray.
    pub input: f64,
    /// Energy removed at a detector surface.
    pub delivered: f64,
    /// Energy removed at a non-detector surface.
    pub absorbed: f64,
    /// Energy dropped below the cutoff, past the depth limit or past the
    /// interaction cap.
    pub cutoff: f64,
    /// Energy that left the scene.
    pub escaped: f64,
    /// Every detector hit, in the order the tracer resolved them.
    pub detector_hits: Vec<DetectorHit>,
    /// The paths that led to the first [`TraceConfig::max_paths`] detector
    /// hits, up to the terminal absorption.
    pub paths: Vec<PathRecord>,
    /// Total-internal-reflection branches the trace followed.
    pub tir_count: u32,
    /// Interactions the trace performed.
    pub interactions: u32,
    /// Deepest interaction of the trace.
    pub max_depth: u32,
}

impl TraceResult {
    /// `delivered + absorbed + cutoff + escaped`.
    #[must_use]
    pub fn accounted(&self) -> f64 {
        self.delivered + self.absorbed + self.cutoff + self.escaped
    }

    /// Energy unaccounted for, `input − accounted`; zero in exact arithmetic.
    #[must_use]
    pub fn imbalance(&self) -> f64 {
        self.input - self.accounted()
    }

    /// Whether the ledger closes within `tolerance` absolute energy.
    #[must_use]
    pub fn closes(&self, tolerance: f64) -> bool {
        self.imbalance().abs() <= tolerance
    }
}

/// One ray waiting to be traced.
#[derive(Debug, Clone)]
struct Pending {
    /// The ray, energy included.
    ray: Ray,
    /// Interactions behind it.
    depth: u32,
    /// TIR steps behind it.
    tir: u32,
    /// The path, empty unless recording.
    path: Vec<PathStep>,
}

/// A tracer over one scene with one configuration.
#[derive(Debug)]
pub struct Tracer<'a> {
    /// Scene being traced.
    scene: &'a Scene,
    /// Limits and mode.
    config: &'a TraceConfig,
}

impl<'a> Tracer<'a> {
    /// A tracer of `scene` under `config`.
    #[must_use]
    pub fn new(scene: &'a Scene, config: &'a TraceConfig) -> Self {
        Self { scene, config }
    }

    /// Traces one ray from an explicit stream seed.
    ///
    /// # Errors
    /// Propagates surface intersection, interaction and ray construction
    /// errors from `taffeta-core`.
    pub fn trace_one(&self, ray: &Ray, seed: u64) -> Result<TraceResult> {
        let cfg = self.config;
        let record = cfg.max_paths > 0;
        let mut rng = Rng::new(seed);
        let mut scratch: Vec<usize> = Vec::with_capacity(self.scene.len());
        let mut branches: Vec<Outgoing> = Vec::with_capacity(4);
        let mut stack: Vec<Pending> = vec![Pending { ray: *ray, depth: 0, tir: 0, path: Vec::new() }];
        let mut out = TraceResult { input: ray.energy, ..TraceResult::default() };

        while let Some(item) = stack.pop() {
            let energy = item.ray.energy;
            if energy < cfg.energy_cutoff {
                out.cutoff += energy;
                continue;
            }
            #[allow(clippy::cast_possible_truncation)]
            let capped = out.interactions as usize >= cfg.max_interactions;
            if item.depth > cfg.max_depth || capped {
                out.cutoff += energy;
                continue;
            }
            let Some((id, hit)) = self.scene.nearest(&item.ray, cfg.t_min, &mut scratch)? else {
                out.escaped += energy;
                continue;
            };
            let scene_surface = &self.scene.surfaces()[id];
            let (n1, n2) = scene_surface.media(hit.global.front_face, item.ray.wavelength_nm);
            branches.clear();
            scene_surface.surface.interact(&hit, n1, n2, &mut branches)?;
            out.interactions += 1;
            out.max_depth = out.max_depth.max(item.depth + 1);

            // Whatever the branches do not carry was removed at this surface:
            // a coating's absorption, an absorbing interaction, a blocked ray.
            let carried: f64 = branches.iter().map(|b| b.ray.energy).sum();
            let removed = (energy - carried).max(0.0);
            if removed > 0.0 {
                match scene_surface.role {
                    SurfaceRole::Detector => {
                        out.delivered += removed;
                        out.detector_hits.push(DetectorHit {
                            surface: id,
                            point: hit.global.point,
                            energy: removed,
                            tir_count: item.tir,
                            depth: item.depth,
                        });
                        if record && out.paths.len() < cfg.max_paths {
                            out.paths.push(PathRecord { steps: item.path.clone() });
                        }
                    }
                    SurfaceRole::Optical => out.absorbed += removed,
                }
            }

            if branches.is_empty() {
                continue;
            }
            let chosen = match cfg.mode {
                TraceMode::Deterministic => None,
                TraceMode::RussianRoulette => {
                    // Probability proportional to weight, full energy carried
                    // down the chosen branch, so E[carried along i] = wᵢ.
                    Some(roulette_pick(&branches, rng.next_f64(), carried))
                }
            };
            // `energy − removed` rather than `carried`, so an interaction whose
            // weights overshoot 1.0 cannot invent energy along the roulette path.
            let full = energy - removed;
            for (i, branch) in branches.drain(..).enumerate() {
                if chosen.is_some_and(|pick| pick != i) {
                    continue;
                }
                let mut child = branch.ray;
                if chosen.is_some() {
                    child.energy = full;
                }
                let is_tir = branch.kind == BranchKind::TotalInternalReflection;
                if is_tir {
                    out.tir_count += 1;
                }
                let mut path = Vec::new();
                if record {
                    path.clone_from(&item.path);
                    path.push(PathStep {
                        surface: id,
                        kind: branch.kind,
                        energy: child.energy,
                        point: hit.global.point,
                    });
                }
                stack.push(Pending {
                    ray: child,
                    depth: item.depth + 1,
                    tir: item.tir + u32::from(is_tir),
                    path,
                });
            }
        }

        Ok(out)
    }

    /// Traces a batch of rays, in input order.
    ///
    /// # Errors
    /// Fails with the first ray's error; see [`Tracer::trace_one`].
    pub fn trace(&self, rays: &[Ray]) -> Result<Vec<TraceResult>> {
        rays.par_iter()
            .enumerate()
            .map(|(index, ray)| {
                #[allow(clippy::cast_possible_truncation)]
                let index = index as u64;
                self.trace_one(ray, Rng::stream_seed(self.config.seed, index))
            })
            .collect()
    }
}

/// Index of the branch a weight-proportional draw at `u` on `[0, total)` picks.
fn roulette_pick(branches: &[Outgoing], u: f64, total: f64) -> usize {
    let target = u * total;
    let mut acc = 0.0;
    for (i, branch) in branches.iter().enumerate() {
        acc += branch.ray.energy;
        if target < acc {
            return i;
        }
    }
    // Only reachable through rounding at the far end of the last branch.
    branches.len().saturating_sub(1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    use taffeta_core::geometry::Conic;
    use taffeta_core::interaction::{Absorbing, Interaction, Reflective, Refractive};
    use taffeta_core::material::Constant;
    use taffeta_core::{Aperture, Frame, Material, Surface, Vec3};

    use crate::scene::SceneSurface;

    fn air() -> Arc<dyn Material> {
        Arc::new(Constant::real("air", 1.0))
    }

    fn glass(n: f64) -> Arc<dyn Material> {
        Arc::new(Constant::real("glass", n))
    }

    fn plane(z: f64, interaction: Arc<dyn Interaction>) -> Result<Surface> {
        Ok(Surface::new(Arc::new(Conic::plane()), interaction)
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z))?))
    }

    #[test]
    fn an_undefined_index_is_an_error_not_nan_geometry() -> Result<()> {
        /// A material with no index at any wavelength.
        #[derive(Debug)]
        struct Undefined;

        impl Material for Undefined {
            fn nk(&self, _wavelength_nm: f64) -> taffeta_core::fresnel::Index {
                taffeta_core::nalgebra::Complex::new(f64::NAN, 0.0)
            }

            fn name(&self) -> &str {
                "undefined"
            }
        }

        let mut scene = Scene::new();
        let face = plane(1.0, Arc::new(Refractive::default()))?;
        scene.push(SceneSurface::new(face, Arc::new(Undefined), air()));
        let ray = Ray::new(Vec3::zeros(), Vec3::z(), 550.0, 1.0)?;
        let cfg = TraceConfig::default();
        let error = Tracer::new(&scene, &cfg).trace_one(&ray, 1).err();
        assert!(
            matches!(error, Some(crate::Error::Core(taffeta_core::Error::InvalidParameter(_)))),
            "{error:?}"
        );
        Ok(())
    }

    #[test]
    fn one_mirror_keeps_the_energy() -> Result<()> {
        let mut scene = Scene::new();
        scene.push(SceneSurface::new(plane(5.0, Arc::new(Reflective::default()))?, air(), air()));
        let ray = Ray::new(Vec3::zeros(), Vec3::z(), 550.0, 0.7)?;
        let cfg = TraceConfig::default();
        let traced = Tracer::new(&scene, &cfg).trace_one(&ray, 1)?;
        assert!((traced.escaped - 0.7).abs() < 1e-15);
        assert!(traced.closes(1e-15));
        assert_eq!(traced.interactions, 1);
        Ok(())
    }

    #[test]
    fn detector_absorbs_and_counts_as_delivered() -> Result<()> {
        let mut scene = Scene::new();
        scene.push(SceneSurface::new(plane(3.0, Arc::new(Reflective::default()))?, air(), air()));
        scene.push(SceneSurface::new(plane(1.0, Arc::new(Absorbing))?, air(), air()).detector());
        let ray = Ray::new(Vec3::zeros(), Vec3::z(), 550.0, 0.4)?;
        let cfg = TraceConfig::default();
        let traced = Tracer::new(&scene, &cfg).trace_one(&ray, 1)?;
        assert!((traced.delivered - 0.4).abs() < 1e-15);
        assert_eq!(traced.detector_hits.len(), 1);
        assert_eq!(traced.detector_hits[0].surface, 1);
        assert!(traced.closes(1e-15));
        Ok(())
    }

    #[test]
    fn depth_limit_closes_the_ledger() -> Result<()> {
        // Two parallel mirrors facing each other: the ray bounces for ever.
        let mut scene = Scene::new();
        scene.push(SceneSurface::new(plane(0.0, Arc::new(Reflective::default()))?, air(), air()));
        scene.push(SceneSurface::new(plane(1.0, Arc::new(Reflective::default()))?, air(), air()));
        let ray = Ray::new(Vec3::new(0.0, 0.0, 0.5), Vec3::z(), 550.0, 1.0)?;
        let cfg = TraceConfig::default().with_max_depth(6);
        let traced = Tracer::new(&scene, &cfg).trace_one(&ray, 1)?;
        assert!(traced.closes(1e-12), "ledger: {traced:?}");
        assert!(traced.cutoff > 0.99);
        assert!(traced.escaped.abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn a_fresnel_split_ledger_closes() -> Result<()> {
        let mut scene = Scene::new();
        let mut surface = plane(1.0, Arc::new(Refractive { branching: true }))?;
        surface.coating = Some(Arc::new(taffeta_core::coating::FresnelCoating));
        scene.push(SceneSurface::new(surface, air(), glass(1.5)));
        scene.push(SceneSurface::new(plane(4.0, Arc::new(Absorbing))?, air(), air()).detector());
        let ray = Ray::new(Vec3::zeros(), Vec3::z(), 550.0, 1.0)?;
        let cfg = TraceConfig::deterministic();
        let traced = Tracer::new(&scene, &cfg).trace_one(&ray, 1)?;
        // 4 % reflected back out of the scene, 96 % delivered.
        assert!((traced.delivered - 0.96).abs() < 1e-12);
        assert!((traced.escaped - 0.04).abs() < 1e-12);
        assert!(traced.closes(1e-12));
        assert_eq!(traced.detector_hits.len(), 1);
        Ok(())
    }

    #[test]
    fn paths_record_the_interactions() -> Result<()> {
        let mut scene = Scene::new();
        let mut surface = plane(1.0, Arc::new(Refractive { branching: true }))?;
        surface.coating = Some(Arc::new(taffeta_core::coating::FresnelCoating));
        scene.push(SceneSurface::new(surface, air(), glass(1.5)));
        scene.push(SceneSurface::new(plane(4.0, Arc::new(Absorbing))?, air(), air()).detector());
        let ray = Ray::new(Vec3::zeros(), Vec3::z(), 550.0, 1.0)?;
        let cfg = TraceConfig::deterministic().recording(4);
        let traced = Tracer::new(&scene, &cfg).trace_one(&ray, 1)?;
        let path = traced.paths.first().ok_or(crate::error::Error::InvalidParameter("no path".into()))?;
        assert_eq!(path.len(), 1);
        assert_eq!(path.surface_ids().next(), Some(0));
        assert_eq!(path.orders(), Vec::<i32>::new());
        Ok(())
    }

    #[test]
    fn roulette_is_reproducible_per_seed_and_closes() -> Result<()> {
        let mut scene = Scene::new();
        scene.push(SceneSurface::new(plane(2.0, Arc::new(Absorbing))?, air(), air()).detector());
        let mut splitter = plane(0.0, Arc::new(Refractive { branching: true }))?;
        splitter.coating = Some(Arc::new(taffeta_core::coating::IdealCoating::splitter(0.3)));
        let mut splitter = splitter;
        splitter.aperture = Some(Aperture::circular(20.0));
        scene.push(SceneSurface::new(splitter, air(), glass(1.5)));
        let rays = (0..16)
            .map(|i| Ray::new(Vec3::new(f64::from(i) * 0.1, 0.0, -1.0), Vec3::z(), 550.0, 1.0))
            .collect::<core::result::Result<Vec<_>, _>>()?;
        let cfg = TraceConfig::roulette(7);
        let tracer = Tracer::new(&scene, &cfg);
        let first = tracer.trace(&rays)?;
        let second = tracer.trace(&rays)?;
        assert_eq!(first, second);
        for result in &first {
            assert!(result.closes(1e-12), "ledger: {result:?}");
        }
        Ok(())
    }

    #[test]
    fn roulette_mean_matches_the_deterministic_split() -> Result<()> {
        // 30 % reflected, 70 % transmitted, both leaving the scene: the
        // reflected share escapes upward, the transmitted one hits a detector.
        let mut scene = Scene::new();
        let mut splitter = plane(0.0, Arc::new(Refractive { branching: true }))?;
        splitter.coating = Some(Arc::new(taffeta_core::coating::IdealCoating::splitter(0.3)));
        splitter.aperture = Some(Aperture::circular(20.0));
        scene.push(SceneSurface::new(splitter, air(), air()));
        scene.push(SceneSurface::new(plane(2.0, Arc::new(Absorbing))?, air(), air()).detector());
        let ray = Ray::new(Vec3::new(0.0, 0.0, -1.0), Vec3::z(), 550.0, 1.0)?;

        let deterministic = Tracer::new(&scene, &TraceConfig::deterministic()).trace_one(&ray, 0)?;
        assert!((deterministic.delivered - 0.7).abs() < 1e-12);

        let trials = 40_000;
        let cfg = TraceConfig::roulette(11);
        let tracer = Tracer::new(&scene, &cfg);
        let rays = vec![ray; trials];
        let results = tracer.trace(&rays)?;
        let n = results.len() as f64;
        let mean = results.iter().map(|r| r.delivered).sum::<f64>() / n;
        let var = results.iter().map(|r| (r.delivered - mean).powi(2)).sum::<f64>() / (n - 1.0);
        let se = (var / n).sqrt();
        assert!((mean - deterministic.delivered).abs() <= 3.0 * se, "mean {mean}, se {se}");
        Ok(())
    }
}
