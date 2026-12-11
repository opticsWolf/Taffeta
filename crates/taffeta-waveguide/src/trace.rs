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
//! delivered + absorbed + cutoff + escaped + edge = input
//! ```
//!
//! `delivered` is energy removed at a [`SurfaceRole::Detector`] surface,
//! `absorbed` is energy removed at any other optical surface (an absorbing
//! interaction, a coating's `R + T < 1`, an interaction that produced no
//! branch at all),
//! `edge` is energy removed at a [`SurfaceRole::Edge`] side wall — light the
//! slab lost through its own rim, reported on its own so an absorbing wall
//! does not look like a coating loss — `cutoff` is energy dropped because a
//! branch fell below [`TraceConfig::energy_cutoff`] or the depth limit, and
//! `escaped` is energy that left the scene. Because each split deposits
//! `parent − Σ children` in the bucket of the surface it happened on, the five
//! numbers add up to the input whatever the interactions do, up to `f64`
//! rounding of the summation.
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
//! Declaring the eyebox — [`TraceConfig::with_eyebox`] — makes that draw
//! importance-sampled, and nothing about it is a guess. Before it draws, the
//! tracer looks one surface ahead for each branch, which is the query the branch
//! would have needed anyway, and settles the branches whose fate it already
//! knows: one that ends on the eyebox is **followed exactly**, because a terminal
//! delivery has no variance to sample and costs a branch rather than a tree; one
//! that is absorbed at a side wall, or that leaves the scene, is **booked** in the
//! bucket the deterministic trace would have used. Only the branches that are
//! still undetermined are drawn for, carrying what the drawn set was collectively
//! worth. The estimate stays unbiased, the ledger keeps closing per trace, and the
//! eyebox map of the plate fixture comes out exact rather than sampled
//! (`tests/roulette.rs`, report §10.3). Where a branch really is undetermined the
//! draw is a draw: on a 30-bounce plate whose out-coupler also sends a weak order
//! back into the plate, the look-ahead settles the deliveries and the tree stays
//! 14× the draw's cost (`tests/roulette_deep.rs`, report §11).
//!
//! A settled branch is terminal — a delivery, an absorbing wall, or nothing in
//! front of it — so what a roulette trace *follows* is bounded by the branch count
//! of the hits it draws for, never by the deterministic tree's size.
//!
//! # Polarized mode
//!
//! [`Tracer::trace`] follows power weights, which is all a scalar ledger needs.
//! [`Tracer::trace_one_polarized`] follows the **field**: every branch carries a
//! complex 3-vector, its operator comes from
//! [`branch_amplitudes`] — the
//! coating's `r_s, r_p` and `t_s, t_p`, or the bare interface's — and its
//! **energy is `|E|²`** rather than the interaction's scalar weight. The ledger is
//! the same five buckets computed the same way, so
//! `delivered + absorbed + edge + cutoff + escaped = input` still holds; what
//! changes is that the two polarizations of one geometry no longer share a
//! number, and [`PathStep::field`](crate::path::PathStep::field) and
//! [`DetectorHit::stokes`] record which light went where.
//!
//! The input is a [`JonesVector`] written in the `(ŝ, p̂_in)` pair of the first
//! surface the ray meets, or a world-frame field through
//! [`Tracer::trace_one_polarized_field`]; an **unpolarized** beam is the
//! incoherent sum of [`JonesVector::orthogonal_pair`], which
//! [`Tracer::trace_polarized_unpolarized`] runs for you. Both modes work in
//! [`TraceMode::Deterministic`] and [`TraceMode::RussianRoulette`], whose draw is
//! proportional to the branch's field power and whose chosen branch is
//! renormalized to the whole non-absorbed energy, keeping its state. With an eyebox
//! declared the polarized draw runs the scalar draw's look-ahead: a delivery is
//! followed with its own field and never renormalized, a dead branch is booked, and
//! only the rest is drawn — unbiased in the Stokes parameters, and bit for bit the
//! plain draw when no eyebox is set (`tests/roulette_deep.rs`).
//!
//! An *uncoated* refracting surface is the bare Fresnel interface in both modes:
//! the scalar weight is the unpolarized Fresnel split and the polarized field
//! carries the Fresnel amplitudes, so the two agree there. The plate faces
//! branch, so the reflected share is traced as light, not booked as absorbed.
//!
//! # The readout pair is carried along the beam
//!
//! Reading an accumulated matrix back as a 2×2 needs a pair at each end, and
//! taking each end's own surface pair is wrong across a fold: the convention
//! carries `p̂` unflipped through a reflection while the next hit *names* it as
//! `ŝ × k̂`, so an even number of reflections reverses the name and the readout
//! picks that up as a π of basis — not of light — in the retardance
//! (`step-4b-part2-report.md` §4/§7). The tracer therefore carries one pair along
//! each branch, [`BeamFrame`], starting as the first hit's own `(ŝ, p̂_in)` and
//! transported through every hit by the change of basis the hit implies. A slab's
//! zig-zag then reads out like the straight path its bounces unfold to: `N`
//! total internal reflections report `N` times the per-bounce s−p phase, and
//! nothing else.
//!
//! # Parallelism
//!
//! [`Tracer::trace`] maps over the input rays with rayon and collects in input
//! order, so results are in a fixed order and — with per-ray streams — bitwise
//! identical from run to run.

use std::cell::RefCell;

use rayon::prelude::*;

use taffeta_core::fresnel::Index;
use taffeta_core::interaction::{Branch, BranchKind, Context, InteractionKind};
use taffeta_core::nalgebra::Matrix3;
use taffeta_core::polarization::{
    BeamFrame, ComplexField, JonesMatrix, JonesVector, Stokes, branch_amplitudes,
};
use taffeta_core::{Frame, Outgoing, Ray, Vec3};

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
    /// The detector surface an eyebox sits on, for
    /// [`TraceMode::RussianRoulette`].
    ///
    /// A branch whose next surface is this one hands its energy straight to the
    /// eyebox, so the tracer follows it exactly rather than drawing for it: a
    /// terminal delivery has no variance to sample, and following it costs one
    /// branch, not a tree. `None` leaves the draw purely weight-proportional.
    pub eyebox: Option<usize>,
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
            eyebox: None,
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

    /// Sets the absolute energy below which a branch is dropped (and booked as
    /// cutoff). The default, `1e-12`, follows a 4 % Fresnel reflection for
    /// about eight bounces; design studies rarely need more than `1e-4`.
    #[must_use]
    pub fn with_energy_cutoff(mut self, cutoff: f64) -> Self {
        self.energy_cutoff = cutoff;
        self
    }

    /// Declares the detector surface an eyebox sits on, so a roulette trace can
    /// follow the branches that reach it instead of drawing for them; see
    /// [`TraceConfig::eyebox`].
    #[must_use]
    pub fn with_eyebox(mut self, detector: usize) -> Self {
        self.eyebox = Some(detector);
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
    /// The field that was removed here, in world coordinates, when the trace was
    /// polarized; `None` in a scalar trace.
    pub field: Option<ComplexField>,
    /// The Stokes parameters of that field in the hit's `(ŝ, p̂)` pair, when the
    /// trace was polarized.
    pub stokes: Option<Stokes>,
}

/// What one input ray became.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TraceResult {
    /// Energy of the input ray.
    pub input: f64,
    /// Energy removed at a detector surface.
    pub delivered: f64,
    /// Energy removed at an optical surface that is not a detector or a side
    /// wall.
    pub absorbed: f64,
    /// Energy removed at a side wall of the plate, i.e. light the slab lost
    /// through its edge. Kept apart from [`TraceResult::absorbed`] so an
    /// absorbing rim does not read as a coating loss.
    pub edge: f64,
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
    /// `delivered + absorbed + edge + cutoff + escaped`.
    #[must_use]
    pub fn accounted(&self) -> f64 {
        self.delivered + self.absorbed + self.edge + self.cutoff + self.escaped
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

/// Where one step of a recorded path sits in [`LoopScratch::paths`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct PathLink(usize);

impl PathLink {
    /// No step at all: the launch state.
    const NONE: Self = Self(usize::MAX);
}

/// One recorded step, and the step before it.
///
/// A recorded branch is a chain of steps, and every child extends its parent's
/// chain by one. Keeping the steps in one array and linking each to its parent
/// means a branching trace records its paths without a heap vector per child.
#[derive(Debug, Clone)]
struct PathNode {
    /// The interaction itself.
    step: PathStep,
    /// The step before it, or [`PathLink::NONE`] at the launch.
    parent: PathLink,
}

/// The buffers one trace reuses across the rays it traces.
///
/// Every ray of a batch runs the same loop, so the pending stack, the branch
/// lists and the recorded paths are grown once and cleared between rays: a
/// trace allocates for the tree it explores, not once per ray it starts.
#[derive(Debug, Default)]
struct LoopScratch {
    /// Candidate list of the surface search.
    candidates: Vec<usize>,
    /// Branches of one interaction.
    branches: Vec<Branch>,
    /// Outgoing rays of one interaction, as `Surface::interact` builds them.
    outgoing: Vec<Outgoing>,
    /// Children of one interaction, with their fields (roulette mode only).
    children: Vec<ChildState>,
    /// What a roulette hit is worth doing with each of its branches.
    plans: Vec<Worth>,
    /// The scalar pending stack.
    pending: Vec<Pending>,
    /// The polarized pending stack.
    polarized: Vec<PolarizedPending>,
    /// Path nodes, linked into the recorded chains.
    paths: Vec<PathNode>,
    /// Operators of the polarized trace, linked into per-state chains.
    prt_nodes: Vec<PrtNode>,
    /// The links of one chain, while it is being multiplied out.
    prt_walk: Vec<usize>,
}

impl LoopScratch {
    /// Empty buffers.
    fn new() -> Self {
        Self::default()
    }
}

thread_local! {
    /// The buffers of the calling thread, grown once and reused by every trace
    /// it runs.
    ///
    /// A batch hands each ray a slice of one thread's work, so the buffers of a
    /// thread outlive its rays; keeping them here rather than in the loop is
    /// what makes a trace allocate for the tree it explores instead of for
    /// every ray it starts. Re-entry would borrow twice, which no tracer path
    /// does: a trace never calls another trace.
    static SCRATCH: RefCell<LoopScratch> = RefCell::new(LoopScratch::new());
}

/// Runs `body` with the calling thread's buffers.
fn with_scratch<T>(body: impl FnOnce(&mut LoopScratch) -> T) -> T {
    SCRATCH.with(|cell| body(&mut cell.borrow_mut()))
}

/// The steps of the chain ending at `link`, first step first.
fn recorded(paths: &[PathNode], link: PathLink) -> PathRecord {
    let mut steps = Vec::new();
    let mut cursor = link;
    while let Some(node) = paths.get(cursor.0) {
        steps.push(node.step.clone());
        cursor = node.parent;
    }
    steps.reverse();
    PathRecord { steps }
}

/// Records `step` behind `parent` and returns the new link.
fn push_path(paths: &mut Vec<PathNode>, parent: PathLink, step: PathStep) -> PathLink {
    paths.push(PathNode { step, parent });
    PathLink(paths.len() - 1)
}

/// Where one branch operator of a polarized trace sits in
/// [`LoopScratch::prt_nodes`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct PrtLink(usize);

impl PrtLink {
    /// No operator behind it: the launch, whose operator is the identity.
    const NONE: Self = Self(usize::MAX);
}

/// One branch's operator, and the operator before it.
///
/// The accumulated operator of a state is `P_n···P_1` — one matrix product per
/// branch on the chain. Carrying the chain instead of the product means the
/// product happens once, for the one state the result reports, and in the same
/// order it did when it was accumulated hit by hit: the same bits, not the same
/// arithmetic done twice.
#[derive(Debug, Clone)]
struct PrtNode {
    /// The operator this branch applied.
    matrix: Matrix3<Index>,
    /// The operator before it, or [`PrtLink::NONE`] at the launch.
    parent: PrtLink,
}

/// Records `matrix` behind `parent` and returns the new link.
fn push_prt(nodes: &mut Vec<PrtNode>, parent: PrtLink, matrix: Matrix3<Index>) -> PrtLink {
    nodes.push(PrtNode { matrix, parent });
    PrtLink(nodes.len() - 1)
}

/// `P_n···P_1` of the chain ending at `link`, walking it once.
fn recorded_prt(nodes: &[PrtNode], link: PrtLink, walk: &mut Vec<usize>) -> Matrix3<Index> {
    walk.clear();
    let mut cursor = link;
    while let Some(node) = nodes.get(cursor.0) {
        walk.push(cursor.0);
        cursor = node.parent;
    }
    let mut acc = Matrix3::<Index>::identity();
    for &index in walk.iter().rev() {
        acc = nodes[index].matrix * acc;
    }
    acc
}

/// Whether both indices are finite, as
/// [`Surface::interact`](taffeta_core::Surface::interact) asks before it
/// interacts.
///
/// [`Surface::interact`](taffeta_core::Surface::interact) is not used by the hot
/// loop (it allocates a branch list per call), so its guard is asked here, with
/// its own message.
fn check_indices(n1: Index, n2: Index) -> Result<()> {
    for (name, index) in [("n1", n1), ("n2", n2)] {
        if !(index.re.is_finite() && index.im.is_finite()) {
            return Err(taffeta_core::Error::InvalidParameter(format!(
                "{name} is not a finite index: {index}; the material has no value here"
            ))
            .into());
        }
    }
    Ok(())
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
    /// The last step of its path, or [`PathLink::NONE`] unless recording.
    path: PathLink,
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
        with_scratch(|scratch| self.trace_one_with(scratch, ray, seed))
    }

    /// [`Tracer::trace_one`], into buffers that outlive the call.
    ///
    /// The loop is the same either way; sharing the buffers between the rays of
    /// a batch is what keeps it off the heap.
    fn trace_one_with(&self, scratch: &mut LoopScratch, ray: &Ray, seed: u64) -> Result<TraceResult> {
        let cfg = self.config;
        let record = cfg.max_paths > 0;
        let mut rng = Rng::new(seed);
        let LoopScratch { candidates, branches, outgoing, pending, paths, plans, .. } = scratch;
        pending.clear();
        paths.clear();
        pending.push(Pending { ray: *ray, depth: 0, tir: 0, path: PathLink::NONE });
        let mut out = TraceResult { input: ray.energy, ..TraceResult::default() };

        while let Some(item) = pending.pop() {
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
            let Some((id, hit)) = self.scene.nearest(&item.ray, cfg.t_min, candidates)? else {
                out.escaped += energy;
                continue;
            };
            let scene_surface = &self.scene.surfaces()[id];
            let (n1, n2) = scene_surface.media(hit.global.front_face, item.ray.wavelength_nm);
            let surface = &scene_surface.surface;
            // The interaction and its outgoing rays, resolved here rather than
            // through `Surface::interact`: that one builds a branch list of its
            // own on every call, which is a heap allocation per hit.
            check_indices(n1, n2)?;
            let ctx = Context {
                direction: hit.local_ray.direction,
                hit: &hit.local,
                n1,
                n2,
                wavelength_nm: item.ray.wavelength_nm,
                coating: surface.interaction.coating().or(surface.coating.as_deref()),
            };
            branches.clear();
            surface.interaction.interact(&ctx, branches);
            outgoing.clear();
            for branch in branches.iter() {
                let direction = surface.frame.to_global_direction(branch.direction);
                let child = Ray::new(
                    hit.global.point,
                    direction,
                    hit.local_ray.wavelength_nm,
                    hit.local_ray.energy * branch.weight,
                )?;
                outgoing.push(Outgoing { ray: child, kind: branch.kind });
            }
            out.interactions += 1;
            out.max_depth = out.max_depth.max(item.depth + 1);

            // Whatever the branches do not carry was removed at this surface:
            // a coating's absorption, an absorbing interaction, a blocked ray.
            let carried: f64 = outgoing.iter().map(|b| b.ray.energy).sum();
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
                            field: None,
                            stokes: None,
                        });
                        if record && out.paths.len() < cfg.max_paths {
                            out.paths.push(recorded(paths, item.path));
                        }
                    }
                    SurfaceRole::Optical => out.absorbed += removed,
                    SurfaceRole::Edge => out.edge += removed,
                }
            }

            if outgoing.is_empty() {
                continue;
            }
            // `energy − removed` rather than `carried`, so an interaction whose
            // weights overshoot 1.0 cannot invent energy along the roulette path.
            let full = energy - removed;
            // The roulette's look-ahead, which only a declared eyebox turns on:
            // one nearest-hit query per branch — the query the branch would need
            // anyway — saying which branches are worth following exactly, which
            // are worth drawing for, and which are worth neither (see `Worth`).
            // Without an eyebox every branch is drawn for, exactly as before.
            let (mut split_energy, mut dropped_energy, mut drawable) = (0.0_f64, 0.0_f64, 0.0_f64);
            plans.clear();
            let chosen = match cfg.mode {
                TraceMode::Deterministic => None,
                TraceMode::RussianRoulette => {
                    for branch in outgoing.iter() {
                        let plan = if cfg.eyebox.is_some() {
                            plan_roulette(self.scene, cfg, &branch.ray, cfg.t_min, candidates)?
                        } else {
                            Worth::Draw
                        };
                        plans.push(plan);
                        match plan {
                            Worth::Split => split_energy += branch.ray.energy,
                            Worth::Edge | Worth::Escape => dropped_energy += branch.ray.energy,
                            Worth::Draw => drawable += branch.ray.energy,
                        }
                    }
                    if drawable > 0.0 {
                        // Probability proportional to weight among the branches
                        // left, so E[carried along i] = wᵢ.
                        Some(roulette_pick(outgoing, plans, rng.next_f64(), drawable))
                    } else {
                        None
                    }
                }
            };
            for (i, branch) in outgoing.drain(..).enumerate() {
                let plan = match cfg.mode {
                    TraceMode::Deterministic => Worth::Split,
                    TraceMode::RussianRoulette => plans.get(i).copied().unwrap_or(Worth::Draw),
                };
                if matches!(plan, Worth::Edge | Worth::Escape) {
                    // Booked where the deterministic trace would have booked it,
                    // without tracing the branch to find out: the wall it is
                    // about to be absorbed at, or the scene's own edge. The energy
                    // is not sampled, so this removes variance rather than adding
                    // it. The cutoff and depth limits that the branch would have
                    // met on the stack are applied here instead.
                    let waste = branch.ray.energy;
                    if waste < cfg.energy_cutoff || item.depth >= cfg.max_depth || capped {
                        out.cutoff += waste;
                    } else if plan == Worth::Edge {
                        out.edge += waste;
                    } else {
                        out.escaped += waste;
                    }
                    continue;
                }
                // Only the drawn set is reduced to one branch: a split branch is
                // followed whatever the draw said, and carries its own weight.
                if plan == Worth::Draw && chosen.is_some_and(|pick| pick != i) {
                    continue;
                }
                let mut child = branch.ray;
                if plan == Worth::Draw && chosen.is_some() {
                    // The drawn branch carries what the branches it stands for
                    // were collectively worth: their weights times the energy.
                    child.energy = full - split_energy - dropped_energy;
                }
                let is_tir = branch.kind == BranchKind::TotalInternalReflection;
                if is_tir {
                    out.tir_count += 1;
                }
                let path = if record {
                    push_path(
                        paths,
                        item.path,
                        PathStep {
                            surface: id,
                            kind: branch.kind,
                            energy: child.energy,
                            point: hit.global.point,
                            direction: child.direction,
                            field: None,
                        },
                    )
                } else {
                    PathLink::NONE
                };
                pending.push(Pending {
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
                with_scratch(|scratch| {
                    self.trace_one_with(scratch, ray, Rng::stream_seed(self.config.seed, index))
                })
            })
            .collect()
    }
}

/// What a roulette hit is worth doing with one of its branches.
///
/// The draw is the only thing that makes a roulette trace differ from run to run,
/// so anything that can be settled without a draw is settled without one: a
/// branch that ends at the eyebox is *followed*, and a branch that can deliver
/// nothing is *booked*. Neither is a guess — both are what the deterministic
/// trace does with that branch — so dropping the draw there costs no bias and
/// removes the variance it would have contributed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Worth {
    /// Followed exactly: the next surface is the eyebox detector, and a
    /// terminal delivery is worth every branch it costs.
    Split,
    /// Not followed, and booked as [`TraceResult::edge`]: the next surface is
    /// an absorbing side wall, so the branch delivers nothing and its energy
    /// leaves the plate.
    Edge,
    /// Not followed, and booked as [`TraceResult::escaped`]: nothing is in
    /// front of it.
    Escape,
    /// Drawn with probability proportional to weight.
    Draw,
}

/// What a roulette trace should do with `ray`, one of the branches of a hit.
///
/// One nearest-hit query — the query the branch itself would need — is enough to
/// say whether the branch is worth following exactly, worth drawing for, or worth
/// neither. The query is only a look-ahead: `Draw` is what an unrecognised answer
/// becomes, so the draw stays exactly the weight-proportional one it was.
fn plan_roulette(
    scene: &Scene,
    config: &TraceConfig,
    ray: &Ray,
    t_min: f64,
    scratch: &mut Vec<usize>,
) -> Result<Worth> {
    let Some((id, _)) = scene.nearest(ray, t_min, scratch)? else {
        return Ok(Worth::Escape);
    };
    if config.eyebox == Some(id) {
        return Ok(Worth::Split);
    }
    let Some(surface) = scene.surface(id) else {
        return Ok(Worth::Draw);
    };
    // An edge wall that only absorbs: the whole branch is booked there, and
    // nothing of it can reach a detector. A polished or coated wall branches,
    // and is left to the draw like any other surface.
    if surface.role == SurfaceRole::Edge
        && surface.surface.interaction.kind() == InteractionKind::Absorb
    {
        return Ok(Worth::Edge);
    }
    Ok(Worth::Draw)
}

/// Index of the branch a weight-proportional draw at `u` on `[0, total)` picks,
/// among those `plans` marks [`Worth::Draw`].
fn roulette_pick(branches: &[Outgoing], plans: &[Worth], u: f64, total: f64) -> usize {
    let target = u * total;
    let mut acc = 0.0;
    let mut last = 0;
    for (i, branch) in branches.iter().enumerate() {
        if plans.get(i).copied().unwrap_or(Worth::Draw) != Worth::Draw {
            continue;
        }
        acc += branch.ray.energy;
        if target < acc {
            return i;
        }
        last = i;
    }
    // Only reachable through rounding at the far end of the last branch.
    last
}

/// What one input ray became when its *field* was traced.
///
/// The ledger is the one a scalar trace produces, with the one difference that
/// makes the mode worth having: every energy in it is a field power `|E|²`, not a
/// scalar branch weight. At a coated or bare interface the two differ, because
/// `r_s` and `r_p` are two operators; for an unpolarized input — the incoherent
/// sum of [`JonesVector::orthogonal_pair`] — the two runs add up to the scalar
/// numbers wherever the scene's surfaces carry physical losses of their own.
#[derive(Debug, Clone, PartialEq)]
pub struct PolarizedTraceResult {
    /// The energy ledger, in field powers.
    pub trace: TraceResult,
    /// The field of the last state the tracer resolved, in world coordinates.
    /// Every detector hit carries its own in [`DetectorHit::field`].
    pub field: ComplexField,
    /// The accumulated 3×3 polarization ray-tracing matrix of that state.
    pub prt: Matrix3<Index>,
    /// The `(ŝ, p̂_in)` pair of the **first** surface the ray met — the pair the
    /// input state was written in, and the one the accumulated matrix is read
    /// back from. `None` for a ray that met nothing.
    pub input_basis: Option<(Vec3, Vec3)>,
    /// The pair the matrix is read back in at the last surface reached: the
    /// first hit's own `(ŝ, p̂_in)`, carried along the beam through every hit
    /// since ([`BeamFrame`]). [`Self::field`] and [`Self::stokes`] are written in
    /// it. `None` for a ray that met nothing.
    ///
    /// Carrying one pair — rather than rebuilding the last hit's own — is what
    /// makes a folded path read out like its unfolded twin: the convention names
    /// `p̂` as `ŝ × k̂` at every hit while carrying it unflipped through a
    /// reflection, so a pair rebuilt hit by hit comes back reversed after an
    /// even number of reflections, which is a π of *basis*, not of light.
    pub basis: Option<(Vec3, Vec3)>,
}

impl PolarizedTraceResult {
    /// `|E|²` of the resolved state.
    #[must_use]
    pub fn power(&self) -> f64 {
        self.field.iter().map(|z| z.norm_sqr()).sum()
    }

    /// The Stokes parameters of the resolved field in the carried pair
    /// [`Self::basis`], or `None` for a state that never met a surface.
    #[must_use]
    pub fn stokes(&self) -> Option<Stokes> {
        self.basis.map(|(s_hat, p_hat)| Stokes::from_field(&self.field, &s_hat, &p_hat))
    }

    /// The accumulated matrix read back as a 2×2 between the launch pair and the
    /// carried pair, or `None` for a state that never met a surface.
    ///
    /// This is what [`Self::diattenuation`] and [`Self::retardance`] describe; a
    /// 3×3 in world coordinates cannot be two-dimensioned without naming the two
    /// bases it runs between.
    #[must_use]
    pub fn jones(&self) -> Option<JonesMatrix> {
        Some(JonesMatrix::from_prt(&self.prt, self.input_basis?, self.basis?))
    }

    /// Chipman's diattenuation of the accumulated matrix, in `[0, 1]`.
    #[must_use]
    pub fn diattenuation(&self) -> Option<f64> {
        self.jones().map(|j| j.diattenuation())
    }

    /// Chipman's retardance of the accumulated matrix in radians, in `[0, π]`.
    #[must_use]
    pub fn retardance(&self) -> Option<f64> {
        self.jones().and_then(|j| j.retardance())
    }

    /// `delivered + absorbed + edge + cutoff + escaped`, which is the input.
    #[must_use]
    pub fn accounted(&self) -> f64 {
        self.trace.accounted()
    }

    /// Whether the ledger closes within `tolerance` absolute energy.
    #[must_use]
    pub fn closes(&self, tolerance: f64) -> bool {
        self.trace.closes(tolerance)
    }
}

/// One ray waiting to be traced, with its field.
#[derive(Debug, Clone)]
struct PolarizedPending {
    /// The ray, whose energy is `|field|²`.
    ray: Ray,
    /// The field it carries, in world coordinates.
    field: ComplexField,
    /// The operator accumulated behind it, as a chain — see [`PrtNode`].
    prt: PrtLink,
    /// The readout pair carried along the beam so far, or `None` at the launch,
    /// where the first hit's own pair becomes the carried one.
    beam: Option<BeamFrame>,
    /// Interactions behind it.
    depth: u32,
    /// TIR steps behind it.
    tir: u32,
    /// The last step of its path, or [`PathLink::NONE`] unless recording.
    path: PathLink,
}

/// The state a trace resolves last: its field, the chain of operators behind it
/// and the pair the operator ends in.
type ResolvedState = (ComplexField, PrtLink, Option<(Vec3, Vec3)>);

/// One outgoing branch of an interaction, with the field it would carry.
#[derive(Debug, Clone)]
struct ChildState {
    /// The field after the branch's operator.
    field: ComplexField,
    /// The operator itself.
    matrix: Matrix3<Index>,
    /// The readout pair the child carries: the parent's, transported by this
    /// hit's change of basis.
    beam: BeamFrame,
    /// The outgoing direction.
    direction: Vec3,
}

impl ChildState {
    /// The power the field carries, `|E|²`.
    fn power(&self) -> f64 {
        self.field.iter().map(|z| z.norm_sqr()).sum()
    }
}

/// The incident side of one interaction, in the form a branch's operator needs.
///
/// Every branch of a hit shares the incident field, the hit's own `(ŝ, p̂_in)`
/// pair, the carried readout frame and the surface frame; only the branch's own
/// amplitudes and direction differ. Bundling the shared half keeps the inner
/// loop to one call per branch.
struct Handed<'a> {
    /// The interaction's context.
    ctx: &'a Context<'a>,
    /// What kind of interaction it is.
    kind: InteractionKind,
    /// The hit's own `(ŝ, p̂_in)`, in world coordinates.
    pair_in: &'a (Vec3, Vec3),
    /// The readout pair carried along the beam so far, or `None` at the first
    /// hit, where the hit's own pair becomes the carried one.
    beam: Option<BeamFrame>,
    /// The surface's frame, for the outgoing directions.
    frame: &'a Frame,
    /// The field arriving at the hit.
    incident: &'a ComplexField,
}

impl Handed<'_> {
    /// What `branch` makes of the incident field.
    fn of(&self, branch: &Branch) -> ChildState {
        let direction = self.frame.to_global_direction(branch.direction);
        let amplitudes = branch_amplitudes(self.ctx, branch, self.kind);
        // A diffraction order that leaves the hit's plane of incidence is written
        // in the plane it turns in, or its field would not be transverse; see
        // `turning_pair`.
        let pair_in = taffeta_core::polarization::turning_pair(self.pair_in, &direction);
        let pair_in = &pair_in;
        // The pair the hit leaves by — the branch's own `p̂_out` — is what both
        // the operator and the carried frame need, so it is computed once.
        let p_leave = taffeta_core::polarization::p_out_of_unit(&pair_in.0, &direction, amplitudes.side);
        // The branch's operator is diagonal, so the two thirds of the 3×3 build
        // that its zero channels would cost are left out.
        let matrix = amplitudes.prt_diagonal_with(pair_in, &p_leave);
        // The readout pair follows the light through this hit rather than being
        // rebuilt from the surface's names: the first hit's pair, transported by
        // each hit's change of basis, is the pair its unfolded twin would carry.
        let mut beam = self
            .beam
            .unwrap_or_else(|| BeamFrame::new(self.pair_in.0, self.pair_in.1));
        beam.carry_through(pair_in, &p_leave);
        ChildState {
            field: matrix * *self.incident,
            matrix,
            beam,
            direction,
        }
    }
}

/// The `(ŝ, p̂)` pair a Jones state is written in at the launch: the
/// deterministic transverse pair of the ray's own direction
/// ([`sp_basis`](taffeta_core::polarization::sp_basis) with a degenerate normal,
/// which falls back to the documented axis).
///
/// Every ray of a parallel bundle starts in the same pair, so one [`JonesVector`]
/// means the same thing for all of them.
#[must_use]
pub fn launch_basis(direction: &Vec3) -> (Vec3, Vec3) {
    taffeta_core::polarization::sp_basis(direction, &-*direction)
}

/// Index of the child a field-power-proportional draw at `u` on `[0, total)`
/// picks, among those `plans` marks [`Worth::Draw`].
///
/// Without a look-ahead every plan is [`Worth::Draw`] and this is the draw the
/// polarized roulette always made: the same arithmetic, over the same children,
/// in the same order, so the plain trace is bit for bit what it was.
fn roulette_pick_child(
    children: &[ChildState],
    plans: &[Worth],
    u: f64,
    total: f64,
) -> Option<usize> {
    let target = u * total;
    let mut acc = 0.0;
    let mut last = None;
    for (i, child) in children.iter().enumerate() {
        if plans.get(i).copied().unwrap_or(Worth::Draw) != Worth::Draw {
            continue;
        }
        acc += child.power();
        if target < acc {
            return Some(i);
        }
        last = Some(i);
    }
    last
}

impl Tracer<'_> {
    /// Traces one ray carrying `input`, from an explicit stream seed.
    ///
    /// The state is written in the `(ŝ, p̂_in)` pair of the **first surface the
    /// ray meets**, which is the first place a plane of incidence exists; it
    /// becomes [`PolarizedTraceResult::input_basis`]. Its power is the ray's
    /// energy — the field is scaled so that `|E|² = ray.energy` — and every
    /// branch's energy is its own `|E|²` afterwards. A ray that meets nothing is
    /// read in its [launch basis](launch_basis).
    ///
    /// # Errors
    /// Propagates surface intersection, interaction and ray construction errors
    /// from `taffeta-core`.
    pub fn trace_one_polarized(
        &self,
        ray: &Ray,
        input: &JonesVector,
        seed: u64,
    ) -> Result<PolarizedTraceResult> {
        self.trace_polarized_inner(ray, Some(*input), None, seed)
    }

    /// Traces one ray carrying a field already written in **world** coordinates.
    ///
    /// A component along the launch direction is not carried by any surface,
    /// which projects onto its own transverse pair, so a caller that builds the
    /// field from [`launch_basis`] loses nothing.
    ///
    /// # Errors
    /// As [`Tracer::trace_one_polarized`].
    pub fn trace_one_polarized_field(
        &self,
        ray: &Ray,
        field: &ComplexField,
        seed: u64,
    ) -> Result<PolarizedTraceResult> {
        self.trace_polarized_inner(ray, None, Some(*field), seed)
    }

    /// The shared loop: `state` is written in the first hit's pair, `field` is a
    /// field in world coordinates that needs no conversion.
    fn trace_polarized_inner(
        &self,
        ray: &Ray,
        state: Option<JonesVector>,
        field: Option<ComplexField>,
        seed: u64,
    ) -> Result<PolarizedTraceResult> {
        with_scratch(|scratch| self.trace_polarized_with(scratch, ray, state, field, seed))
    }

    /// [`Tracer::trace_polarized_inner`], into buffers that outlive the call.
    fn trace_polarized_with(
        &self,
        scratch: &mut LoopScratch,
        ray: &Ray,
        state: Option<JonesVector>,
        field: Option<ComplexField>,
        seed: u64,
    ) -> Result<PolarizedTraceResult> {
        let cfg = self.config;
        let record = cfg.max_paths > 0;
        let mut rng = Rng::new(seed);
        let given = field.unwrap_or_else(ComplexField::zeros);
        let given_power: f64 = given.iter().map(|z| z.norm_sqr()).sum();
        // In polarized mode `energy` is `|E|²` everywhere, from the launch on.
        let mut root = *ray;
        if field.is_some() {
            root.energy = given_power;
        }
        let LoopScratch {
            candidates,
            branches,
            children,
            plans,
            polarized,
            paths,
            prt_nodes,
            prt_walk,
            ..
        } = scratch;
        polarized.clear();
        paths.clear();
        prt_nodes.clear();
        polarized.push(PolarizedPending {
            ray: root,
            field: given,
            prt: PrtLink::NONE,
            beam: None,
            depth: 0,
            tir: 0,
            path: PathLink::NONE,
        });
        let mut out = TraceResult { input: root.energy, ..TraceResult::default() };
        let mut input_basis: Option<(Vec3, Vec3)> = None;
        let mut resolved: Option<ResolvedState> = None;
        // The launched state is the one item that still has to be written in a
        // plane of incidence; every child carries its field instead.
        let mut launched = state;

        while let Some(item) = polarized.pop() {
            let energy = item.ray.energy;
            // The stack is LIFO, so the state popped last is the one the tracer
            // resolved last — which is what the result reports.
            resolved = Some((item.field, item.prt, item.beam.map(|b| b.pair())));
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
            let Some((id, hit)) = self.scene.nearest(&item.ray, cfg.t_min, candidates)? else {
                out.escaped += energy;
                continue;
            };
            let scene_surface = &self.scene.surfaces()[id];
            let (n1, n2) = scene_surface.media(hit.global.front_face, item.ray.wavelength_nm);
            let surface = &scene_surface.surface;
            let coating = surface.interaction.coating().or(surface.coating.as_deref());
            // The kind of the interaction *at this hit*, not of the face as a
            // whole: a regional face is a grating over its footprint, and the
            // amplitudes behind a grating's order are the order's efficiency,
            // not the Fresnel reflectivity of the face it rides.
            let kind = surface.interaction.kind_at(&hit.local.point);
            let ctx = Context {
                direction: hit.local_ray.direction,
                hit: &hit.local,
                n1,
                n2,
                wavelength_nm: item.ray.wavelength_nm,
                coating,
            };
            branches.clear();
            surface.interaction.interact(&ctx, branches);
            out.interactions += 1;
            out.max_depth = out.max_depth.max(item.depth + 1);

            // The field every branch would carry, and the pair it is written in.
            let basis_in = taffeta_core::polarization::sp_basis_of_unit(&item.ray.direction, &hit.global.normal);
            if input_basis.is_none() {
                input_basis = Some(basis_in);
            }
            // A launched state becomes a field here, where the plane of incidence
            // first exists.
            let mut incident = item.field;
            if let Some(started) = launched.take() {
                let scale = energy.max(0.0).sqrt();
                incident = started.to_field(&basis_in.0, &basis_in.1);
                for z in incident.iter_mut() {
                    *z *= scale;
                }
            }

            // The children, in branch order, with their fields.
            let handed = Handed {
                ctx: &ctx,
                kind,
                pair_in: &basis_in,
                beam: item.beam,
                frame: &surface.frame,
                incident: &incident,
            };
            let mut carried = 0.0;
            let (mut split_energy, mut dropped_energy) = (0.0_f64, 0.0_f64);
            children.clear();
            match cfg.mode {
                TraceMode::Deterministic => {
                    for branch in branches.iter() {
                        let child = handed.of(branch);
                        let power = child.power();
                        carried += power;
                        let is_tir = branch.kind == BranchKind::TotalInternalReflection;
                        if is_tir {
                            out.tir_count += 1;
                        }
                        let mut next = Ray::new(
                            hit.global.point,
                            child.direction,
                            item.ray.wavelength_nm,
                            power,
                        )?;
                        next.energy = power;
                        let path = if record {
                            push_path(
                                paths,
                                item.path,
                                PathStep {
                                    surface: id,
                                    kind: branch.kind,
                                    energy: power,
                                    point: hit.global.point,
                                    direction: child.direction,
                                    field: Some(child.field),
                                },
                            )
                        } else {
                            PathLink::NONE
                        };
                        polarized.push(PolarizedPending {
                            ray: next,
                            field: child.field,
                            prt: push_prt(prt_nodes, item.prt, child.matrix),
                            beam: Some(child.beam),
                            depth: item.depth + 1,
                            tir: item.tir + u32::from(is_tir),
                            path,
                        });
                    }
                }
                TraceMode::RussianRoulette => {
                    // The draw needs every child's power, so they are collected
                    // before one of them is followed. The look-ahead — only a
                    // declared eyebox turns it on — is the scalar draw's, asked
                    // of the child's own direction from the hit point: one query
                    // per branch, the query that branch would need anyway.
                    plans.clear();
                    for branch in branches.iter() {
                        let child = handed.of(branch);
                        let power = child.power();
                        carried += power;
                        let plan = if cfg.eyebox.is_some() {
                            let probe = Ray {
                                origin: hit.global.point,
                                direction: child.direction,
                                ..item.ray
                            };
                            plan_roulette(self.scene, cfg, &probe, cfg.t_min, candidates)?
                        } else {
                            Worth::Draw
                        };
                        plans.push(plan);
                        match plan {
                            Worth::Split => split_energy += power,
                            Worth::Edge | Worth::Escape => dropped_energy += power,
                            Worth::Draw => (),
                        }
                        children.push(child);
                    }
                }
            }

            // Whatever the branches do not carry was removed at this surface.
            let removed = (energy - carried).max(0.0);
            if removed > 0.0 {
                let stokes = Some(Stokes::from_field(&incident, &basis_in.0, &basis_in.1));
                match scene_surface.role {
                    SurfaceRole::Detector => {
                        out.delivered += removed;
                        out.detector_hits.push(DetectorHit {
                            surface: id,
                            point: hit.global.point,
                            energy: removed,
                            tir_count: item.tir,
                            depth: item.depth,
                            field: Some(incident),
                            stokes,
                        });
                        if record && out.paths.len() < cfg.max_paths {
                            out.paths.push(recorded(paths, item.path));
                        }
                    }
                    SurfaceRole::Optical => out.absorbed += removed,
                    SurfaceRole::Edge => out.edge += removed,
                }
            }

            if children.is_empty() {
                continue;
            }
            let full = energy - removed;
            // One draw per hit, over the children the look-ahead left
            // undetermined; without an eyebox that is all of them, so the draw is
            // the weight-proportional one it always was.
            let chosen =
                roulette_pick_child(children, plans, rng.next_f64(), carried - split_energy - dropped_energy);
            // What the drawn set was collectively worth: the branches it stands
            // for carry the non-absorbed energy the followed and booked ones
            // leave. Without a look-ahead it is the whole non-absorbed energy.
            let drawn_energy = (full - split_energy - dropped_energy).max(0.0);
            for (index, child) in children.iter().enumerate() {
                let plan = plans.get(index).copied().unwrap_or(Worth::Draw);
                let branch = &branches[index];
                let power = child.power();
                if matches!(plan, Worth::Edge | Worth::Escape) {
                    // Booked where the deterministic trace would have booked it,
                    // without tracing the branch to find out; see the scalar loop.
                    if power < cfg.energy_cutoff || item.depth >= cfg.max_depth || capped {
                        out.cutoff += power;
                    } else if plan == Worth::Edge {
                        out.edge += power;
                    } else {
                        out.escaped += power;
                    }
                    continue;
                }
                let mut child_field = child.field;
                let mut child_power = power;
                if plan == Worth::Draw {
                    if chosen != Some(index) {
                        continue;
                    }
                    // The chosen branch carries what the drawn set was worth:
                    // renormalize its field, which keeps its state.
                    if child_power > f64::MIN_POSITIVE {
                        let scale = (drawn_energy / child_power).sqrt();
                        for z in child_field.iter_mut() {
                            *z *= scale;
                        }
                        child_power = drawn_energy;
                    }
                }
                let is_tir = branch.kind == BranchKind::TotalInternalReflection;
                if is_tir {
                    out.tir_count += 1;
                }
                let path = if record {
                    push_path(
                        paths,
                        item.path,
                        PathStep {
                            surface: id,
                            kind: branch.kind,
                            energy: child_power,
                            point: hit.global.point,
                            direction: child.direction,
                            field: Some(child_field),
                        },
                    )
                } else {
                    PathLink::NONE
                };
                let mut next = Ray::new(
                    hit.global.point,
                    child.direction,
                    item.ray.wavelength_nm,
                    child_power,
                )?;
                next.energy = child_power;
                polarized.push(PolarizedPending {
                    ray: next,
                    field: child_field,
                    prt: push_prt(prt_nodes, item.prt, child.matrix),
                    beam: Some(child.beam),
                    depth: item.depth + 1,
                    tir: item.tir + u32::from(is_tir),
                    path,
                });
            }
        }

        let (exit_field, prt, basis) = match resolved {
            Some((field, link, basis)) => {
                // One walk of the chain: the operator of the state the result
                // reports, and of no other.
                (field, recorded_prt(prt_nodes, link, prt_walk), basis)
            }
            None => {
                // Nothing was reached: the launch pair is the only basis there is.
                let pair = launch_basis(&ray.direction);
                input_basis = Some(pair);
                let incident = state.map_or(given, |s| s.to_field(&pair.0, &pair.1));
                (incident, Matrix3::identity(), None)
            }
        };
        Ok(PolarizedTraceResult { trace: out, field: exit_field, prt, input_basis, basis })
    }

    /// Traces a batch of rays carrying `input`, in input order.
    ///
    /// # Errors
    /// Fails with the first ray's error; see [`Tracer::trace_one_polarized`].
    pub fn trace_polarized(&self, rays: &[Ray], input: &JonesVector) -> Result<Vec<PolarizedTraceResult>> {
        rays.par_iter()
            .enumerate()
            .map(|(index, ray)| {
                #[allow(clippy::cast_possible_truncation)]
                let index = index as u64;
                with_scratch(|scratch| {
                    self.trace_polarized_with(
                        scratch,
                        ray,
                        Some(*input),
                        None,
                        Rng::stream_seed(self.config.seed, index),
                    )
                })
            })
            .collect()
    }

    /// Traces one ray for the two orthogonal states an **unpolarized** beam is
    /// decomposed into, from an explicit stream seed.
    ///
    /// `[0]` is the s state and `[1]` the p state of the ray's
    /// [launch basis](launch_basis); the two are incoherent, so their energies
    /// and their Stokes vectors add.
    ///
    /// # Errors
    /// As [`Tracer::trace_one_polarized`].
    pub fn trace_one_polarized_unpolarized(
        &self,
        ray: &Ray,
        seed: u64,
    ) -> Result<[PolarizedTraceResult; 2]> {
        let pair = JonesVector::orthogonal_pair();
        Ok([
            self.trace_one_polarized(ray, &pair[0], seed)?,
            self.trace_one_polarized(ray, &pair[1], seed)?,
        ])
    }

    /// Traces a batch of rays for the two orthogonal states an **unpolarized**
    /// beam is decomposed into, in input order.
    ///
    /// The two results are incoherent: their energies add, and their Stokes
    /// vectors add bin by bin. `[0]` is the s state and `[1]` the p state of each
    /// ray's [launch basis](launch_basis).
    ///
    /// # Errors
    /// As [`Tracer::trace_polarized`].
    pub fn trace_polarized_unpolarized(&self, rays: &[Ray]) -> Result<Vec<[PolarizedTraceResult; 2]>> {
        let pair = JonesVector::orthogonal_pair();
        let first = self.trace_polarized(rays, &pair[0])?;
        let second = self.trace_polarized(rays, &pair[1])?;
        Ok(first.into_iter().zip(second).map(|(a, b)| [a, b]).collect())
    }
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
    fn the_energy_cutoff_drops_the_weak_branch_and_books_it() -> Result<()> {
        let mut scene = Scene::new();
        let mut surface = plane(1.0, Arc::new(Refractive { branching: true }))?;
        surface.coating = Some(Arc::new(taffeta_core::coating::FresnelCoating));
        scene.push(SceneSurface::new(surface, air(), glass(1.5)));
        scene.push(SceneSurface::new(plane(4.0, Arc::new(Absorbing))?, air(), air()).detector());
        let ray = Ray::new(Vec3::zeros(), Vec3::z(), 550.0, 1.0)?;
        // 0.05 sits between the 4 % reflection and the 96 % transmission.
        let cfg = TraceConfig::deterministic().with_energy_cutoff(0.05);
        assert!((cfg.energy_cutoff - 0.05).abs() < f64::EPSILON);
        let traced = Tracer::new(&scene, &cfg).trace_one(&ray, 1)?;
        assert!((traced.delivered - 0.96).abs() < 1e-12);
        assert!((traced.cutoff - 0.04).abs() < 1e-12, "the reflection is cut: {traced:?}");
        assert!(traced.escaped.abs() < 1e-15);
        assert!(traced.closes(1e-12));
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
