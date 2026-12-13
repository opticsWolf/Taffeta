// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Where the sequential polarized step spends its time, stage by stage.
//!
//! The polarized trace of the Cooke triplet costs about 146 ns per surface more
//! than the scalar one (`the_cost_of_a_polarized_trace_against_a_scalar_one`),
//! and that number says nothing about which part of the step it is. This file
//! harvests one sample per surface per ray from a real traced pencil — the real
//! incident direction, the real local hit, the real branches the interaction
//! produced — prepares everything the step derives from them, and then times
//! each stage alone on those prepared inputs, in a loop of its own. No stage
//! calls another, so the printed nanoseconds per operation are one stage's cost
//! and nothing else's, and they add up to the per-surface overhead.
//!
//! The samples are the Cooke triplet with a [`FresnelCoating`] on every surface,
//! which is the fixture the ratio test uses.
//!
//! Run with
//! `cargo test --release -p taffeta-seq --test polarized_stages -- --ignored --nocapture --test-threads=1`.

mod common;

use std::hint::black_box;
use std::time::{Duration, Instant};

use taffeta_core::Frame;
use taffeta_core::coating::{Coating, FresnelCoating};
use taffeta_core::fresnel::{self, Index};
use taffeta_core::interaction::{Branch, Context, Interaction, InteractionKind, Refractive};
use taffeta_core::nalgebra::Matrix3;
use taffeta_core::polarization::{
    AmplitudeSource, BeamFrame, BranchAmplitudes, ComplexField, JonesMatrix, JonesVector, branch_amplitudes, p_out,
    p_out_of_unit, sp_basis, sp_basis_of_unit,
};
use taffeta_core::snell::Side;
use taffeta_core::types::{Hit, Ray, Vec3};

use taffeta_seq::PolarizedStep;
use taffeta_seq::aiming::Launcher;
use taffeta_seq::analysis::PupilPattern;
use taffeta_seq::field::Field;
use taffeta_seq::presets;
use taffeta_seq::system::ResolvedSystem;

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// The helium d line, as in the ratio test.
const LAMBDA_NM: f64 = 587.5618;

/// The surface's coating: the bare interface, the ratio test's fixture.
static COATING: FresnelCoating = FresnelCoating;

/// How many passes over the samples each stage makes.
const PASSES: usize = 600;

/// Time `body` over `ops` calls and print one grep-able line: nanoseconds per
/// call. `sink` is a `black_box`ed slot the body adds to, so nothing is
/// eliminated.
fn report(name: &str, ops: usize, elapsed: Duration, sink: f64) {
    let _ = black_box(sink);
    println!("{name:<32} {:>6.2} ns/op", elapsed.as_secs_f64() / ops as f64 * 1e9);
}

/// The renormalization [`BranchAmplitudes`] applies to one channel, written
/// here the way the core writes it.
fn normalize(amplitude: Index, power: f64) -> Index {
    let modulus = amplitude.norm();
    if !modulus.is_finite() {
        return Index::new(0.0, 0.0);
    }
    let target = if power.is_finite() { power.max(0.0).sqrt() } else { 0.0 };
    if modulus <= f64::MIN_POSITIVE || target == 0.0 {
        Index::new(target, 0.0)
    } else {
        amplitude * (target / modulus)
    }
}

/// `R·diag(s, p)·Rᵀ`, the hit's operator in the carried pair.
fn operator_in_pair(change: &[[f64; 2]; 2], s: Index, p: Index) -> [[Index; 2]; 2] {
    let mut k = [[Index::new(0.0, 0.0); 2]; 2];
    for i in 0..2 {
        for j in 0..2 {
            k[i][j] = s * (change[i][0] * change[j][0]) + p * (change[i][1] * change[j][1]);
        }
    }
    k
}

/// `a·b` for two 2×2 complex matrices.
fn multiply(a: &[[Index; 2]; 2], b: &[[Index; 2]; 2]) -> [[Index; 2]; 2] {
    [
        [
            a[0][0] * b[0][0] + a[0][1] * b[1][0],
            a[0][0] * b[0][1] + a[0][1] * b[1][1],
        ],
        [
            a[1][0] * b[0][0] + a[1][1] * b[1][0],
            a[1][0] * b[0][1] + a[1][1] * b[1][1],
        ],
    ]
}

/// `v·E` for a real axis `v` and a complex field `E`.
fn project(v: &Vec3, e: &ComplexField) -> Index {
    v.x * e[0] + v.y * e[1] + v.z * e[2]
}

/// `v` scaled by the complex `z`.
fn scaled(v: &Vec3, z: Index) -> ComplexField {
    ComplexField::new(v.x * z, v.y * z, v.z * z)
}

/// One surface of one traced ray, and everything the polarized step derives
/// from it that a single stage would need.
#[derive(Clone)]
struct Sample {
    /// The incident direction in the surface's local frame, as the [`Context`]
    /// carries it.
    direction: Vec3,
    /// The hit in the surface's local frame.
    hit: Hit,
    /// Index before and after the surface.
    n1: Index,
    n2: Index,
    /// What kind of interaction the surface is.
    kind: InteractionKind,
    /// The branches the interaction produced, primary first.
    branches: Vec<Branch>,
    /// The surface's own frame.
    frame: Frame,
    /// The world normal, which is what the basis is built from.
    normal: Vec3,
    /// The hit's own `(ŝ, p̂_in)`.
    pair_in: (Vec3, Vec3),
    /// The primary branch's outgoing direction in world coordinates.
    k_out: Vec3,
    /// The primary branch's amplitudes.
    amplitudes: BranchAmplitudes,
    /// The primary branch's outgoing `p̂`.
    p_leave: Vec3,
    /// The primary branch's 3×3 operator.
    matrix: Matrix3<Index>,
    /// The readout pair carried into this hit.
    beam: BeamFrame,
}

impl Sample {
    /// The context of this hit, with the surface's coating.
    fn context(&self) -> Context<'_> {
        Context {
            direction: self.direction,
            hit: &self.hit,
            n1: self.n1,
            n2: self.n2,
            wavelength_nm: LAMBDA_NM,
            coating: Some(&COATING),
            answer: taffeta_core::interaction::Answer::Powers,
        }
    }

    /// The angle of incidence, which every Fresnel door takes.
    fn cos_i(&self) -> f64 {
        self.hit.normal.dot(&self.direction).abs()
    }
}

/// The Cooke triplet of the ratio test: a [`FresnelCoating`] on every surface.
fn cooke() -> core::result::Result<ResolvedSystem, Box<dyn std::error::Error>> {
    let catalogue = common::catalogue();
    let mut system = presets::cooke_triplet_50mm(&catalogue)?.with_image_plane(43.5928, Some(20.0))?;
    for row in &mut system.surfaces {
        row.surface.coating = Some(std::sync::Arc::new(FresnelCoating));
    }
    Ok(system.resolve()?)
}

/// The rays of the ratio test's pupil.
fn rays(system: &ResolvedSystem) -> core::result::Result<Vec<Ray>, Box<dyn std::error::Error>> {
    let pattern = PupilPattern::hexapolar(6);
    let launcher = Launcher::new(system, LAMBDA_NM)?.with_pupil_radius(5.0);
    Ok(pattern
        .points()
        .iter()
        .map(|p| launcher.launch(Field::on_axis(), *p))
        .collect::<core::result::Result<Vec<_>, _>>()?)
}

/// The surfaces of one traced ray, harvested with the scalar trace's own loop.
fn harvest(system: &ResolvedSystem, ray: &Ray) -> core::result::Result<Vec<Sample>, Box<dyn std::error::Error>> {
    let mut out = Vec::new();
    let mut current = *ray;
    let mut n_current = system.object().nk(LAMBDA_NM);
    let mut beam: Option<BeamFrame> = None;
    for s in system.surfaces() {
        let n_next = s.medium_after.nk(LAMBDA_NM);
        let Some(hit) = s.surface.intersect(&current, 0.0)? else {
            continue;
        };
        if hit.global.t < 0.0 {
            continue;
        }
        let coating: Option<&dyn Coating> = s.surface.interaction.coating().or(s.surface.coating.as_deref());
        let ctx = Context {
            direction: hit.local_ray.direction,
            hit: &hit.local,
            n1: n_current,
            n2: n_next,
            wavelength_nm: LAMBDA_NM,
            coating,
            answer: taffeta_core::interaction::Answer::Powers,
        };
        let mut branches = Vec::new();
        s.surface.interaction.interact(&ctx, &mut branches);
        let Some(primary) = branches.first().copied() else {
            continue;
        };
        let frame = *s.frame();
        let kind = s.kind();
        let pair_in = sp_basis(&current.direction, &hit.global.normal);
        let k_out = frame.to_global_direction(primary.direction);
        let amplitudes = branch_amplitudes(&ctx, &primary, kind);
        let p_leave = p_out(&pair_in.0, &k_out, amplitudes.side);
        let matrix = amplitudes.prt_with(&pair_in, &p_leave);
        let mut carried = beam.unwrap_or_else(|| BeamFrame::new(pair_in.0, pair_in.1));
        carried.carry_through(&pair_in, &p_leave);
        beam = Some(carried);
        out.push(Sample {
            direction: hit.local_ray.direction,
            hit: hit.local,
            n1: n_current,
            n2: n_next,
            kind,
            branches,
            frame,
            normal: hit.global.normal,
            pair_in,
            k_out,
            amplitudes,
            p_leave,
            matrix,
            beam: carried,
        });
        if primary.kind.crosses() {
            n_current = n_next;
        }
        current = Ray::new(hit.global.point, k_out, LAMBDA_NM, current.energy * primary.weight)?;
    }
    Ok(out)
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn the_cost_of_each_stage_of_a_polarized_surface() -> TestResult {
    let system = cooke()?;
    let rays = rays(&system)?;
    let mut samples: Vec<Sample> = Vec::new();
    for ray in &rays {
        samples.extend(harvest(&system, ray)?);
    }
    let ops = PASSES * samples.len();
    println!(
        "{} rays, {} surface samples ({} per ray), {PASSES} passes\n",
        rays.len(),
        samples.len(),
        samples.len() / rays.len(),
    );
    let field: ComplexField = {
        let (s, p) = samples[0].pair_in;
        JonesVector::linear_45().to_field(&s, &p)
    };
    let state = JonesVector::linear_45();

    // 1. The (ŝ, p̂) basis of the hit: two normalizations and two cross products.
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let pair = sp_basis(black_box(&sample.direction), black_box(&sample.normal));
            sink += pair.0.x + pair.1.y;
        }
    }
    report("sp_basis", ops, start.elapsed(), sink);

    // 1b. The same pair from the two unit vectors a tracer holds, which is what
    //     the sequential loop builds its basis from.
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let pair = sp_basis_of_unit(black_box(&sample.direction), black_box(&sample.normal));
            sink += pair.0.x + pair.1.y;
        }
    }
    report("sp_basis_of_unit", ops, start.elapsed(), sink);

    // 2. The interaction: the half of the step a scalar trace pays as well.
    let mut branched: Vec<Branch> = Vec::with_capacity(2);
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let ctx = sample.context();
            branched.clear();
            Refractive::default().interact(black_box(&ctx), &mut branched);
            sink += black_box(&branched).len() as f64;
        }
    }
    report("interact (Refractive)", ops, start.elapsed(), sink);

    // 3. The Fresnel amplitudes a coating answers with, on their own.
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let a = fresnel::amplitudes(black_box(sample.n1), black_box(sample.n2), black_box(sample.cos_i()));
            sink += a.rs.re + a.tp.re;
        }
    }
    report("fresnel::amplitudes", ops, start.elapsed(), sink);

    // 4. The amplitudes and the powers from one evaluation, which is what a bare
    //    interface carries on the branch.
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let (a, p) = fresnel::amplitudes_and_power(sample.n1, sample.n2, black_box(sample.cos_i()));
            sink += black_box(a).rs.re + black_box(p).ts;
        }
    }
    report("amplitudes_and_power", ops, start.elapsed(), sink);

    // 5. `branch_amplitudes`: the coating's amplitudes plus the renormalization.
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let ctx = sample.context();
            for branch in &sample.branches {
                let a = branch_amplitudes(black_box(&ctx), branch, sample.kind);
                sink += a.s.re + a.p.im + a.weight;
            }
        }
    }
    report("branch_amplitudes", ops, start.elapsed(), sink);

    // 5b. The same, with the result boxed away, to show what the `black_box`
    //     costs by itself.
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let ctx = sample.context();
            for branch in &sample.branches {
                let a = black_box(branch_amplitudes(black_box(&ctx), branch, sample.kind));
                sink += a.s.re + a.weight;
            }
        }
    }
    report("branch_amplitudes (boxed)", ops, start.elapsed(), sink);

    // 5a. The same call with the context already built outside the loop, so the
    //     `black_box` of the context is not part of the number.
    let contexts: Vec<Context<'_>> = samples.iter().map(|s| s.context()).collect();
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for (sample, ctx) in samples.iter().zip(&contexts) {
            let a = branch_amplitudes(ctx, &sample.branches[0], sample.kind);
            sink += a.s.re + a.p.im + a.weight;
        }
    }
    report("branch_amplitudes (ctx cached)", ops, start.elapsed(), sink);

    // 5b. The bare-interface path: the amplitudes come on the branch, so no
    //     coating is asked anything.
    let bare = samples.clone();
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &bare {
            let ctx = Context {
                direction: sample.direction,
                hit: &sample.hit,
                n1: sample.n1,
                n2: sample.n2,
                wavelength_nm: LAMBDA_NM,
                coating: None,
                answer: taffeta_core::interaction::Answer::Powers,
            };
            for branch in &sample.branches {
                let a = branch_amplitudes(&ctx, branch, sample.kind);
                sink += a.s.re + a.p.im + a.weight;
            }
        }
    }
    report("branch_amplitudes (no coating)", ops, start.elapsed(), sink);

    // 5c. The coating's amplitude door on its own, through the trait object.
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let c: &dyn Coating = &COATING;
            let a = c.amplitudes(sample.cos_i(), LAMBDA_NM, sample.n1, sample.n2, sample.hit.front_face);
            sink += a.map_or(0.0, |a| a.rs.re + a.tp.re);
        }
    }
    report("coating.amplitudes (dyn)", ops, start.elapsed(), sink);

    // 5d. The renormalization a branch amplitude applies to one channel.
    let (amplitude, power) = {
        let sample = &samples[3];
        let a = fresnel::amplitudes(sample.n1, sample.n2, sample.cos_i());
        (a.rs, a.rs.norm_sqr())
    };
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for _ in &samples {
            sink += normalize(black_box(amplitude), power).re;
        }
    }
    report("normalize (hypot)", ops, start.elapsed(), sink);
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for _ in &samples {
            sink += amplitude.norm_sqr().sqrt();
        }
    }
    report("norm_sqr().sqrt()", ops, start.elapsed(), sink);

    // 6. The branch's outgoing direction in world coordinates.
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let k = sample
                .frame
                .to_global_direction(black_box(sample.branches[0].direction));
            sink += k.x;
        }
    }
    report("to_global_direction", ops, start.elapsed(), sink);

    // 7. The branch's outgoing `p̂`.
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let p = p_out(black_box(&sample.pair_in.0), black_box(&sample.k_out), Side::Transmit);
            sink += p.x;
        }
    }
    report("p_out", ops, start.elapsed(), sink);

    // 7b. The same `p̂` from a direction that is already unit.
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let p = p_out_of_unit(black_box(&sample.pair_in.0), black_box(&sample.k_out), Side::Transmit);
            sink += p.x;
        }
    }
    report("p_out_of_unit", ops, start.elapsed(), sink);

    // 8. The 3×3 operator of one hit, from the pair the trace already holds.
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let m = sample
                .amplitudes
                .prt_with(black_box(&sample.pair_in), black_box(&sample.p_leave));
            sink += black_box(m)[(0, 0)].re + m[(2, 2)].im;
        }
    }
    report("prt_with (3x3 build)", ops, start.elapsed(), sink);

    // 9. The same build with the two zero channels left out, which is what a
    //    diagonal operator allows.
    let (a, d) = (Index::new(0.9, 0.1), Index::new(0.7, -0.2));
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let (s_hat, p_in) = sample.pair_in;
            let p_leave = sample.p_leave;
            let mut m = Matrix3::<Index>::zeros();
            for i in 0..3 {
                for j in 0..3 {
                    m[(i, j)] = a * (s_hat[i] * s_hat[j]) + d * (p_leave[i] * p_in[j]);
                }
            }
            sink += black_box(m)[(0, 0)].re + m[(2, 2)].im;
        }
    }
    report("prt diagonal (2 outers)", ops, start.elapsed(), sink);

    // 9b. The same build through the door the trace now uses for the step record.
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let m = sample.amplitudes.prt_diagonal_with(&sample.pair_in, &sample.p_leave);
            sink += black_box(m)[(0, 0)].re + m[(2, 2)].im;
        }
    }
    report("prt_diagonal_with", ops, start.elapsed(), sink);

    // 10. `P·E`: the field update the trace does today, from the stored matrix.
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let out = sample.matrix * black_box(field);
            sink += black_box(out)[0].re;
        }
    }
    report("matrix * field (3x3)", ops, start.elapsed(), sink);

    // 11. The same field update from the two amplitudes and the two axes: no
    //     matrix at all.
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let x = project(&sample.pair_in.0, &field);
            let y = project(&sample.pair_in.1, &field);
            let out =
                scaled(&sample.pair_in.0, sample.amplitudes.s * x) + scaled(&sample.p_leave, sample.amplitudes.p * y);
            sink += black_box(out)[0].re;
        }
    }
    report("fused field (no matrix)", ops, start.elapsed(), sink);

    // 11b. The same through the door the trace uses: the branch's own operator,
    //      applied to the field the step carried in.
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let out = sample.amplitudes.apply_with(&sample.pair_in, &sample.p_leave, &field);
            sink += black_box(out)[0].re;
        }
    }
    report("apply_with (fused)", ops, start.elapsed(), sink);

    // 12. The carried readout pair.
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let mut f = black_box(sample.beam);
            f.carry_through(black_box(&sample.pair_in), &sample.p_leave);
            sink += f.s().x + f.p().y;
        }
    }
    report("BeamFrame::carry_through", ops, start.elapsed(), sink);

    // 12b. The transport with the change of basis it applies, and the 2×2
    //      accumulation the trace keeps instead of a 3×3 product: the hit's own
    //      operator first, so that only the product against the accumulator is a
    //      serial step.
    let start = Instant::now();
    let mut sink = 0.0;
    let mut readout = [
        [Index::new(1.0, 0.0), Index::new(0.0, 0.0)],
        [Index::new(0.0, 0.0), Index::new(1.0, 0.0)],
    ];
    for _ in 0..PASSES {
        for sample in &samples {
            let mut f = sample.beam;
            let r = f.carry_with_basis(black_box(&sample.pair_in), &sample.p_leave);
            let k = operator_in_pair(&r, sample.amplitudes.s, sample.amplitudes.p);
            readout = multiply(&k, &readout);
            sink += black_box(readout)[0][0].re;
        }
    }
    report("carry + 2x2 accumulate", ops, start.elapsed(), sink);

    // 13. The accumulation product: `P_k · P_{k-1}` for one more surface.
    let identity = Matrix3::<Index>::identity();
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let acc = sample.matrix * black_box(identity);
            sink += black_box(acc)[(0, 0)].re;
        }
    }
    report("accumulation product (3x3)", ops, start.elapsed(), sink);

    // 14. The per-surface step record, pushed into a preallocated vector.
    let start = Instant::now();
    let mut sink = 0.0;
    let mut steps: Vec<PolarizedStep> = Vec::with_capacity(samples.len());
    for _ in 0..PASSES {
        steps.clear();
        for (index, sample) in samples.iter().enumerate() {
            steps.push(PolarizedStep {
                surface: index,
                kind: Some(sample.branches[0].kind),
                source: AmplitudeSource::Coating,
                amplitudes: Some((sample.amplitudes.s, sample.amplitudes.p)),
                power_before: 1.0,
                power_after: sample.direction.x,
            });
        }
        sink += steps.len() as f64;
    }
    report("steps.push", ops, start.elapsed(), sink);

    // 15. The power of the field, `|E|²`.
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let e = black_box(field);
            let _ = sample;
            sink += e.iter().map(|z| z.norm_sqr()).sum::<f64>();
        }
    }
    report("|E|^2", ops, start.elapsed(), sink);

    // 16. The readout of the accumulated matrix, once per ray rather than per
    //     surface: charged here per surface so it can be compared.
    let j = JonesMatrix::from_amplitudes(Index::new(0.9, 0.1), Index::new(0.7, -0.2));
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for _ in &samples {
            sink += black_box(j).diattenuation();
        }
    }
    report("(readout, for scale)", ops, start.elapsed(), sink);

    // 17. The two-state launch: what the trace does before the first surface.
    let start = Instant::now();
    let mut sink = 0.0;
    for _ in 0..PASSES {
        for sample in &samples {
            let f = state.to_field(black_box(&sample.pair_in.0), &sample.pair_in.1);
            sink += black_box(f)[0].re;
        }
    }
    report("(state.to_field, for scale)", ops, start.elapsed(), sink);
    Ok(())
}
