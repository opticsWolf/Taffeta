// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! What a coated hit costs, and how many times a coating is asked for it
//! (Phase H, H1).
//!
//! A coated hit used to ask its coating twice: once in the interaction, for the
//! powers that make the branch weights, and once in
//! [`branch_amplitudes`](taffeta_core::polarization::branch_amplitudes), for the
//! field. The counting coating in this file pins the count — one evaluation per
//! coated hit, polarized and scalar — and the `#[ignore]`d cost test below
//! prints what each door costs per hit on the same fixture.
//!
//! The fixture is a plate whose entrance face is a 50 mm sphere, so a fan of
//! parallel rays meets it over a range of incidence angles and the same rays
//! meet the plane exit face at their own angles: every hit is a different
//! coating query, which is what makes a per-hit average meaningful.

use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::{Duration, Instant};

use taffeta_coatings::{CoatingLut, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_core::coating::Coating;
use taffeta_core::fresnel::{Amplitudes, Index, Power};
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::Refractive;
use taffeta_core::material::{Constant, Material, Vacuum};
use taffeta_core::polarization::JonesVector;
use taffeta_core::types::Ray;
use taffeta_core::{Aperture, Surface, Vec3};
use taffeta_seq::analysis::PupilPattern;
use taffeta_seq::system::{ResolvedSystem, SeqSurface, SequentialSystem};
use taffeta_seq::{trace, trace_polarized};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// The helium d line, as everywhere else in this crate's reports.
const LAMBDA_NM: f64 = 587.5618;
/// The plate's glass, and the index of every ray inside it.
const N_GLASS: f64 = 1.52;

fn re(n: f64) -> Index {
    Index::new(n, 0.0)
}

/// One glass plate: a 50 mm spherical entrance face into the glass and a plane
/// exit face back into vacuum, 4 mm apart.
fn push_plate(system: &mut SequentialSystem, glass: &Arc<dyn Material>) {
    system.push(SeqSurface::new(
        Surface::new(
            Arc::new(Conic::sphere(50.0).expect("a sphere")),
            Arc::new(Refractive::default()),
        )
        .with_aperture(Aperture::circular(15.0)),
        Arc::clone(glass),
        4.0,
    ));
    system.push(SeqSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default())).with_aperture(Aperture::circular(15.0)),
        Arc::new(Vacuum),
        0.0,
    ));
}

/// Two plates in series. Only the spherical **entrance** faces are coated, and
/// both are met from their front side, so every coated hit is the same query —
/// air onto glass — that a table of the coating was built for; the plane exit
/// faces are the bare interface and stay that way.
fn plates() -> SequentialSystem {
    let glass: Arc<dyn Material> = Arc::new(Constant::real("glass", N_GLASS));
    let mut system = SequentialSystem::vacuum();
    push_plate(&mut system, &glass);
    push_plate(&mut system, &glass);
    system
}

/// The two plates with `coating` on their entrance faces.
fn coated_plates(coating: Arc<dyn Coating>) -> ResolvedSystem {
    let mut system = plates();
    for (index, row) in system.surfaces.iter_mut().enumerate() {
        if COATED.contains(&index) {
            row.surface.coating = Some(Arc::clone(&coating));
        }
    }
    system.resolve().expect("the plates resolve")
}

/// The fan: 127 parallel rays, their offsets the hexapolar pupil of radius
/// 5 mm, each launched from 5 mm in front of the plate.
fn fan() -> core::result::Result<Vec<Ray>, taffeta_core::Error> {
    PupilPattern::hexapolar(6)
        .points()
        .iter()
        .map(|p| Ray::new(Vec3::new(5.0 * p.px, 5.0 * p.py, -5.0), Vec3::z(), LAMBDA_NM, 1.0))
        .collect()
}

/// The surfaces of [`plates`] that carry a coating: the two spherical entrance
/// faces, whose indices in the resolved system are 0 and 2.
const COATED: [usize; 2] = [0, 2];

/// How many of a trace's records were refracting or reflecting hits on a coated
/// surface: the ones that have a coating to ask.
fn coated_hits(system: &ResolvedSystem, ray: &Ray) -> usize {
    trace::trace(system, ray)
        .expect("the scalar trace runs")
        .records
        .iter()
        .filter(|r| {
            COATED.contains(&r.index)
                && matches!(
                    r.kind,
                    Some(
                        taffeta_core::BranchKind::Refracted
                            | taffeta_core::BranchKind::Reflected
                            | taffeta_core::BranchKind::TotalInternalReflection
                    )
                )
        })
        .count()
}

/// A coating that counts what it was asked.
///
/// It answers through the fused door — one evaluation that returns the powers
/// and, when the trace says it will read them, the amplitudes — the way
/// `FresnelCoating`, `NavetteCoating` and `CoatingLut` all do. `evaluations` is
/// therefore "interface evaluations", and `amplitudes_asked` the hits that
/// needed a field.
#[derive(Debug, Default)]
struct CountingCoating {
    evaluations: AtomicUsize,
    amplitudes_asked: AtomicUsize,
}

impl CountingCoating {
    fn evaluations(&self) -> usize {
        self.evaluations.load(Ordering::Relaxed)
    }

    fn amplitudes_asked(&self) -> usize {
        self.amplitudes_asked.load(Ordering::Relaxed)
    }

    fn reset(&self) {
        self.evaluations.store(0, Ordering::Relaxed);
        self.amplitudes_asked.store(0, Ordering::Relaxed);
    }

    /// The powers and amplitudes of every hit, without looking at the ask.
    fn answer_now(&self) -> (Power, Amplitudes) {
        self.evaluations.fetch_add(1, Ordering::Relaxed);
        (
            Power {
                rs: 0.04,
                rp: 0.02,
                ts: 0.96,
                tp: 0.98,
            },
            Amplitudes {
                rs: re(0.2),
                rp: re(0.141_421_356_237_309_5),
                ts: re(0.979_795_918_482_902_6),
                tp: re(0.989_949_493_711_180_2),
                cos_t: re(1.0),
            },
        )
    }
}

impl Coating for CountingCoating {
    fn response(&self, _cos_i: f64, _wavelength_nm: f64, _n1: Index, _n2: Index, _front: bool) -> Power {
        self.answer_now().0
    }

    fn amplitudes(&self, _cos_i: f64, _wavelength_nm: f64, _n1: Index, _n2: Index, _front: bool) -> Option<Amplitudes> {
        self.amplitudes_asked.fetch_add(1, Ordering::Relaxed);
        Some(self.answer_now().1)
    }

    fn answer(
        &self,
        _cos_i: f64,
        _wavelength_nm: f64,
        _n1: Index,
        _n2: Index,
        _front: bool,
        out: &mut Option<Amplitudes>,
    ) -> Power {
        let (power, amplitudes) = self.answer_now();
        self.amplitudes_asked.fetch_add(1, Ordering::Relaxed);
        *out = Some(amplitudes);
        power
    }
}

#[test]
fn a_coated_hit_asks_the_coating_once() -> TestResult {
    // One evaluation per coated hit, in both modes: the scalar trace asks for
    // the powers alone (a LUT's second blend is not free), and the polarized one
    // gets the field out of the same evaluation instead of asking again.
    let rays = fan()?;
    let state = JonesVector::linear_45();
    let counting = Arc::new(CountingCoating::default());
    let system = coated_plates(Arc::clone(&counting) as Arc<dyn Coating>);
    let hits: usize = rays.iter().map(|ray| coated_hits(&system, ray)).sum();
    assert_eq!(hits, 2 * rays.len(), "two coated faces per ray");

    // The scalar traces of `coated_hits` above asked the coating once per hit
    // and never for a field.
    assert_eq!(counting.evaluations(), hits, "scalar: one evaluation per hit");
    assert_eq!(counting.amplitudes_asked(), 0, "scalar: no field asked for");

    counting.reset();
    for ray in &rays {
        let polarized = trace_polarized(&system, ray, &state)?;
        assert!(polarized.power() > 0.0);
    }
    assert_eq!(counting.evaluations(), hits, "polarized: one evaluation per hit");
    assert_eq!(
        counting.amplitudes_asked(),
        hits,
        "polarized: every hit carries a field"
    );
    Ok(())
}

/// A quarter-wave MgF2 antireflection film on the plate's glass, in three forms:
/// solved per query without a cache, solved with the sample cache, and looked up
/// in a table of the same stack.
struct Coatings {
    solved: Arc<NavetteCoating>,
    cached: Arc<NavetteCoating>,
    lut: Arc<CoatingLut>,
}

fn ar_coatings() -> core::result::Result<Coatings, Box<dyn std::error::Error>> {
    let mgf2: Arc<dyn Material> = Arc::new(Constant::real("MgF2", 1.38));
    let air: Arc<dyn Material> = Arc::new(Constant::real("air", 1.0));
    let glass: Arc<dyn Material> = Arc::new(Constant::real("glass", N_GLASS));
    let stack = LayerStack::quarter_wave_ar(550.0, mgf2.as_ref());
    let registry = MaterialRegistry::new().with(Arc::clone(&mgf2));
    let solved = NavetteCoating::new(stack.clone(), registry.clone()).with_cache_capacity(0);
    let cached = NavetteCoating::new(stack.clone(), registry);
    let lut = CoatingLut::builder(
        stack,
        MaterialRegistry::new().with(Arc::clone(&mgf2)),
        air.as_ref(),
        glass.as_ref(),
    )
    .build()?;
    Ok(Coatings {
        solved: Arc::new(solved),
        cached: Arc::new(cached),
        lut: Arc::new(lut),
    })
}

/// Nanoseconds per coated hit over `rounds` passes of the whole fan.
fn per_hit_ns(elapsed: Duration, rounds: u32, rays: usize) -> f64 {
    let hits = f64::from(rounds) * rays as f64 * 2.0;
    elapsed.as_secs_f64() * 1e9 / hits
}

/// The scalar trace of the whole fan, `rounds` times. Returns its throughput
/// sum so the loop cannot be optimized away.
fn time_scalar(system: &ResolvedSystem, rays: &[Ray], rounds: u32) -> (Duration, f64) {
    let start = Instant::now();
    let mut sum = 0.0;
    for _ in 0..rounds {
        for ray in rays {
            sum += trace::trace(system, ray).expect("the scalar trace runs").throughput;
        }
    }
    (start.elapsed(), sum)
}

/// The polarized trace of the whole fan, `rounds` times.
fn time_polarized(system: &ResolvedSystem, rays: &[Ray], rounds: u32, state: &JonesVector) -> (Duration, f64) {
    let start = Instant::now();
    let mut sum = 0.0;
    for _ in 0..rounds {
        for ray in rays {
            sum += trace_polarized(system, ray, state)
                .expect("the polarized trace runs")
                .power();
        }
    }
    (start.elapsed(), sum)
}

/// One coating in the table the cost test prints.
struct Line {
    name: &'static str,
    coating: Arc<dyn Coating>,
    rounds: u32,
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn the_cost_of_a_coated_hit() -> TestResult {
    // Both tracers, the same fixture, five coatings: the bare interface, a
    // quarter-wave film solved per query, the same film solved once per angle,
    // and the table of it. Per hit, so the numbers are comparable across
    // fixtures; the scalar column is the one that must not go up.
    let rays = fan()?;
    let state = JonesVector::linear_45();
    let ar = ar_coatings()?;
    let lines = [
        Line {
            name: "fresnel",
            coating: Arc::new(taffeta_core::coating::FresnelCoating),
            rounds: 40,
        },
        Line {
            name: "navette, no cache",
            coating: Arc::clone(&ar.solved) as Arc<dyn Coating>,
            rounds: 2,
        },
        Line {
            name: "navette, cache",
            coating: Arc::clone(&ar.cached) as Arc<dyn Coating>,
            rounds: 8,
        },
        Line {
            name: "LUT",
            coating: Arc::clone(&ar.lut) as Arc<dyn Coating>,
            rounds: 40,
        },
    ];

    println!("coated plates, {} rays, 2 coated hits each", rays.len());
    for line in &lines {
        let system = coated_plates(Arc::clone(&line.coating));
        let hits = f64::from(line.rounds) * rays.len() as f64 * 2.0;
        // Warm up first: the first pass pays for cold caches and lazy
        // initialization, which is not what a per-hit number means.
        let _ = time_scalar(&system, &rays, 1);
        let _ = time_polarized(&system, &rays, 1, &state);
        let (scalar, scalar_sum) = time_scalar(&system, &rays, line.rounds);
        let (polarized, polarized_sum) = time_polarized(&system, &rays, line.rounds, &state);
        println!(
            "  {:<17} scalar {:>8.1} ns/hit   polarized {:>8.1} ns/hit   {:.2}x   \
             ({hits:.0} hits per mode, Σ {scalar_sum:.6} / {polarized_sum:.6})",
            line.name,
            per_hit_ns(scalar, line.rounds, rays.len()),
            per_hit_ns(polarized, line.rounds, rays.len()),
            polarized.as_secs_f64() / scalar.as_secs_f64(),
        );
    }
    println!("LUT fallbacks: {}", ar.lut.fallbacks());

    // The doors on their own, over a sweep of angles: what one evaluation
    // costs, which is what the trace's per-hit figure is made of.
    println!("doors, 2000 calls each over cos θ 1.0 → 0.5:");
    for (name, coating) in [
        (
            "fresnel",
            Arc::new(taffeta_core::coating::FresnelCoating) as Arc<dyn Coating>,
        ),
        ("navette, no cache", Arc::clone(&ar.solved) as Arc<dyn Coating>),
        ("navette, cache", Arc::clone(&ar.cached) as Arc<dyn Coating>),
        ("LUT", Arc::clone(&ar.lut) as Arc<dyn Coating>),
    ] {
        time_doors(&*coating, name, 2000);
    }

    // The hits a counting coating sees are the interface hits, not the records:
    // the image plane is not an interface.
    let counting = Arc::new(CountingCoating::default());
    let system = coated_plates(Arc::clone(&counting) as Arc<dyn Coating>);
    let hits: usize = rays.iter().map(|ray| coated_hits(&system, ray)).sum();
    println!("coated hits per fan: {hits}");
    Ok(())
}

/// What the coating doors cost on their own, over a sweep of incidence cosines,
/// printed as nanoseconds per call: the two older doors, which a hit used to ask
/// one after the other, and the fused one it asks now.
fn time_doors(coating: &dyn Coating, name: &str, calls: usize) {
    let sweep = |i: usize| 1.0 - 0.5 * (i as f64 / calls as f64);
    // A warm pass first: a navette sample cache is part of what a trace sees
    // after its first pass, and a cold one would measure the solves instead.
    let mut warm = 0.0;
    for i in 0..calls {
        warm += coating.response(sweep(i), LAMBDA_NM, re(1.0), re(N_GLASS), true).rs;
    }
    let _ = warm;
    let measure = |label: &str, mut f: Box<dyn FnMut(f64) -> usize>| {
        let start = Instant::now();
        let mut sink = 0usize;
        for i in 0..calls {
            sink = sink.wrapping_add(f(sweep(i)));
        }
        let ns = start.elapsed().as_secs_f64() * 1e9 / calls as f64;
        println!("  {name:<20} {label:<12} {ns:>8.1} ns/call  ({sink})");
    };
    measure(
        "response",
        Box::new(|cos_i| {
            let p = coating.response(cos_i, LAMBDA_NM, re(1.0), re(N_GLASS), true);
            p.rs.to_bits() as usize
        }),
    );
    measure(
        "amplitudes",
        Box::new(|cos_i| {
            coating
                .amplitudes(cos_i, LAMBDA_NM, re(1.0), re(N_GLASS), true)
                .map_or(0, |a| a.rs.re.to_bits() as usize)
        }),
    );
    // The door a hit asks now, and the pair it used to ask: one fused evaluation
    // against `response` followed by `amplitudes`.
    measure(
        "answer",
        Box::new(|cos_i| {
            let mut given = None;
            let power = coating.answer(cos_i, LAMBDA_NM, re(1.0), re(N_GLASS), true, &mut given);
            let amplitude = given.map_or(0, |a| a.rs.re.to_bits() as usize);
            amplitude ^ power.rs.to_bits() as usize
        }),
    );
    measure(
        "response+amplitudes",
        Box::new(|cos_i| {
            let power = coating.response(cos_i, LAMBDA_NM, re(1.0), re(N_GLASS), true);
            let amplitude = coating
                .amplitudes(cos_i, LAMBDA_NM, re(1.0), re(N_GLASS), true)
                .map_or(0, |a| a.rs.re.to_bits() as usize);
            amplitude ^ power.rs.to_bits() as usize
        }),
    );
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn the_shape_of_a_coating_door() -> TestResult {
    // The A/B the bench protocol asks for, in one run and interleaved by
    // construction: the same hit answered by the two doors a hit has to choose
    // between.  then  is what a polarization trace used to
    // pay per coated hit;  is what it pays now. Both are reached through
    // the trait object the tracer really holds, because that is where the
    // difference lives — a returned  is 80 bytes and a vtable call
    // cannot be inlined around it.
    //
    // The interface is the bare one: 1.0 onto 1.52 at the angles of a 5 mm pupil
    // on a 50 mm sphere, the same range the fixture above meets.
    use taffeta_core::coating::FresnelCoating;
    let concrete = FresnelCoating;
    let coating: &dyn Coating = &concrete;
    let calls = 1_000_000_u32;
    let mut sink = 0.0;
    let cos_at = |i: u32| 1.0 - 0.0025 * (f64::from(i) / f64::from(calls));
    let mut time = |label: &str, f: &mut dyn FnMut(f64) -> f64| {
        let start = Instant::now();
        for i in 0..calls {
            sink += f(cos_at(i));
        }
        println!(
            "  {label:<28} {:>6.2} ns/call",
            start.elapsed().as_secs_f64() * 1e9 / f64::from(calls)
        );
    };
    time("response", &mut |cos_i| {
        coating.response(cos_i, LAMBDA_NM, re(1.0), re(N_GLASS), true).rs
    });
    time("amplitudes", &mut |cos_i| {
        coating
            .amplitudes(cos_i, LAMBDA_NM, re(1.0), re(N_GLASS), true)
            .map_or(0.0, |a| a.rs.re)
    });
    time("response then amplitudes", &mut |cos_i| {
        let power = coating.response(cos_i, LAMBDA_NM, re(1.0), re(N_GLASS), true);
        let amplitude = coating.amplitudes(cos_i, LAMBDA_NM, re(1.0), re(N_GLASS), true);
        power.rs + amplitude.map_or(0.0, |a| a.rs.re)
    });
    time("answer", &mut |cos_i| {
        let mut out = None;
        let power = coating.answer(cos_i, LAMBDA_NM, re(1.0), re(N_GLASS), true, &mut out);
        power.rs + out.map_or(0.0, |a| a.rs.re)
    });
    println!("  (1e6 calls, sink {sink:.3} — never zero, so nothing was folded away)");
    Ok(())
}
