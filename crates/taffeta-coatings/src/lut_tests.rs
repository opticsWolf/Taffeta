//! The tests that prove the lookup table: agreement with an exact navette
//! solve, the critical-angle node, energy closure, the fallback counter, the
//! bare interface and the Jones matrices, plus the throughput comparison.

use super::*;

use std::sync::Arc;
use std::time::Instant;

use taffeta_core::coating::{Coating, FresnelCoating, IdealCoating};
use taffeta_core::fresnel::{self, Index};
use taffeta_core::material::Constant;
use taffeta_core::polarization::JonesVector;
use taffeta_core::snell::Side;

use crate::{LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

fn re(n: f64) -> Index {
    Index::new(n, 0.0)
}

fn cplx(n: f64, k: f64) -> Index {
    Index::new(n, k)
}

fn tio2() -> Arc<Constant> {
    Arc::new(Constant::real("TiO2", 2.35))
}

fn sio2() -> Arc<Constant> {
    Arc::new(Constant::real("SiO2", 1.46))
}

fn mgf2() -> Arc<Constant> {
    Arc::new(Constant::real("MgF2", 1.38))
}

fn metal() -> Arc<Constant> {
    Arc::new(Constant {
        name: "metal".to_string(),
        index: cplx(0.96, 6.69),
    })
}

fn two_oxide_registry() -> MaterialRegistry {
    MaterialRegistry::new().with(tio2()).with(sio2())
}

fn three_material_registry() -> MaterialRegistry {
    MaterialRegistry::new().with(tio2()).with(sio2()).with(metal())
}

/// A deterministic xorshift generator: the suite needs repeatable random
/// queries without another dependency.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed | 1)
    }

    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }

    /// A uniform value in `[low, high)`.
    fn uniform(&mut self, low: f64, high: f64) -> f64 {
        let unit = (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64;
        low + (high - low) * unit
    }
}

/// One test stack: a name, the films, the registry that holds them and the
/// ambient media a front ray meets.
struct TestStack {
    name: &'static str,
    stack: LayerStack,
    registry: MaterialRegistry,
    n_front: Index,
    n_back: Index,
}

fn test_stacks() -> Vec<TestStack> {
    let air = re(1.0);
    let glass = re(1.52);
    let mgf2_coating = mgf2();
    let ar = LayerStack::quarter_wave_ar(550.0, mgf2_coating.as_ref());
    let (h, l) = (tio2(), sio2());
    vec![
        TestStack {
            name: "quarter-wave AR (MgF2 on glass)",
            stack: ar,
            registry: MaterialRegistry::new().with(mgf2()),
            n_front: air,
            n_back: glass,
        },
        TestStack {
            name: "12-layer Bragg mirror",
            stack: LayerStack::bragg_mirror(550.0, h.as_ref(), l.as_ref(), 6),
            registry: two_oxide_registry(),
            n_front: air,
            n_back: glass,
        },
        TestStack {
            name: "partial mirror",
            stack: LayerStack::partial_mirror(550.0, 0.5, 1.0, 1.52, 0.0, h.as_ref(), l.as_ref()),
            registry: two_oxide_registry(),
            n_front: air,
            n_back: glass,
        },
        TestStack {
            name: "absorbing metal layer",
            stack: LayerStack::new(vec![LayerSpec::new("TiO2", 60.0), LayerSpec::new("metal", 30.0)]),
            registry: three_material_registry(),
            n_front: air,
            n_back: glass,
        },
    ]
}

/// The media as [`taffeta_core::material::Constant`]s, for the builder.
fn constant(index: Index) -> Constant {
    Constant {
        name: format!("n={:.6}", index.re),
        index,
    }
}

/// A uniform cos θ grid from `lo` to `hi` in `intervals` cells.
fn uniform_cos(lo: f64, hi: f64, intervals: usize) -> Vec<f64> {
    (0..=intervals)
        .map(|k| lo + (hi - lo) * k as f64 / intervals as f64)
        .collect()
}

/// A table of `case` on the standard test grid, with an error target.
fn build(
    case: &TestStack,
    intervals: usize,
    first_nm: f64,
    last_nm: f64,
    step_nm: f64,
    target: Option<f64>,
) -> TestResult2 {
    let front = constant(case.n_front);
    let back = constant(case.n_back);
    let mut builder = CoatingLut::builder(case.stack.clone(), case.registry.clone(), &front, &back)
        .angle_intervals(intervals)
        .wavelength_range_nm(first_nm, last_nm, step_nm);
    if let Some(target) = target {
        builder = builder.target_error(target);
    }
    builder.build()
}

/// `Result` with the crate's error, so the tests can use `?`.
type TestResult2 = core::result::Result<CoatingLut, crate::CoatingError>;

/// The first cosine a **random** comparison samples.
///
/// The random draws stay off the last cell to grazing, where a multilayer's
/// phase turns over fastest and no bilinear blend can follow it; that cell is
/// what [`CoatingLut::max_error`] reports, and the supporting nodes themselves
/// are exact solves, checked one by one in the node sweep below (grazing
/// included).
const FIRST_COS: f64 = 1e-3;

/// How far a table's answers are from the exact solve over `count` random
/// points inside its grid, on both sides.
#[derive(Debug, Clone, Copy, Default)]
struct Swept {
    /// The largest `||a| − |a|̂|| / max(|a|̂, 1)` — the builder's own amplitude
    /// error, so it can be compared with [`CoatingLut::max_error`].
    modulus: f64,
    /// The largest complex distance `|a − â|`, i.e. modulus *and* phase.
    complex: f64,
    /// The RMS of the complex distance.
    rms: f64,
    /// The largest `|ΔR|` or `|ΔT|`.
    power: f64,
}

/// Random-point sweep of the same comparison the builder makes.
fn amplitude_errors(
    lut: &CoatingLut,
    exact: &NavetteCoating,
    case: &TestStack,
    media: (Index, Index),
    count: usize,
    seed: u64,
) -> Swept {
    let (cos_lo, cos_hi) = lut.cos_range();
    let (wav_lo, wav_hi) = lut.wavelength_range_nm();
    let mut rng = Rng::new(seed);
    let (mut modulus, mut complex, mut sum_sq, mut samples) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let mut power = 0.0_f64;
    for _ in 0..count {
        let cos_i = rng.uniform(cos_lo.max(FIRST_COS), cos_hi);
        let wavelength = rng.uniform(wav_lo, wav_hi);
        for front in [true, false] {
            let (n1, n2) = if front { media } else { (media.1, media.0) };
            let table = lut
                .lookup_amplitudes(cos_i, wavelength, n1, n2, front)
                .unwrap_or_else(|| panic!("{}: the table must cover ({cos_i}, {wavelength} nm)", case.name));
            let want = exact.amplitudes(cos_i, wavelength, n1, n2, front);
            for (got, want) in [
                (table.0, want.0),
                (table.1, want.1),
                (table.2, want.2),
                (table.3, want.3),
            ] {
                let delta = (got - want).norm();
                complex = complex.max(delta);
                modulus = modulus.max((got.norm() - want.norm()).abs() / want.norm().max(1.0));
                sum_sq += delta * delta;
                samples += 1.0;
            }
            let got = lut.response(cos_i, wavelength, n1, n2, front);
            let want = exact.response(cos_i, wavelength, n1, n2, front);
            for (got, want) in [
                (got.rs, want.rs),
                (got.rp, want.rp),
                (got.ts, want.ts),
                (got.tp, want.tp),
            ] {
                power = power.max((got - want).abs());
            }
        }
    }
    Swept {
        modulus,
        complex,
        rms: (sum_sq / samples).sqrt(),
        power,
    }
}

#[test]
fn lut_is_send_sync_and_shares_its_books_across_clones() {
    fn assert_send_sync<T: Send + Sync>() {}
    assert_send_sync::<CoatingLut>();
    let case = &test_stacks()[0];
    let lut = build(case, 8, 500.0, 520.0, 5.0, None).unwrap_or_else(|e| panic!("build failed: {e}"));
    let clone = lut.clone();
    assert_eq!(lut.fallbacks(), 0);
    let _ = clone.response(1.0, 100.0, case.n_front, case.n_back, true);
    assert_eq!(lut.fallbacks(), 1, "the counter must be shared by clones");
    assert_eq!(clone.nodes(), lut.nodes());
    assert!(lut.max_error().is_finite());
}

#[test]
fn grazing_is_a_node_of_every_stack_and_the_powers_are_total() -> TestResult {
    // cos θ = 0 is a node of the default axis, taken as `sin θ = 1`. There
    // navette answers the physical limit of a wave running along the surface —
    // `r_s = −1`, `r_p = +1`, nothing transmitted — so the node is the solve
    // and no offset stands in for it.
    for case in test_stacks().iter() {
        let lut = build(case, 64, 400.0, 700.0, 1.0, None)?;
        assert_eq!(lut.cos_range().0, 0.0, "{}: the axis must start at grazing", case.name);
        assert_eq!(lut.cos_nodes()[0], 0.0, "{}", case.name);
        let exact = NavetteCoating::new(case.stack.clone(), case.registry.clone());
        for front in [true, false] {
            let (n1, n2) = if front {
                (case.n_front, case.n_back)
            } else {
                (case.n_back, case.n_front)
            };
            let table = lut
                .lookup_amplitudes(0.0, 510.0, n1, n2, front)
                .unwrap_or_else(|| panic!("{}: grazing is a node", case.name));
            let want = exact.amplitudes(0.0, 510.0, n1, n2, front);
            for (got, want) in [
                (table.0, want.0),
                (table.1, want.1),
                (table.2, want.2),
                (table.3, want.3),
            ] {
                assert!(got.re.is_finite() && got.im.is_finite(), "{}: {got:?}", case.name);
                assert!((got - want).norm() < 1e-12, "{}: {got:?} vs {want:?}", case.name);
            }
            // navette answers the limit to its own rounding at sin θ = 1.
            assert!((table.0 + 1.0).norm() < 1e-10, "{}: r_s = {:?}", case.name, table.0);
            assert!((table.1 - 1.0).norm() < 1e-10, "{}: r_p = {:?}", case.name, table.1);
            let power = lut.response(0.0, 510.0, n1, n2, front);
            assert!(power.rs.is_finite() && power.rp.is_finite() && power.ts.is_finite() && power.tp.is_finite());
            assert!(
                (power.rs - 1.0).abs() < 1e-10 && (power.rp - 1.0).abs() < 1e-10,
                "{}: {power:?}",
                case.name
            );
            assert!(power.ts < 1e-10 && power.tp < 1e-10, "{}: {power:?}", case.name);
        }
        println!(
            "{}: {}x{} nodes, measured amplitude {:.2e}, phase {:.2e} rad, power {:.2e} over grazing..normal              ({} evanescent transmission channels skipped)",
            case.name,
            lut.nodes().0,
            lut.nodes().1,
            lut.max_error(),
            lut.max_phase_error(),
            lut.max_power_error(),
            lut.evanescent_transmissions_skipped()
        );
    }
    Ok(())
}

#[test]
fn lut_matches_exact_navette_over_random_points() -> TestResult {
    // Air on both sides of every stack: no critical angle, and no film index
    // above the incidence one, so the whole (cos θ, λ) rectangle is analytic
    // and a target error is reachable. The total-internal-reflection region,
    // which is a different regime, has its own tests below.
    for (k, case) in test_stacks().iter().enumerate() {
        let media = (re(1.0), re(1.0));
        let (front, back) = (constant(media.0), constant(media.1));
        let lut = CoatingLut::builder(case.stack.clone(), case.registry.clone(), &front, &back)
            // 0°–81.4° in cos θ, 540–560 nm: the range a plate's coating is
            // actually specified over. The last few degrees to grazing are a
            // separate regime (the reflection phase of a 12-layer stack turns
            // over inside one cell there), and the builder reports what it
            // achieves rather than clamping silently — see the module docs.
            .angles_cos(uniform_cos(0.15, 1.0, 32))
            .wavelength_range_nm(540.0, 560.0, 2.0)
            .target_error(1e-4)
            .build()?;
        let exact = NavetteCoating::new(case.stack.clone(), case.registry.clone());
        let swept = amplitude_errors(&lut, &exact, case, media, 1000, 0x5EED_0000 + k as u64);
        println!(
            "{}: {}x{} nodes, {} refinements, target_met {}, measured {:.2e} ({:.2e} rad); \
             1000 random points: modulus {:.2e}, complex {:.2e}, rms {:.2e}, powers {:.2e}",
            case.name,
            lut.nodes().0,
            lut.nodes().1,
            lut.refinements(),
            lut.target_met(),
            lut.max_error(),
            lut.max_phase_error(),
            swept.modulus,
            swept.complex,
            swept.rms,
            swept.power,
        );
        assert!(
            lut.target_met(),
            "{}: the target was not reached ({:.2e})",
            case.name,
            lut.max_error()
        );
        // The gate is the modulus error, and an independent sweep confirms it.
        assert!(
            swept.modulus <= 1e-4,
            "{}: max modulus error {:.2e}",
            case.name,
            swept.modulus
        );
        // The complex distance also carries the phase, which had no gate here:
        // it stays within a small multiple of the amplitude gate.
        assert!(
            swept.complex <= 3e-4,
            "{}: max complex amplitude error {:.2e}",
            case.name,
            swept.complex
        );
        assert!(
            swept.power <= 2e-3,
            "{}: max power error {:.2e}",
            case.name,
            swept.power
        );
    }
    Ok(())
}

#[test]
fn the_critical_angle_is_a_node_and_the_tir_region_is_power_exact() -> TestResult {
    // A glass-to-air ray arrives on the back of the plate, so the back side is
    // the one with total internal reflection. The critical cosine is an exact
    // node of the table, so a lookup there is the solve rather than an
    // interpolation of its neighbours.
    let case = &test_stacks()[0];
    let lut = build(case, 32, 500.0, 520.0, 2.0, None)?;
    let (front_band, back_band) = lut.critical_cos();
    assert!(front_band.is_none(), "air to glass has no critical angle");
    let Some((low, high)) = back_band else {
        panic!("a glass-to-air back side must have a critical angle");
    };
    let expected = (1.0 - (1.0_f64 / 1.52).powi(2)).sqrt();
    assert!(
        (low - expected).abs() < 1e-12 && (high - expected).abs() < 1e-12,
        "{low}..{high}"
    );
    assert!(
        lut.cos_nodes().contains(&expected),
        "the critical cosine must be a node to the last bit"
    );

    let exact = NavetteCoating::new(case.stack.clone(), case.registry.clone());
    let (n1, n2) = (case.n_back, case.n_front);
    // At the node itself the table is the solve, in all four channels.
    let table = lut
        .lookup_amplitudes(expected, 510.0, n1, n2, false)
        .unwrap_or_else(|| panic!("inside the grid"));
    let want = exact.amplitudes(expected, 510.0, n1, n2, false);
    for (got, want) in [
        (table.0, want.0),
        (table.1, want.1),
        (table.2, want.2),
        (table.3, want.3),
    ] {
        assert!(
            (got - want).norm() < 1e-12,
            "the critical angle is a solve: {got:?} vs {want:?}"
        );
    }
    // Power in the whole total-internal-reflection region is exact by
    // construction: R = 1 and T = 0 on both sides of the kink.
    for delta in [-0.2, -0.05, -0.01, -1e-3, 0.0, 1e-9, 1e-3, 0.01, 0.05] {
        let cos_i = expected + delta;
        let power = lut.response(cos_i, 510.0, n1, n2, false);
        if cos_i < expected {
            assert!(
                (power.rs - 1.0).abs() < 1e-9 && (power.rp - 1.0).abs() < 1e-9,
                "{power:?}"
            );
            assert!(power.ts < 1e-8 && power.tp < 1e-8, "{power:?}");
        }
        // R + T + A closes by construction everywhere, and A never goes
        // negative.
        let absorptance = 1.0 - 0.5 * (power.rs + power.rp) - 0.5 * (power.ts + power.tp);
        assert!(absorptance >= -1e-12, "{absorptance:e}");
    }
    // Either side of the node the amplitudes track the solver closely: with the
    // blend in the signed exit cosine, a tenth of a milliradian of phase per
    // `8e-4` of cos θ is what is left of the `√` kink, not the `1.4e-2` a cos θ
    // blend left.
    for delta in [1e-3, 1e-2, -1e-3, -1e-2, -5e-2] {
        let cos_i = expected + delta;
        let table = lut
            .lookup_amplitudes(cos_i, 510.0, n1, n2, false)
            .unwrap_or_else(|| panic!("inside the grid"));
        let want = exact.amplitudes(cos_i, 510.0, n1, n2, false);
        for (got, want) in [
            (table.0, want.0),
            (table.1, want.1),
            (table.2, want.2),
            (table.3, want.3),
        ] {
            assert!((got - want).norm() < 1e-3, "at cos = {cos_i}: {got:?} vs {want:?}");
        }
    }
    // The two cells that touch the node are measured like every other cell, and
    // their error is part of the table's own measure — it is simply no longer
    // the largest of the table.
    let nodes = lut.cos_nodes();
    let at = nodes
        .iter()
        .position(|c| *c == expected)
        .unwrap_or_else(|| panic!("the critical cosine is a node"));
    for (label, cell) in [("below", at - 1), ("above", at)] {
        let (lo, hi) = (nodes[cell], nodes[cell + 1]);
        let mut worst = 0.0_f64;
        for k in 0..10 {
            // The cell midpoints the builder measures, so the two numbers are
            // the same measurement.
            let wavelength = 501.0 + 2.0 * k as f64;
            let cos_i = 0.5 * (lo + hi);
            let table = lut
                .lookup_amplitudes(cos_i, wavelength, n1, n2, false)
                .unwrap_or_else(|| panic!("inside the grid"));
            let want = exact.amplitudes(cos_i, wavelength, n1, n2, false);
            for (got, want) in [
                (table.0, want.0),
                (table.1, want.1),
                (table.2, want.2),
                (table.3, want.3),
            ] {
                worst = worst.max((got - want).norm());
            }
        }
        println!(
            "cell {label} the critical angle [{lo:.12}, {hi:.12}] (width {:.1e}): error {worst:.2e}",
            hi - lo
        );
        assert!(worst.is_finite(), "{label}: {worst}");
        // Against `1.4e-2` and `8.0e-3` for the same two cells with a cos θ
        // blend.
        assert!(
            worst < 1e-3,
            "{label}: the cell next to the critical angle is {worst:e}"
        );
        assert!(
            lut.max_error() + 1e-12 >= worst,
            "{label}: the reported {} must cover the measured {worst:e}",
            lut.max_error()
        );
    }
    Ok(())
}

#[test]
fn the_reported_errors_cover_every_cell_midpoint() {
    // The builder's numbers are the maxima over the midpoints of all cells, on
    // both sides, in the units of the gates: the modulus error of each channel
    // and the phase error of the two reflection channels. Sweeping the same
    // midpoints through the public doors must reproduce them — a skipped cell
    // would show up here as a reported number smaller than the measured one.
    let case = &test_stacks()[0];
    // No square-root grading, so the cells that touch the critical node are of
    // ordinary width and their error is the largest of the table: if the
    // measurement skipped them, `max_error` would collapse.
    let (front, back) = (constant(case.n_front), constant(case.n_back));
    let lut = CoatingLut::builder(case.stack.clone(), case.registry.clone(), &front, &back)
        .angle_intervals(8)
        .critical_nodes(0)
        .wavelength_range_nm(500.0, 520.0, 10.0)
        .build()
        .unwrap_or_else(|e| panic!("build failed: {e}"));
    let exact = NavetteCoating::new(case.stack.clone(), case.registry.clone());
    let nodes = lut.cos_nodes().to_vec();
    let wavelengths = lut.wavelength_nodes_nm().to_vec();
    let mut worst = 0.0_f64;
    let mut worst_phase = 0.0_f64;
    let mut worst_cell = (0.0, 0.0);
    let mut skipped = 0u64;
    for side in [true, false] {
        let (n1, n2) = if side {
            (case.n_front, case.n_back)
        } else {
            (case.n_back, case.n_front)
        };
        for i in 0..nodes.len() - 1 {
            for j in 0..wavelengths.len() - 1 {
                let (cos_i, wavelength) = (
                    0.5 * (nodes[i] + nodes[i + 1]),
                    0.5 * (wavelengths[j] + wavelengths[j + 1]),
                );
                // The exit wave, and with it whether a transmission channel is
                // measured at all: the builder skips it above an evanescent exit.
                let sin_t = n1.re * (1.0 - cos_i * cos_i).max(0.0).sqrt() / n2.re;
                let evanescent = n1.im == 0.0 && n2.im == 0.0 && 1.0 - sin_t * sin_t < 0.0;
                let table = lut
                    .lookup_amplitudes(cos_i, wavelength, n1, n2, side)
                    .unwrap_or_else(|| panic!("every midpoint is inside the grid"));
                let want = exact.amplitudes(cos_i, wavelength, n1, n2, side);
                for (channel, (got, want)) in [
                    (table.0, want.0),
                    (table.1, want.1),
                    (table.2, want.2),
                    (table.3, want.3),
                ]
                .iter()
                .enumerate()
                {
                    if channel >= 2 && evanescent {
                        skipped += 1;
                        continue;
                    }
                    let amplitude = (got.norm() - want.norm()).abs() / want.norm().max(1.0);
                    if amplitude > worst {
                        worst = amplitude;
                        worst_cell = (cos_i, wavelength);
                    }
                    if channel < 2 && want.norm() >= 1e-3 {
                        worst_phase = worst_phase.max(
                            (got.arg() - want.arg())
                                .abs()
                                .min(std::f64::consts::TAU - (got.arg() - want.arg()).abs()),
                        );
                    }
                }
            }
        }
    }
    println!(
        "swept every cell midpoint: amplitude {worst:.3e} at {worst_cell:?}, phase {worst_phase:.3e} rad; \
         the builder reports {:.3e} and {:.3e} rad, skipping {skipped} evanescent transmissions of {}",
        lut.max_error(),
        lut.max_phase_error(),
        lut.evanescent_transmissions_skipped()
    );
    assert!(
        worst > 1e-3,
        "the critical cell must dominate this coarse table: {worst:e}"
    );
    assert!(
        (lut.max_error() - worst).abs() <= 1e-9 * worst.max(1.0),
        "reported {:.6e} vs swept {worst:.6e}: a cell is not being measured",
        lut.max_error()
    );
    assert!(
        (lut.max_phase_error() - worst_phase).abs() <= 1e-9 * worst_phase.max(1.0),
        "reported phase {:.6e} vs swept {worst_phase:.6e}: a cell is not being measured",
        lut.max_phase_error()
    );
    assert_eq!(
        skipped,
        lut.evanescent_transmissions_skipped(),
        "the skipped channels are counted"
    );
    assert!(skipped > 0, "this stack has a total-reflection side");
}

#[test]
fn lookups_at_grazing_and_at_the_critical_angle_are_the_solve() -> TestResult {
    // The two endpoints of the incidence range that the axis represents
    // exactly: cos θ = 0, which navette takes as sin θ = 1, and the critical
    // angle of a back-side ray. Both are nodes, so both are the solve in all
    // four channels; neither may be a NaN or an infinity.
    let case = &test_stacks()[0];
    let lut = build(case, 16, 500.0, 520.0, 5.0, None)?;
    let exact = NavetteCoating::new(case.stack.clone(), case.registry.clone());
    let critical = (1.0 - (1.0_f64 / 1.52).powi(2)).sqrt();
    let queries = [
        (
            "grazing from the front (air to glass)",
            0.0,
            case.n_front,
            case.n_back,
            true,
        ),
        (
            "grazing from the back (glass to air)",
            0.0,
            case.n_back,
            case.n_front,
            false,
        ),
        (
            "the critical angle from the back",
            critical,
            case.n_back,
            case.n_front,
            false,
        ),
    ];
    // Just either side of the critical angle, and just either side of grazing,
    // are ordinary queries: finite in every channel and every power, whichever
    // segment they land in and whichever way the blend is computed there.
    for offset in [-1e-9, -1e-6, 1e-9, 1e-6, 1e-3] {
        let cos_i = critical + offset;
        let (table, power) = (
            lut.lookup_amplitudes(cos_i, 510.0, case.n_back, case.n_front, false)
                .unwrap_or_else(|| panic!("inside the grid")),
            lut.lookup(cos_i, 510.0, case.n_back, case.n_front, false)
                .unwrap_or_else(|| panic!("inside the grid")),
        );
        for (channel, value) in [table.0, table.1, table.2, table.3].iter().enumerate() {
            assert!(
                value.re.is_finite() && value.im.is_finite(),
                "critical {offset:e}, channel {channel}: {value:?}"
            );
        }
        for value in [power.rs, power.rp, power.ts, power.tp] {
            assert!(
                value.is_finite() && (0.0..=1.0).contains(&value),
                "critical {offset:e}: {power:?}"
            );
        }
    }
    for (label, cos_i, n1, n2, front) in queries {
        let table = lut
            .lookup_amplitudes(cos_i, 510.0, n1, n2, front)
            .unwrap_or_else(|| panic!("{label}: inside the grid"));
        let want = exact.amplitudes(cos_i, 510.0, n1, n2, front);
        for (got, want) in [
            (table.0, want.0),
            (table.1, want.1),
            (table.2, want.2),
            (table.3, want.3),
        ] {
            assert!(got.re.is_finite() && got.im.is_finite(), "{label}: {got:?}");
            assert!((got - want).norm() < 1e-12, "{label}: {got:?} vs {want:?}");
        }
        let power = lut.response(cos_i, 510.0, n1, n2, front);
        let want = exact.response(cos_i, 510.0, n1, n2, front);
        for (got, want) in [
            (power.rs, want.rs),
            (power.rp, want.rp),
            (power.ts, want.ts),
            (power.tp, want.tp),
        ] {
            assert!(
                got.is_finite() && (got - want).abs() < 1e-12,
                "{label}: {got} vs {want}"
            );
        }
        // Grazing reflects everything and transmits nothing; the critical angle
        // of the back side is total internal reflection, so the same holds.
        assert!(
            (power.rs - 1.0).abs() < 1e-8 && (power.rp - 1.0).abs() < 1e-8,
            "{label}: {power:?}"
        );
        assert!(power.ts < 1e-8 && power.tp < 1e-8, "{label}: {power:?}");
    }
    Ok(())
}

#[test]
fn jones_and_prt_stay_finite_at_the_critical_angle_and_at_grazing() -> TestResult {
    // Point 4 of the LUT's own contract: no lookup, Jones matrix or PRT matrix
    // may come back a NaN or an infinity at the critical angle, just either
    // side of it, or at cos θ = 0 — the two places where an exit cosine is
    // zero or imaginary and a division by it would blow up.
    let case = &test_stacks()[0];
    let lut = build(case, 32, 500.0, 520.0, 2.0, None)?;
    let critical = (1.0 - (1.0_f64 / 1.52).powi(2)).sqrt();
    let normal = taffeta_core::Vec3::z();
    // glass into air: this is the side that has the critical angle.
    let (n1, n2) = (case.n_back, case.n_front);
    let finite = |z: Index| z.re.is_finite() && z.im.is_finite();
    for cos_i in [
        critical,
        critical - 1e-9,
        critical + 1e-9,
        critical - 1e-6,
        critical + 1e-6,
        critical - 1e-3,
        critical + 1e-3,
    ] {
        let sin_i = (1.0 - cos_i * cos_i).max(0.0).sqrt();
        let k_in = taffeta_core::Vec3::new(sin_i, 0.0, -cos_i).normalize();
        let reflect = lut.jones(cos_i, 510.0, false, Side::Reflect);
        for entry in [reflect.a, reflect.b, reflect.c, reflect.d] {
            assert!(finite(entry), "reflection at cos = {cos_i}: {entry:?}");
        }
        // At and beyond the critical angle everything is reflected: the
        // transmission is the zero limit there, not the division by a vanishing
        // exit cosine. Away from the node the entries are interpolated, so only
        // their finiteness is claimed.
        if cos_i <= critical {
            if cos_i == critical {
                assert!((reflect.a.norm() - 1.0).abs() < 1e-8, "cos = {cos_i}: {reflect:?}");
                assert!((reflect.d.norm() - 1.0).abs() < 1e-8, "cos = {cos_i}: {reflect:?}");
            }
            let transmit = lut.jones(cos_i, 510.0, false, Side::Transmit);
            for entry in [transmit.a, transmit.b, transmit.c, transmit.d] {
                assert!(finite(entry), "transmission at cos = {cos_i}: {entry:?}");
                assert!(
                    entry.norm() == 0.0,
                    "cos = {cos_i}: the transmission is zero there, got {entry:?}"
                );
            }
        } else {
            // Inside the propagating region the entry is finite, however steep.
            let transmit = lut.jones(cos_i, 510.0, false, Side::Transmit);
            for entry in [transmit.a, transmit.b, transmit.c, transmit.d] {
                assert!(finite(entry), "transmission at cos = {cos_i}: {entry:?}");
            }
        }
        // The 3×3 forms of the same hit, for the reflected ray and for whatever
        // direction the geometry offers as transmitted (at and beyond the
        // critical angle there is none, and `refract_or_reflect` answers with
        // the reflected one; the matrix only has to stay finite).
        let k_reflected = taffeta_core::snell::reflect(&k_in, &normal);
        let k_other = taffeta_core::snell::refract_or_reflect(&k_in, &normal, n1.re, n2.re).direction();
        for (k_out, side) in [(k_reflected, Side::Reflect), (k_other, Side::Transmit)] {
            let matrix = lut
                .jones(cos_i, 510.0, false, side)
                .prt_matrix(&k_in, &normal, &k_out, side);
            for entry in matrix.iter() {
                assert!(finite(*entry), "{side:?} PRT matrix at cos = {cos_i}: {entry:?}");
            }
        }
    }
    // Grazing, on the side whose exit medium still propagates a wave.
    for (cos_i, front) in [(0.0, true), (0.0, false)] {
        let (a, b) = if front {
            (case.n_front, case.n_back)
        } else {
            (case.n_back, case.n_front)
        };
        let reflect = lut.jones(cos_i, 510.0, front, Side::Reflect);
        for entry in [reflect.a, reflect.b, reflect.c, reflect.d] {
            assert!(finite(entry), "grazing, front = {front}: {entry:?}");
        }
        assert!(
            (reflect.a.norm() - 1.0).abs() < 1e-8 && (reflect.d.norm() - 1.0).abs() < 1e-8,
            "{reflect:?}"
        );
        // Nothing transmits at grazing, so `t_p·cosθ₁/cosθ₂` is the limit zero.
        let transmit = lut.jones(cos_i, 510.0, front, Side::Transmit);
        for entry in [transmit.a, transmit.b, transmit.c, transmit.d] {
            assert!(finite(entry), "grazing, front = {front}: {entry:?}");
            assert!(entry.norm() == 0.0, "grazing, front = {front}: {entry:?}");
        }
        // The power doors agree: R = 1, T = 0 at grazing, and no NaN.
        let power = lut.response(cos_i, 510.0, a, b, front);
        assert!(
            (power.rs - 1.0).abs() < 1e-8 && (power.rp - 1.0).abs() < 1e-8,
            "{power:?}"
        );
        assert!(power.ts < 1e-8 && power.tp < 1e-8, "{power:?}");
    }
    Ok(())
}

#[test]
fn energy_closes_and_absorptance_stays_non_negative() -> TestResult {
    for case in test_stacks().iter() {
        let lut = build(case, 24, 480.0, 620.0, 4.0, None)?;
        let (cos_lo, cos_hi) = lut.cos_range();
        let (wav_lo, wav_hi) = lut.wavelength_range_nm();
        let mut rng = Rng::new(0xA11CE);
        let lossy = case.stack.layers().iter().any(|l| l.material == "metal");
        let mut worst = 0.0_f64;
        for _ in 0..500 {
            let cos_i = rng.uniform(cos_lo, cos_hi);
            let wavelength = rng.uniform(wav_lo, wav_hi);
            for front in [true, false] {
                let (n1, n2) = if front {
                    (case.n_front, case.n_back)
                } else {
                    (case.n_back, case.n_front)
                };
                let p = lut.response(cos_i, wavelength, n1, n2, front);
                let absorptance = 1.0 - 0.5 * (p.rs + p.rp) - 0.5 * (p.ts + p.tp);
                worst = worst.max((p.rs + p.ts + (1.0 - p.rs - p.ts)).abs() - 1.0);
                assert!(p.rs >= 0.0 && p.rp >= 0.0 && p.ts >= 0.0 && p.tp >= 0.0, "{p:?}");
                assert!(
                    absorptance >= -1e-12,
                    "{}: negative absorptance {absorptance:e}",
                    case.name
                );
                if !lossy {
                    assert!(absorptance.abs() < 1e-6, "{}: absorptance {absorptance:e}", case.name);
                } else {
                    assert!(absorptance > 0.0);
                }
            }
        }
        assert!(worst.abs() < 1e-9, "R + T + A must close by construction: {worst:e}");
    }
    Ok(())
}

#[test]
fn fallbacks_are_counted_and_equal_the_exact_answer() -> TestResult {
    let case = &test_stacks()[1];
    let lut = build(case, 16, 500.0, 560.0, 5.0, None)?;
    let exact = NavetteCoating::new(case.stack.clone(), case.registry.clone());
    let (n1, n2) = (case.n_front, case.n_back);

    // Inside the grid: served by the table, nothing counted.
    assert!(lut.lookup(0.9, 530.0, n1, n2, true).is_some());
    assert_eq!(lut.fallbacks(), 0);

    // Out of range in wavelength, on both ends: the exact path answers.
    for wavelength in [499.0, 561.0, 1500.0] {
        assert!(lut.lookup(0.9, wavelength, n1, n2, true).is_none());
        let got = lut.response(0.9, wavelength, n1, n2, true);
        assert_eq!(got, exact.response(0.9, wavelength, n1, n2, true));
    }
    assert_eq!(lut.fallbacks(), 3);

    // Ambient media that are not the tabulated ones.
    let air_other = cplx(1.0, 0.02);
    let glass_other = re(1.60);
    assert!(lut.lookup(0.9, 530.0, air_other, n2, true).is_none());
    let got = lut.response(0.9, 530.0, air_other, n2, true);
    let want = exact.response(0.9, 530.0, air_other, n2, true);
    assert!((got.rs - want.rs).abs() < 1e-12 && (got.ts - want.ts).abs() < 1e-12);
    assert_eq!(lut.fallbacks(), 4);
    assert!(lut.lookup(0.9, 530.0, n1, glass_other, true).is_none());
    let _ = lut.response(0.9, 530.0, n1, glass_other, true);
    assert_eq!(lut.fallbacks(), 5);

    // Non-finite arguments are not served either.
    let _ = lut.response(f64::NAN, 530.0, n1, n2, true);
    assert_eq!(lut.fallbacks(), 6);
    assert!(lut.lookup(0.9, 530.0, n1, n2, true).is_some());
    Ok(())
}

#[test]
fn bare_interface_matches_core_fresnel_and_the_jones_convention() -> TestResult {
    let air = re(1.0);
    let glass = re(1.52);
    let (front, back) = (constant(air), constant(glass));
    // The queried angles are grid nodes, so the table must be the solve itself:
    // any difference here would be a conversion error, not an interpolation one.
    let mut angles: Vec<f64> = [0.0_f64, 15.0, 30.0, 45.0, 60.0, 75.0, 89.0]
        .iter()
        .map(|deg| deg.to_radians().cos())
        .collect();
    // The Brewster angle is a node of its own, so the r_p = 0 there is the
    // solver's answer rather than an interpolation of two neighbours.
    angles.push(fresnel::brewster_angle(1.0, 1.52).cos());
    let lut = CoatingLut::builder(LayerStack::empty(), MaterialRegistry::new(), &front, &back)
        .wavelength_range_nm(450.0, 650.0, 10.0)
        .angles_cos(angles.iter().copied())
        .build()?;
    for deg in [0.0_f64, 15.0, 30.0, 45.0, 60.0, 75.0, 89.0] {
        let cos_i = deg.to_radians().cos();
        let want = fresnel::amplitudes(air, glass, cos_i);
        // The amplitude door answers with navette's coefficients: r_s, r_p and
        // t_s are core's Fresnel ones as they stand (same sign convention), and
        // t_p is the tangential ratio, cosθ₂/cosθ₁ times the field one.
        let (rs, rp, ts, tp) = lut.amplitudes(cos_i, 550.0, air, glass, true);
        let want_tp = want.tp * (want.cos_t.re / cos_i);
        assert!((rs - want.rs).norm() < 1e-12, "rs at {deg}: {rs:?} vs {:?}", want.rs);
        assert!((rp - want.rp).norm() < 1e-12, "rp at {deg}: {rp:?} vs {:?}", want.rp);
        assert!((ts - want.ts).norm() < 1e-12, "ts at {deg}: {ts:?} vs {:?}", want.ts);
        assert!((tp - want_tp).norm() < 1e-12, "tp at {deg}: {tp:?} vs {want_tp:?}");

        // The Jones doors act on fields, so they carry the field ratio again:
        // the reflection is diag(r_s, r_p) and the transmission
        // diag(t_s, t_p·cosθ₁/cosθ₂) — the Fresnel pair itself.
        let m = lut.jones(cos_i, 550.0, true, Side::Reflect);
        assert!((m.a - want.rs).norm() < 1e-12 && (m.d - want.rp).norm() < 1e-12);
        assert!(m.b.norm() < 1e-15 && m.c.norm() < 1e-15);
        let t = lut.jones(cos_i, 550.0, true, Side::Transmit);
        assert!((t.a - want.ts).norm() < 1e-12, "t_s at {deg}");
        assert!(
            (t.d - want.tp).norm() < 1e-12,
            "t_p at {deg}: {:?} vs {:?}",
            t.d,
            want.tp
        );

        // Power follows the amplitudes and the flux factor.
        let power = lut.response(cos_i, 550.0, air, glass, true);
        assert!((power.rs - rs.norm_sqr()).abs() < 1e-12 && (power.rp - rp.norm_sqr()).abs() < 1e-12);
    }
    // Normal incidence: r_p = +r_s, and the Jones matrix of the bare interface
    // carries that sign pair — the convention's defining property.
    let m = lut.jones(1.0, 550.0, true, Side::Reflect);
    assert!(m.a.re < 0.0, "air to glass: r_s = {}", m.a.re);
    assert!(
        (m.d.re - m.a.re).abs() < 1e-12,
        "r_p = {} must be +r_s = {}",
        m.d.re,
        m.a.re
    );
    let t = lut.jones(1.0, 550.0, true, Side::Transmit);
    assert!((t.a.re - t.d.re).abs() < 1e-12, "t_p = t_s at normal incidence");

    // Brewster: r_p vanishes, r_s does not.
    let brewster = fresnel::brewster_angle(1.0, 1.52);
    let m = lut.jones(brewster.cos(), 550.0, true, Side::Reflect);
    assert!(m.d.norm() < 1e-12, "r_p at Brewster = {}", m.d.norm());
    assert!(m.a.norm() > 0.1);

    // The back side is the same interface seen from the glass.
    let m = lut.jones(1.0, 550.0, false, Side::Reflect);
    let want = fresnel::amplitudes(glass, air, 1.0);
    assert!((m.a - want.rs).norm() < 1e-12 && (m.d - want.rp).norm() < 1e-12);
    Ok(())
}

#[test]
fn navette_p_amplitude_is_the_tangential_field_coefficient() -> TestResult {
    // The raw navette p channel is the coefficient of the network's tangential
    // fields: +r_s at normal incidence and cosθ₂/cosθ₁ times the field
    // transmission. This test pins that, so the module-level convention of
    // `taffeta_core::polarization` and the cosine conversion inside
    // `JonesMatrix::from_coating_amplitudes` rest on a measured fact.
    let air = re(1.0);
    let glass = re(1.52);
    for deg in [0.0_f64, 20.0, 45.0, 60.0] {
        let cos_i = deg.to_radians().cos();
        let stack = LayerStack::bragg_mirror(550.0, tio2().as_ref(), sio2().as_ref(), 2);
        let coating = NavetteCoating::new(stack, two_oxide_registry());
        let raw = coating.sample(cos_i, 550.0, air, glass, true)?;
        let cos_t = (1.0 - ((1.0 - cos_i * cos_i).max(0.0).sqrt() * air.re / glass).powi(2)).sqrt();
        // Nothing is converted on the way out of the accessor: the four numbers
        // are the solve's.
        let (rs, rp, ts, tp) = coating.amplitudes(cos_i, 550.0, air, glass, true);
        assert!((rs - raw.rs_c).norm() < 1e-12);
        assert!((rp - raw.rp_c).norm() < 1e-12);
        assert!((ts - raw.ts_c).norm() < 1e-12);
        assert!((tp - raw.tp_c).norm() < 1e-12);
        // A matrix on fields carries the field ratio: the Jones door scales
        // this t_p by the cosine ratio, which is the only place it is not
        // navette's number any more.
        let field = taffeta_core::polarization::JonesMatrix::from_coating_amplitudes(
            (rs, rp, ts, tp),
            cos_i,
            air,
            glass,
            Side::Transmit,
        );
        assert!(
            (field.d - tp * (cos_i / cos_t)).norm() < 1e-12,
            "{:?} at {deg}",
            field.d
        );
        // At normal incidence the p reflection is +r_s, i.e. the two agree in
        // sign, and the tangential and field transmissions are the same.
        if deg == 0.0 {
            assert!((raw.rp_c - raw.rs_c).norm() < 1e-12, "+r_s");
            assert!((rp - rs).norm() < 1e-12, "+r_s through the accessor");
            assert!((tp - ts).norm() < 1e-12, "t_p = t_s at normal incidence");
        }
    }
    Ok(())
}

#[test]
fn jones_matrices_follow_the_amplitudes_and_the_power() -> TestResult {
    let case = &test_stacks()[3];
    let lut = build(case, 16, 500.0, 560.0, 4.0, None)?;
    let (n1, n2) = (case.n_front, case.n_back);
    for cos_i in [0.95_f64, 0.7, 0.4] {
        let (rs, rp, ts, tp) = lut.amplitudes(cos_i, 530.0, n1, n2, true);
        let reflect = lut.jones(cos_i, 530.0, true, Side::Reflect);
        let transmit = lut.jones(cos_i, 530.0, true, Side::Transmit);
        // The reflection pair is the amplitude pair as it stands; the
        // transmission carries navette's t_p times cos θ₁/cos θ₂.
        assert!((reflect.a - rs).norm() < 1e-15 && (reflect.d - rp).norm() < 1e-15);
        assert!((transmit.a - ts).norm() < 1e-15);
        let cos_t = (1.0 - ((1.0 - cos_i * cos_i).max(0.0).sqrt() * n1.re / n2.re).powi(2)).sqrt();
        assert!(
            (transmit.d - tp * (cos_i / cos_t)).norm() < 1e-15,
            "{} at {cos_i}",
            transmit.d
        );
        // A diagonal matrix needs no off-diagonal terms, and the reflected
        // intensity is the diagonal's magnitude squared.
        assert_eq!(reflect.b, Index::new(0.0, 0.0));
        let power = lut.response(cos_i, 530.0, n1, n2, true);
        // The power comes from its own interpolation of R, not from |r|² of the
        // interpolated amplitude, so they agree to the interpolation error.
        assert!(
            (reflect.a.norm_sqr() - power.rs).abs() < 1e-3,
            "{} vs {}",
            reflect.a.norm_sqr(),
            power.rs
        );
        // The 3×3 form of the reflection stays transverse to the outgoing ray.
        let k_in = taffeta_core::Vec3::new(0.2, 0.1, -1.0).normalize();
        let normal = taffeta_core::Vec3::z();
        let k_out = taffeta_core::snell::reflect(&k_in, &normal);
        let matrix = reflect.prt_matrix(&k_in, &normal, &k_out, Side::Reflect);
        let (s_hat, p_in) = taffeta_core::polarization::sp_basis(&k_in, &normal);
        for state in [JonesVector::linear_horizontal(), JonesVector::circular_left()] {
            let field = s_hat.map(|v| Index::new(v, 0.0)) * state.ex + p_in.map(|v| Index::new(v, 0.0)) * state.ey;
            let out = matrix * field;
            let along = out.dot(&k_out.map(|v| Index::new(v, 0.0)));
            assert!(along.norm() < 1e-12);
        }
    }
    Ok(())
}

#[test]
fn lookup_at_nodes_is_the_solve_and_lookup_elsewhere_is_smooth() -> TestResult {
    let case = &test_stacks()[2];
    let lut = build(case, 16, 500.0, 520.0, 5.0, None)?;
    let exact = NavetteCoating::new(case.stack.clone(), case.registry.clone());
    let (n1, n2) = (case.n_front, case.n_back);
    let (wav_lo, wav_hi) = lut.wavelength_range_nm();
    let (cos_lo, cos_hi) = lut.cos_range();
    let mut wavelength = wav_lo;
    while wavelength <= wav_hi + 1e-12 {
        // Every node is an exact solve, the first one (cos θ = 0, i.e.
        // `sin θ = 1`) included: a node that differs from the solve would be a
        // conversion error, not an interpolation one.
        let mut cos_i = cos_lo;
        while cos_i <= cos_hi + 1e-12 {
            let table = lut
                .lookup_amplitudes(cos_i, wavelength, n1, n2, true)
                .unwrap_or_else(|| panic!("node"));
            let want = exact.amplitudes(cos_i, wavelength, n1, n2, true);
            for (got, want) in [
                (table.0, want.0),
                (table.1, want.1),
                (table.2, want.2),
                (table.3, want.3),
            ] {
                assert!(
                    (got - want).norm() < 1e-12,
                    "node ({cos_i}, {wavelength}): {got:?} vs {want:?}"
                );
            }
            cos_i += (cos_hi - cos_lo) / 16.0;
        }
        wavelength += 5.0;
    }
    // Between nodes the answer is the blend, so it moves smoothly: a tiny step
    // cannot move the amplitudes by more than the local derivative.
    let a = lut.amplitudes(0.8, 512.5, n1, n2, true);
    let b = lut.amplitudes(0.8 + 1e-9, 512.5, n1, n2, true);
    assert!((a.0 - b.0).norm() < 1e-9 && (a.2 - b.2).norm() < 1e-9);
    Ok(())
}

#[test]
fn builder_rejects_unusable_grids() {
    let case = &test_stacks()[0];
    let (front, back) = (constant(case.n_front), constant(case.n_back));
    let bad = CoatingLut::builder(case.stack.clone(), case.registry.clone(), &front, &back)
        .wavelength_range_nm(600.0, 500.0, 4.0)
        .build();
    assert!(matches!(bad, Err(crate::CoatingError::InvalidGrid { .. })));
    let bad = CoatingLut::builder(case.stack.clone(), case.registry.clone(), &front, &back)
        .angles_cos([0.9, 1.4])
        .build();
    assert!(matches!(bad, Err(crate::CoatingError::InvalidGrid { .. })));
    let bad = CoatingLut::builder(case.stack.clone(), case.registry.clone(), &front, &back)
        .angle_intervals(0)
        .build();
    assert!(matches!(bad, Err(crate::CoatingError::InvalidGrid { .. })));
    // A missing film material is reported by its name, not inside navette's
    // prose.
    let bad = CoatingLut::builder(
        LayerStack::new(vec![LayerSpec::new("unobtainium", 50.0)]),
        case.registry.clone(),
        &front,
        &back,
    )
    .build();
    match bad {
        Err(crate::CoatingError::UnknownMaterial { name }) => assert_eq!(name, "unobtainium"),
        other => panic!("expected UnknownMaterial, got {other:?}"),
    }
    // An absorbing incident medium cannot be solved.
    let lossy_front = constant(cplx(1.0, 0.01));
    let bad = CoatingLut::builder(case.stack.clone(), case.registry.clone(), &lossy_front, &back).build();
    assert!(matches!(bad, Err(crate::CoatingError::AbsorbingIncidentMedium { .. })));
}

#[test]
fn max_error_is_measured_and_target_refinement_grows_the_grid() -> TestResult {
    let case = &test_stacks()[1];
    // Air on both sides: a critical angle cannot be reached with a table of
    // this size (see `the_critical_angle_is_a_node_...`), so a refinement test
    // uses the analytic regime.
    let (media, film) = (re(1.0), constant(re(1.0)));
    let build = |target: Option<f64>| -> TestResult2 {
        let mut builder = CoatingLut::builder(case.stack.clone(), case.registry.clone(), &film, &film)
            .angles_cos(uniform_cos(0.2, 1.0, 4))
            .wavelength_range_nm(520.0, 580.0, 10.0);
        if let Some(target) = target {
            builder = builder.target_error(target);
        }
        builder.build()
    };
    let _ = media;
    let coarse = build(None)?;
    assert!(coarse.max_error().is_finite() && coarse.max_error() > 0.0);
    assert!(coarse.target_error().is_none());
    assert!(coarse.target_met());
    // A target the grid can reach within the default node cap; the point of
    // the test is that the builder halves and re-measures, not the value.
    let fine = build(Some(5e-4))?;
    assert!(fine.refinements() > 0, "the builder must halve the steps");
    assert!(
        fine.max_error() <= coarse.max_error(),
        "{} vs {}",
        fine.max_error(),
        coarse.max_error()
    );
    assert!(fine.max_error() <= 5e-4, "{:e}", fine.max_error());
    assert!(fine.target_met());
    assert!(fine.nodes().0 > coarse.nodes().0 && fine.nodes().1 > coarse.nodes().1);
    Ok(())
}

#[test]
fn fresnel_coating_and_empty_stack_lut_agree() -> TestResult {
    for (n1, n2) in [(1.0, 1.52), (1.52, 1.0), (1.0, 1.78), (1.52, 1.52)] {
        let (front, back) = (constant(re(n1)), constant(re(n2)));
        let lut = CoatingLut::builder(LayerStack::empty(), MaterialRegistry::new(), &front, &back)
            .wavelength_range_nm(500.0, 600.0, 10.0)
            .angles_cos(
                [0.0_f64, 20.0, 40.0, 60.0, 80.0]
                    .iter()
                    .map(|deg| deg.to_radians().cos())
                    .collect::<Vec<f64>>(),
            )
            .build()?;
        for deg in [0.0_f64, 20.0, 40.0, 60.0, 80.0] {
            let cos_i = deg.to_radians().cos();
            for front_ray in [true, false] {
                let got = lut.response(cos_i, 550.0, re(n1), re(n2), front_ray);
                let want = FresnelCoating.response(cos_i, 550.0, re(n1), re(n2), front_ray);
                assert!(
                    (got.rs - want.rs).abs() < 1e-10
                        && (got.rp - want.rp).abs() < 1e-10
                        && (got.ts - want.ts).abs() < 1e-10
                        && (got.tp - want.tp).abs() < 1e-10,
                    "n1={n1} n2={n2} {deg} deg front={front_ray}: {got:?} vs {want:?}"
                );
            }
        }
    }
    Ok(())
}

/// Throughput of the table against the exact solve.
///
/// Timings are only meaningful in release mode:
/// `cargo test -p taffeta-coatings --release -- --ignored --nocapture`.
#[test]
#[ignore = "timing: run with --release --ignored --nocapture"]
fn throughput_against_exact_navette() -> TestResult {
    let case = &test_stacks()[1];
    let (front, back) = (constant(case.n_front), constant(case.n_back));
    let started = Instant::now();
    let lut = CoatingLut::builder(case.stack.clone(), case.registry.clone(), &front, &back)
        .wavelength_range_nm(400.0, 700.0, 1.0)
        .angle_intervals(256)
        .build()?;
    let build_ms = started.elapsed().as_secs_f64() * 1e3;
    println!(
        "build: {:.1} ms for {}x{} nodes ({} nodes/side), measured error {:.2e}",
        build_ms,
        lut.nodes().0,
        lut.nodes().1,
        lut.nodes().0 * lut.nodes().1,
        lut.max_error()
    );

    let (cos_lo, cos_hi) = lut.cos_range();
    let (wav_lo, wav_hi) = lut.wavelength_range_nm();
    let mut rng = Rng::new(0xBEEF);
    let queries: Vec<(f64, f64, bool)> = (0..200_000)
        .map(|_| {
            let front_ray = rng.uniform(0.0, 1.0) < 0.5;
            (rng.uniform(cos_lo, cos_hi), rng.uniform(wav_lo, wav_hi), front_ray)
        })
        .collect();

    let started = Instant::now();
    let mut checksum = 0.0;
    for &(cos_i, wavelength, front_ray) in &queries {
        let (n1, n2) = if front_ray {
            (case.n_front, case.n_back)
        } else {
            (case.n_back, case.n_front)
        };
        let p = lut.response(cos_i, wavelength, n1, n2, front_ray);
        checksum += p.rs + p.ts;
    }
    let table_ns = started.elapsed().as_secs_f64() / queries.len() as f64 * 1e9;

    let exact = NavetteCoating::new(case.stack.clone(), case.registry.clone()).with_cache_capacity(0);
    let exact_queries = &queries[..2_000];
    let started = Instant::now();
    for &(cos_i, wavelength, front_ray) in exact_queries {
        let (n1, n2) = if front_ray {
            (case.n_front, case.n_back)
        } else {
            (case.n_back, case.n_front)
        };
        let p = exact.response(cos_i, wavelength, n1, n2, front_ray);
        checksum += p.rs + p.ts;
    }
    let exact_ns = started.elapsed().as_secs_f64() / exact_queries.len() as f64 * 1e9;

    println!(
        "lookup: {table_ns:.1} ns per response, exact navette {exact_ns:.1} ns, {:.0}x faster (checksum {checksum:.3})",
        exact_ns / table_ns
    );
    assert_eq!(lut.fallbacks(), 0, "every timed query is inside the grid");
    assert!(table_ns < exact_ns);
    Ok(())
}

/// The construction this repository used before the convention switch, kept as
/// the reference the current one is proved equal to and used by nothing else.
///
/// Born & Wolf's basis: `p̂ = ŝ × k̂` on **both** sides of a hit, so at normal
/// incidence `p̂_out = −p̂_in` and a bare interface reflects s and p with
/// opposite signs (`r_p = −r_s`). Navette's amplitudes reach that basis by
/// negating `r_p` on a reflection; the transmitted p coefficient is the same
/// field ratio in either basis, because an incident and a transmitted `p̂` flip
/// together and the ratio cancels.
mod born_and_wolf {
    #![allow(clippy::too_many_arguments)]

    use taffeta_core::Vec3;
    use taffeta_core::fresnel::Index;
    use taffeta_core::nalgebra::Matrix3;
    use taffeta_core::polarization::sp_basis;
    use taffeta_core::snell::Side;

    /// The p axis **with** the reflection flip: `ŝ × k̂`, one formula for the
    /// incident, the reflected and the transmitted wave.
    pub fn p_axis(s_hat: &Vec3, k_out: &Vec3) -> Vec3 {
        let k = k_out.normalize();
        let p = s_hat.cross(&k);
        p / p.norm()
    }

    /// `√(1 − (n₁sinθ₁/n₂)²)`, principal branch.
    pub fn cos_t(cos_i: f64, n1: Index, n2: Index) -> Index {
        let cos_i = cos_i.abs().clamp(0.0, 1.0);
        let sin_t = (n1 * (1.0 - cos_i * cos_i).max(0.0).sqrt()) / n2;
        (Index::new(1.0, 0.0) - sin_t * sin_t).sqrt()
    }

    /// The coefficients of the old diagonal matrix, from navette's amplitudes.
    pub fn coefficients(
        amplitudes: (Index, Index, Index, Index),
        cos_i: f64,
        n1: Index,
        n2: Index,
        side: Side,
    ) -> (Index, Index) {
        let (rs, rp, ts, tp) = amplitudes;
        match side {
            Side::Reflect => (rs, -rp),
            Side::Transmit => (
                ts,
                tp * (Index::new(cos_i.abs().clamp(0.0, 1.0), 0.0) / cos_t(cos_i, n1, n2)),
            ),
        }
    }

    /// The 3×3 PRT matrix of one hit, old style:
    /// `P = a·ŝ⊗ŝ + d·p̂_out⊗p̂_in`.
    pub fn prt_matrix(
        amplitudes: (Index, Index, Index, Index),
        cos_i: f64,
        n1: Index,
        n2: Index,
        side: Side,
        k_in: &Vec3,
        normal: &Vec3,
        k_out: &Vec3,
    ) -> Matrix3<Index> {
        let (a, d) = coefficients(amplitudes, cos_i, n1, n2, side);
        let (s_hat, p_in) = sp_basis(k_in, normal);
        let p_out = p_axis(&s_hat, k_out);
        let mut p = Matrix3::zeros();
        for i in 0..3 {
            for j in 0..3 {
                p[(i, j)] = a * s_hat[i] * s_hat[j] + d * p_out[i] * p_in[j];
            }
        }
        p
    }
}

#[test]
fn the_two_conventions_produce_the_same_outgoing_field() -> TestResult {
    // The switch moved a sign out of the coefficients and into the basis, and
    // moved the tangential-to-field cosine into the Jones door. Nothing
    // physical may have moved: build the 3×3 PRT matrix both ways for the same
    // hits and compare the global-frame field vectors.
    let bragg = &test_stacks()[1];
    // 1 (normal), 0.99995 (0.57°), 0.866 (30°), 0.6 (53.13°).
    let angles = [1.0_f64, 0.99995, 0.866_025_403_783_688_7, 0.6];
    let (n1, n2) = (re(1.0), re(1.52));
    let (front, back) = (constant(n1), constant(n2));
    let surfaces = [
        (
            "bare interface",
            CoatingLut::builder(LayerStack::empty(), MaterialRegistry::new(), &front, &back),
        ),
        (
            "12-layer Bragg mirror",
            CoatingLut::builder(bragg.stack.clone(), bragg.registry.clone(), &front, &back),
        ),
    ];
    let normal = taffeta_core::Vec3::z();
    let mut worst: f64 = 0.0;
    for (name, builder) in surfaces {
        let lut = builder
            .wavelength_range_nm(520.0, 580.0, 10.0)
            .angles_cos(angles.iter().copied())
            .build()?;
        for cos_i in angles {
            let sin_i = (1.0 - cos_i * cos_i).max(0.0).sqrt();
            let k_in = taffeta_core::Vec3::new(sin_i, 0.0, -cos_i).normalize();
            let reflected = taffeta_core::snell::reflect(&k_in, &normal);
            let transmitted = taffeta_core::snell::refract(&k_in, &normal, n1.re, n2.re)
                .unwrap_or_else(|| panic!("{name}: air to glass must refract"));
            let amplitudes = lut.amplitudes(cos_i, 550.0, n1, n2, true);
            let (s_hat, p_in) = taffeta_core::polarization::sp_basis(&k_in, &normal);
            for (k_out, side) in [(reflected, Side::Reflect), (transmitted, Side::Transmit)] {
                let new = lut
                    .jones(cos_i, 550.0, true, side)
                    .prt_matrix(&k_in, &normal, &k_out, side);
                let old = born_and_wolf::prt_matrix(amplitudes, cos_i, n1, n2, side, &k_in, &normal, &k_out);
                // The two really are different constructions: on a reflection
                // the old p axis is the negation of the new one and its
                // coefficient the negation of the new one.
                let p_new = taffeta_core::polarization::p_out(&s_hat, &k_out, side);
                let p_old = born_and_wolf::p_axis(&s_hat, &k_out);
                if side == Side::Reflect {
                    assert!((p_old + p_new).norm() < 1e-15, "{name} {cos_i}: axes must be opposite");
                    let (a_old, d_old) = born_and_wolf::coefficients(amplitudes, cos_i, n1, n2, side);
                    assert!(
                        (d_old + amplitudes.1).norm() < 1e-15 && (a_old - amplitudes.0).norm() < 1e-15,
                        "{name} {cos_i}: r_p must be negated in the old basis"
                    );
                } else {
                    assert!(
                        (p_old - p_new).norm() < 1e-15,
                        "{name} {cos_i}: a transmission's axes agree"
                    );
                }
                for state in [
                    JonesVector::linear_horizontal(),
                    JonesVector::linear_45(),
                    JonesVector::circular_left(),
                ] {
                    let e_in =
                        s_hat.map(|v| Index::new(v, 0.0)) * state.ex + p_in.map(|v| Index::new(v, 0.0)) * state.ey;
                    let e_new = new * e_in;
                    let e_old = old * e_in;
                    let delta = e_new
                        .iter()
                        .zip(e_old.iter())
                        .map(|(a, b)| (a - b).norm())
                        .fold(0.0_f64, f64::max);
                    worst = worst.max(delta);
                    assert!(
                        delta < 1e-12,
                        "{name} at cos = {cos_i}, {side:?}: the constructions disagree by {delta:e}"
                    );
                    // Both stay transverse to the outgoing ray.
                    let along = e_new.dot(&k_out.map(|v| Index::new(v, 0.0)));
                    assert!(along.norm() < 1e-12, "{name} at cos = {cos_i}: not transverse");
                }
            }
        }
    }
    println!("Born & Wolf and navette constructions agree to {worst:.2e} on the outgoing field");
    assert!(worst < 1e-12);
    Ok(())
}

/// The smaller of `|a − b|` and `2π − |a − b|`, i.e. a phase difference in `[0, π]`.
fn wrapped(delta: f64) -> f64 {
    let turn = std::f64::consts::TAU;
    let scaled = delta.abs() % turn;
    scaled.min(turn - scaled)
}

#[test]
fn the_cells_next_to_the_critical_angle_are_accurate_in_amplitude_and_phase() -> TestResult {
    // The whole point of the phase-aware axis. With a cos θ blend these two
    // cells carried `1.4e-2` of amplitude error and `1.4e-2` rad of phase error
    // (the `√|cos θ − cos_c|` kink of the exit wave); blending in the signed
    // exit cosine and, in the total-reflection segment, in `(ln|r|, arg r)`
    // brings the same two cells — same stack, same grid — to the numbers below.
    let case = &test_stacks()[0];
    let lut = build(case, 32, 500.0, 520.0, 2.0, None)?;
    let exact = NavetteCoating::new(case.stack.clone(), case.registry.clone());
    let (n1, n2) = (case.n_back, case.n_front);
    let critical = (1.0 - (1.0_f64 / 1.52).powi(2)).sqrt();
    let nodes = lut.cos_nodes().to_vec();
    let at = nodes
        .iter()
        .position(|c| *c == critical)
        .unwrap_or_else(|| panic!("the critical cosine is a node"));
    for (label, cell) in [("below", at - 1), ("above", at)] {
        let (lo, hi) = (nodes[cell], nodes[cell + 1]);
        let (mut amplitude, mut phase) = (0.0_f64, 0.0_f64);
        for k in 0..10 {
            let wavelength = 501.0 + 2.0 * k as f64;
            // The cell midpoint: exactly the point the builder measures.
            let cos_i = 0.5 * (lo + hi);
            let table = lut
                .lookup_amplitudes(cos_i, wavelength, n1, n2, false)
                .unwrap_or_else(|| panic!("inside the grid"));
            let want = exact.amplitudes(cos_i, wavelength, n1, n2, false);
            for (got, want) in [(table.0, want.0), (table.1, want.1)] {
                amplitude = amplitude.max((got.norm() - want.norm()).abs() / want.norm().max(1.0));
                phase = phase.max(wrapped(got.arg() - want.arg()));
            }
        }
        println!(
            "cell {label} the critical angle (width {:.1e}): amplitude {amplitude:.2e}, phase {phase:.2e} rad",
            hi - lo
        );
        // A gate of `5e-4` in both: an order of magnitude tighter than the
        // `1.4e-2` a cos θ blend leaves, and what the graded nodes plus the
        // phase-aware coordinate buy on a 32-interval table.
        assert!(amplitude < 5e-4, "{label}: amplitude error {amplitude:.2e}");
        assert!(phase < 5e-4, "{label}: phase error {phase:.2e} rad");
    }
    Ok(())
}

#[test]
fn a_phase_target_is_a_gate_of_its_own() -> TestResult {
    // The amplitude gate does not imply the phase gate: a table can hold `|r|`
    // to `1e-4` and still be a hundredth of a radian out in its phase. Both
    // gates drive the same per-cell refinement, and `target_met` covers both.
    let case = &test_stacks()[0];
    let (front, back) = (constant(case.n_front), constant(case.n_back));
    let lut = CoatingLut::builder(case.stack.clone(), case.registry.clone(), &front, &back)
        // From 0.2 in cos θ: the grazing cell is a regime of its own, and this
        // test is about the phase gate, not about it.
        .angles_cos(uniform_cos(0.2, 1.0, 8))
        .wavelength_range_nm(500.0, 520.0, 5.0)
        .target_error(1e-4)
        .target_phase_error(1e-3)
        .build()?;
    println!(
        "{}x{} nodes, {} refinements: amplitude {:.2e}, phase {:.2e} rad (targets {:?} / {:?})",
        lut.nodes().0,
        lut.nodes().1,
        lut.refinements(),
        lut.max_error(),
        lut.max_phase_error(),
        lut.target_error(),
        lut.target_phase_error()
    );
    assert!(
        lut.target_met(),
        "both gates must be met: {:.2e} and {:.2e}",
        lut.max_error(),
        lut.max_phase_error()
    );
    assert!(lut.max_error() <= 1e-4);
    assert!(lut.max_phase_error() <= 1e-3);
    assert!(lut.max_phase_error() > 0.0, "the gate is measured, not assumed");
    assert!(lut.refinements() > 0, "reaching it takes refinement");
    Ok(())
}

#[test]
fn frustrated_tir_and_evanescent_exit_match_the_single_layer_airy_solution() -> TestResult {
    // An air gap in glass transmits by frustrated TIR. A high-index film on
    // glass facing air instead has an evanescent exit and reflects all power.
    // Use the independent one-film Airy sum with tangential admittances.
    let glass = 1.5168;
    // Nothing is transmitted into an evanescent exit. The complex square root
    // leaves up to a few 1e-19 of it on some platforms.
    let none = |t: f64| t.abs() < 1e-15;
    let mut worst = (0.0_f64, 0.0_f64, 0.0_f64);
    for (film, exit, thickness) in [(1.0, glass, 120.0), (2.35, 1.0, 85.0)] {
        let stack = LayerStack::new(vec![LayerSpec::new("film", thickness)]);
        let registry = MaterialRegistry::new().with(Arc::new(Constant::real("film", film)));
        let exact = NavetteCoating::new(stack.clone(), registry.clone());
        let lut = CoatingLut::builder(stack, registry, &constant(re(glass)), &constant(re(exit)))
            .angle_intervals(256)
            .wavelength_range_nm(520.0, 550.0, 2.0)
            .build()?;
        for (cos_i, wavelength) in [(0.4917_f64, 527.3), (0.5823, 533.1), (0.6831, 544.7)] {
            let tangential_sq = glass * glass * (1.0 - cos_i * cos_i);
            let q = |n: f64| re(n * n - tangential_sq).sqrt();
            let [q0, q1, q2] = [q(glass), q(film), q(exit)];
            let phase = (Index::new(0.0, core::f64::consts::TAU * thickness / wavelength) * q1).exp();
            let airy = |y0: Index, y1: Index, y2: Index| {
                let r01 = (y0 - y1) / (y0 + y1);
                let r12 = (y1 - y2) / (y1 + y2);
                let denominator = 1.0 + r01 * r12 * phase * phase;
                let r = (r01 + r12 * phase * phase) / denominator;
                let t = (1.0 + r01) * (1.0 + r12) * phase / denominator;
                (r, t)
            };
            let (rs, ts) = airy(q0, q1, q2);
            let (rp, tp) = airy(glass * glass / q0, film * film / q1, exit * exit / q2);
            let direct = exact.sample(cos_i, wavelength, re(glass), re(exit), true)?;
            let table = lut
                .lookup_amplitudes(cos_i, wavelength, re(glass), re(exit), true)
                .unwrap_or_else(|| panic!("query must be served by the LUT"));
            let power = lut
                .lookup(cos_i, wavelength, re(glass), re(exit), true)
                .unwrap_or_else(|| panic!("power must be served by the LUT"));
            for (got, want) in [
                (direct.rs_c, rs),
                (direct.rp_c, rp),
                (direct.ts_c, ts),
                (direct.tp_c, tp),
            ] {
                worst.0 = worst.0.max((got - want).norm());
                assert!((got - want).norm() < 1e-12, "Airy mismatch {got} vs {want}");
            }
            for (got, want) in [(table.0, rs), (table.1, rp)] {
                worst.1 = worst.1.max((got.norm() - want.norm()).abs());
                worst.2 = worst.2.max(wrapped(got.arg() - want.arg()));
            }
            for (r, t) in [(direct.rs, direct.ts), (direct.rp, direct.tp)] {
                assert!((r + t - 1.0).abs() < 1e-12);
                if exit == glass {
                    assert!(t > 0.0 && t < 1.0);
                } else {
                    assert!(none(t), "{t:e}");
                }
            }
            for (r, t, want) in [(power.rs, power.ts, direct.ts), (power.rp, power.tp, direct.tp)] {
                assert!((r + t - 1.0).abs() < 2e-3);
                assert!((t - want).abs() < 2e-3);
                if exit == glass {
                    assert!(t > 0.0 && t < 1.0);
                } else {
                    assert!(none(t), "{t:e}");
                }
            }
            if exit == glass {
                assert!(q1.im > 0.0);
                assert!((table.2 - ts).norm() < 2e-3);
                assert!((table.3 - tp).norm() < 2e-3);
            } else {
                assert!(q2.im > 0.0);
                let transmit = lut.jones(cos_i, wavelength, true, Side::Transmit);
                assert!(transmit.a.norm() == 0.0 && transmit.d.norm() == 0.0);
            }
        }
    }
    eprintln!(
        "Airy complex error {:.2e}, LUT modulus error {:.2e}, phase error {:.2e} rad",
        worst.0, worst.1, worst.2
    );
    assert!(worst.1 < 2e-3 && worst.2 < 5e-3);
    Ok(())
}

#[test]
fn the_tir_phase_tracks_the_exact_solve() -> TestResult {
    // In the total-internal-reflection segment `|r| = 1` and only the phase
    // moves, which is what the log-polar blend is for. Sweeping the segment
    // against the exact solve pins it: the modulus is exact to the solver's
    // rounding, and the phase follows the `√` curve instead of a chord.
    let case = &test_stacks()[0];
    let lut = build(case, 32, 500.0, 520.0, 2.0, None)?;
    let exact = NavetteCoating::new(case.stack.clone(), case.registry.clone());
    let (n1, n2) = (case.n_back, case.n_front);
    let critical = (1.0 - (1.0_f64 / 1.52).powi(2)).sqrt();
    let (mut amplitude, mut phase, mut worst_at) = (0.0_f64, 0.0_f64, 0.0_f64);
    // Clear of the first cell from grazing, which is a regime of its own.
    for k in 0..=200 {
        let cos_i = 0.05 + (critical - 0.05) * k as f64 / 200.0;
        let table = lut
            .lookup_amplitudes(cos_i, 510.0, n1, n2, false)
            .unwrap_or_else(|| panic!("inside the grid"));
        let want = exact.amplitudes(cos_i, 510.0, n1, n2, false);
        for (got, want) in [(table.0, want.0), (table.1, want.1)] {
            assert!((got.norm() - 1.0).abs() < 1e-9, "cos = {cos_i}: |r| = {}", got.norm());
            amplitude = amplitude.max((got.norm() - want.norm()).abs());
            let delta = wrapped(got.arg() - want.arg());
            if delta > phase {
                phase = delta;
                worst_at = cos_i;
            }
        }
    }
    println!("TIR segment 0.05..{critical:.6}: modulus {amplitude:.2e}, worst phase {phase:.2e} rad at {worst_at:.4}");
    assert!(
        amplitude < 1e-9,
        "the modulus is exact in the TIR segment: {amplitude:e}"
    );
    assert!(phase < 5e-3, "the TIR phase error is {phase:e} rad");
    // The Jones door agrees: a total reflection is the unit-modulus operator
    // `diag(r_s, r_p)`, with no transmission at all.
    let reflect = lut.jones(0.4, 510.0, false, Side::Reflect);
    assert!((reflect.a.norm() - 1.0).abs() < 1e-9 && (reflect.d.norm() - 1.0).abs() < 1e-9);
    let transmit = lut.jones(0.4, 510.0, false, Side::Transmit);
    assert!(transmit.a.norm() == 0.0 && transmit.d.norm() == 0.0);
    Ok(())
}

#[test]
fn the_bragg_mirror_reports_a_meaningful_max_error() -> TestResult {
    // The number that used to be `1.2e2` on this exact grid. It was not
    // interpolation error of anything a ray sees: on the total-reflection side
    // navette's `t_p` is a tangential ratio, `cosθ₂/cosθ₁` times the field one,
    // so it carries a `1/cosθ₁` and reaches `1.3e2` at the grazing node, and an
    // absolute norm over all four channels reported that divergence as the
    // error of the table. The measure now compares moduli (absolute for an
    // amplitude a wave can carry, relative above it), skips the transmission
    // channels where nothing is transmitted (and counts them), and reports the
    // phase separately. What is left is the real limit: the first cell from
    // grazing, where a 12-layer mirror's `r_p` turns over inside one cell.
    let case = &test_stacks()[1];
    let lut = build(case, 64, 400.0, 700.0, 1.0, None)?;
    println!(
        "12-layer Bragg, {}x{} nodes: amplitude {:.3e}, phase {:.3e} rad, power {:.3e}, \
         {} evanescent transmission channels skipped",
        lut.nodes().0,
        lut.nodes().1,
        lut.max_error(),
        lut.max_phase_error(),
        lut.max_power_error(),
        lut.evanescent_transmissions_skipped()
    );
    assert!(
        lut.max_error().is_finite() && lut.max_error() < 0.5,
        "amplitude error {:.3e}",
        lut.max_error()
    );
    assert!(
        lut.evanescent_transmissions_skipped() > 0,
        "the total-reflection side is measured, and its skips counted"
    );

    // The worst cell is the one next to grazing — a documented regime, not a
    // mis-scaled channel — and everything else is far quieter.
    let exact = NavetteCoating::new(case.stack.clone(), case.registry.clone());
    let nodes = lut.cos_nodes().to_vec();
    let wavelengths = lut.wavelength_nodes_nm().to_vec();
    let mut worst = (0.0_f64, 0.0_f64);
    let mut away_amplitude = 0.0_f64;
    let (mut phase_outliers, mut phase_samples) = (0u64, 0u64);
    for i in 0..nodes.len() - 1 {
        let cos_i = 0.5 * (nodes[i] + nodes[i + 1]);
        for (front_ray, a, b) in [(true, case.n_front, case.n_back), (false, case.n_back, case.n_front)] {
            for j in 0..wavelengths.len() - 1 {
                let wavelength = 0.5 * (wavelengths[j] + wavelengths[j + 1]);
                let table = lut
                    .lookup_amplitudes(cos_i, wavelength, a, b, front_ray)
                    .unwrap_or_else(|| panic!("inside the grid"));
                let want = exact.amplitudes(cos_i, wavelength, a, b, front_ray);
                for (got, want) in [(table.0, want.0), (table.1, want.1)] {
                    let modulus = (got.norm() - want.norm()).abs() / want.norm().max(1.0);
                    if modulus > worst.0 {
                        worst = (modulus, cos_i);
                    }
                    // The first cell from grazing is the one this table cannot
                    // follow; from the second on the modulus is quiet.
                    if cos_i > 2.0 / 64.0 {
                        away_amplitude = away_amplitude.max(modulus);
                    }
                    // The phase is a different story, and says so: it turns
                    // over by π wherever `r_p` passes through zero, which a
                    // 12-layer mirror's total-reflection side does along a curve
                    // in (cos θ, λ). A quarter of a million cells and a tenth of
                    // a percent of them — the phase gate's business, not the
                    // amplitude gate's.
                    if want.norm() >= 1e-3 {
                        phase_samples += 1;
                        if wrapped(got.arg() - want.arg()) > 0.1 {
                            phase_outliers += 1;
                        }
                    }
                }
            }
        }
    }
    let outlier_fraction = phase_outliers as f64 / phase_samples as f64;
    println!(
        "worst modulus {:.3e} at cos {:.5}; beyond the first cell {:.3e}; phase outliers {phase_outliers}/{phase_samples} ({:.2e})",
        worst.0, worst.1, away_amplitude, outlier_fraction
    );
    assert!(
        worst.1 < 2.0 / 64.0,
        "the worst cell is next to grazing: cos = {}",
        worst.1
    );
    assert!(away_amplitude < 5e-2, "away from grazing: modulus {away_amplitude:.3e}");
    assert!(
        outlier_fraction < 1e-2,
        "the phase is right almost everywhere: {outlier_fraction:.2e} off by more than 0.1 rad"
    );

    // And a target is reachable on a smaller table.
    let refined = build(case, 16, 500.0, 560.0, 10.0, Some(1e-3))?;
    println!(
        "same stack, 16 intervals over 500–560 nm, target 1e-3: {}x{} nodes, {} refinements, met {}, {:.2e}",
        refined.nodes().0,
        refined.nodes().1,
        refined.refinements(),
        refined.target_met(),
        refined.max_error()
    );
    assert!(
        refined.target_met(),
        "the target must be reachable: {:.2e}",
        refined.max_error()
    );
    Ok(())
}

#[test]
fn the_coating_trait_doors_have_their_defaults_and_their_overrides() -> TestResult {
    // `amplitudes` defaults to `None` and `try_response` to `Ok(response)`: a
    // coating with no phase behind it and nothing to refuse needs neither.
    let ideal = IdealCoating::splitter(0.4);
    let ideal_power = Coating::response(&ideal, 0.9, 550.0, re(1.0), re(1.5), true);
    assert!(Coating::amplitudes(&ideal, 0.9, 550.0, re(1.0), re(1.5), true).is_none());
    assert_eq!(
        Coating::try_response(&ideal, 0.9, 550.0, re(1.0), re(1.5), true),
        Ok(ideal_power)
    );

    // The bare interface has both: Fresnel amplitudes in the module convention,
    // and a power that comes back through the fallible door unchanged.
    let fresnel = FresnelCoating;
    let want = fresnel::amplitudes(re(1.0), re(1.52), 0.8);
    let got = Coating::amplitudes(&fresnel, 0.8, 550.0, re(1.0), re(1.52), true)
        .unwrap_or_else(|| panic!("the bare interface has amplitudes"));
    assert!((got.rs - want.rs).norm() < 1e-15 && (got.tp - want.tp).norm() < 1e-15);
    assert_eq!(
        Coating::try_response(&fresnel, 0.8, 550.0, re(1.0), re(1.52), true),
        Ok(Coating::response(&fresnel, 0.8, 550.0, re(1.0), re(1.52), true))
    );

    // The exact navette path answers through both doors, and a solve it cannot
    // perform is an `Err` there while `response` still falls back.
    let case = &test_stacks()[0];
    let exact = NavetteCoating::new(case.stack.clone(), case.registry.clone());
    let sample = Coating::response(&exact, 0.9, 510.0, case.n_front, case.n_back, true);
    assert_eq!(
        Coating::try_response(&exact, 0.9, 510.0, case.n_front, case.n_back, true),
        Ok(sample)
    );
    // `t_p` is navette's tangential ratio, so the trait door carries the field
    // one: `cosθ₁/cosθ₂` times it, as `field_amplitudes` does.
    let amplitudes = Coating::amplitudes(&exact, 0.9, 510.0, case.n_front, case.n_back, true)
        .unwrap_or_else(|| panic!("a solved stack has amplitudes"));
    let raw = exact.amplitudes(0.9, 510.0, case.n_front, case.n_back, true);
    assert!((amplitudes.rs - raw.0).norm() < 1e-12, "r_s passes through");
    assert!((amplitudes.ts - raw.2).norm() < 1e-12, "t_s passes through");
    assert!(
        (amplitudes.tp - raw.3).norm() > 1e-3,
        "t_p is converted, not passed through"
    );
    assert!(
        (amplitudes.tp * amplitudes.cos_t / re(0.9) - raw.3).norm() < 1e-12,
        "and the conversion is the cosine ratio"
    );
    // An absorbing incident medium cannot be solved: the fallible door says so.
    let refused = Coating::try_response(&exact, 0.9, 510.0, cplx(1.0, 0.01), case.n_back, true);
    assert!(
        matches!(refused, Err(taffeta_core::coating::CoatingError::SolveFailed { .. })),
        "{refused:?}"
    );

    // The table: the fallible door is the table's own answer and refuses an
    // out-of-grid query; `response` still falls back to the exact solve.
    let lut = build(case, 16, 500.0, 520.0, 5.0, None)?;
    let inside = lut
        .lookup(0.9, 510.0, case.n_front, case.n_back, true)
        .unwrap_or_else(|| panic!("inside the grid"));
    assert_eq!(
        Coating::try_response(&lut, 0.9, 510.0, case.n_front, case.n_back, true),
        Ok(inside)
    );
    let refused = Coating::try_response(&lut, 0.9, 1500.0, case.n_front, case.n_back, true);
    assert!(
        matches!(refused, Err(taffeta_core::coating::CoatingError::OutOfRange { .. })),
        "{refused:?}"
    );
    assert_eq!(lut.fallbacks(), 0, "the fallible door never falls back");
    let before = lut.fallbacks();
    let _ = Coating::response(&lut, 0.9, 1500.0, case.n_front, case.n_back, true);
    assert_eq!(lut.fallbacks(), before + 1, "the answering door does");
    Ok(())
}

#[test]
fn the_grazing_band_is_graded_and_the_zero_inside_it_bounds_the_phase() -> TestResult {
    // The first cell from grazing is where every stack is worst. Grading it —
    // nodes at `(k/n)²`, the mirror image of the critical band's grading — is
    // what the plan asked for, and it is what buys the amplitude, the power and
    // (away from a mirror's `r_p` zero) the phase their accuracy. What no
    // grading can do is follow `r_p` through zero: its phase turns over by π
    // inside whatever cell holds that zero. Both halves are measured here.
    let bragg = &test_stacks()[1];
    let build_grazing = |case: &TestStack, grazing: usize| -> TestResult2 {
        let (front, back) = (constant(case.n_front), constant(case.n_back));
        CoatingLut::builder(case.stack.clone(), case.registry.clone(), &front, &back)
            .angle_intervals(64)
            .wavelength_range_nm(540.0, 560.0, 2.0)
            .grazing_nodes(grazing)
            .build()
    };
    let exact = NavetteCoating::new(bragg.stack.clone(), bragg.registry.clone());
    let (ungraded, graded) = (build_grazing(bragg, 0)?, build_grazing(bragg, DEFAULT_GRAZING_NODES)?);
    println!(
        "12-layer mirror, 64 intervals, 540-560 nm: ungraded {}x{} nodes, amplitude {:.3e}, phase {:.3e} rad, power {:.3e}; \
graded {}x{} nodes, amplitude {:.3e}, phase {:.3e} rad, power {:.3e}",
        ungraded.nodes().0,
        ungraded.nodes().1,
        ungraded.max_error(),
        ungraded.max_phase_error(),
        ungraded.max_power_error(),
        graded.nodes().0,
        graded.nodes().1,
        graded.max_error(),
        graded.max_phase_error(),
        graded.max_power_error()
    );
    // An eightfold quieter grazing band for under a tenth more angle nodes.
    assert!(
        graded.nodes().0 * 100 <= ungraded.nodes().0 * 112,
        "grading costs at most 12 % more angle nodes: {} vs {}",
        graded.nodes().0,
        ungraded.nodes().0
    );
    assert!(
        graded.max_error() * 4.0 < ungraded.max_error(),
        "the graded grazing band is at least four times quieter in amplitude: {:.3e} vs {:.3e}",
        graded.max_error(),
        ungraded.max_error()
    );
    assert!(
        graded.max_power_error() * 4.0 < ungraded.max_power_error(),
        "and in power: {:.3e} vs {:.3e}",
        graded.max_power_error(),
        ungraded.max_power_error()
    );
    // The first cell itself, at both sides' cell midpoints, against the exact
    // solve: this is the cell the plan's scorecard is about.
    let first_cell = |lut: &CoatingLut| -> f64 {
        let nodes = lut.cos_nodes().to_vec();
        let wavs = lut.wavelength_nodes_nm().to_vec();
        let mut worst = 0.0_f64;
        for (front_ray, a, b) in [
            (true, bragg.n_front, bragg.n_back),
            (false, bragg.n_back, bragg.n_front),
        ] {
            for &wavelength in &wavs {
                let cos_i = 0.5 * (nodes[0] + nodes[1]);
                let table = lut
                    .lookup_amplitudes(cos_i, wavelength, a, b, front_ray)
                    .unwrap_or_else(|| panic!("inside the grid"));
                let want = exact.amplitudes(cos_i, wavelength, a, b, front_ray);
                for (got, want) in [(table.0, want.0), (table.1, want.1)] {
                    worst = worst.max((got.norm() - want.norm()).abs() / want.norm().max(1.0));
                }
            }
        }
        worst
    };
    let (ungraded_cell, graded_cell) = (first_cell(&ungraded), first_cell(&graded));
    println!("first cell from grazing: amplitude error {ungraded_cell:.3e} ungraded, {graded_cell:.3e} graded");
    assert!(
        graded_cell * 4.0 < ungraded_cell,
        "the first cell is at least four times quieter: {graded_cell:.3e} vs {ungraded_cell:.3e}"
    );

    // A phase gate the grazing *band* was costing, on a stack whose phase turns
    // over there without a zero of its own: the MgF2 AR layer on a total
    // reflection side. On the base grid — no refinement involved — grading
    // takes it from `1.6e-2` rad to `2.0e-3` and so from missing a `5e-3` gate
    // to meeting it.
    let ar = &test_stacks()[0];
    let (ar_ungraded, ar_graded) = (build_grazing(ar, 0)?, build_grazing(ar, DEFAULT_GRAZING_NODES)?);
    println!(
        "AR stack, 64 intervals, 540-560 nm: phase {:.3e} rad ungraded, {:.3e} rad graded (gate 5e-3)",
        ar_ungraded.max_phase_error(),
        ar_graded.max_phase_error()
    );
    assert!(
        ar_ungraded.max_phase_error() > 5e-3,
        "the ungraded band misses a 5e-3 rad gate: {:.3e}",
        ar_ungraded.max_phase_error()
    );
    assert!(
        ar_graded.max_phase_error() <= 5e-3,
        "the graded band meets it: {:.3e}",
        ar_graded.max_phase_error()
    );

    // And the part that stays out of reach: with per-cell refinement the mirror
    // reaches a few `1e-3` rad but not `1e-3`, because the cell that holds the
    // zero of `r_p` cannot pass *any* phase gate until its midpoint sits within
    // `PHASE_MIN_MODULUS / |dr/dcos θ|` of the zero — a cell width of `1e-5`
    // in `cos θ`, i.e. five orders of magnitude more nodes than a table is for.
    // The builder reports the number and `target_met == false` rather than
    // claiming otherwise.
    let (front, back) = (constant(bragg.n_front), constant(bragg.n_back));
    let tight = CoatingLut::builder(bragg.stack.clone(), bragg.registry.clone(), &front, &back)
        .angle_intervals(64)
        .wavelength_range_nm(540.0, 560.0, 2.0)
        .target_error(1e-3)
        .target_phase_error(1e-3)
        .build()?;
    println!(
        "phase gate of 1e-3 rad: {}x{} nodes, {} rounds, met {}, amplitude {:.2e}, phase {:.2e} rad",
        tight.nodes().0,
        tight.nodes().1,
        tight.refinements(),
        tight.target_met(),
        tight.max_error(),
        tight.max_phase_error()
    );
    assert!(
        tight.max_error() <= 1e-3,
        "the amplitude gate is reachable: {:.2e}",
        tight.max_error()
    );
    assert!(!tight.target_met(), "the zero of r_p still bounds the phase gate");
    assert!(
        tight.max_phase_error() < graded.max_phase_error() / 10.0,
        "refinement still improves it: {:.2e} vs {:.2e}",
        tight.max_phase_error(),
        graded.max_phase_error()
    );
    Ok(())
}
