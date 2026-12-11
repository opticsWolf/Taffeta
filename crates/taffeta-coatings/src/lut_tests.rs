//! The tests that prove the lookup table: agreement with an exact navette
//! solve, the critical-angle node, energy closure, the fallback counter, the
//! bare interface and the Jones matrices, plus the throughput comparison.

use super::*;

use std::sync::Arc;
use std::time::Instant;

use taffeta_core::coating::{Coating, FresnelCoating};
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
    Arc::new(Constant { name: "metal".to_string(), index: cplx(0.96, 6.69) })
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
    Constant { name: format!("n={:.6}", index.re), index }
}

/// A uniform cos θ grid from `lo` to `hi` in `intervals` cells.
fn uniform_cos(lo: f64, hi: f64, intervals: usize) -> Vec<f64> {
    (0..=intervals).map(|k| lo + (hi - lo) * k as f64 / intervals as f64).collect()
}

/// A table of `case` on the standard test grid, with an error target.
fn build(case: &TestStack, intervals: usize, first_nm: f64, last_nm: f64, step_nm: f64, target: Option<f64>) -> TestResult2 {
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

/// Max and RMS amplitude error of `lut` against the exact solve over `count`
/// random points inside its grid, both sides, plus the worst power error.
/// Returns `(max, rms, max_power)`.
fn amplitude_errors(
    lut: &CoatingLut,
    exact: &NavetteCoating,
    case: &TestStack,
    media: (Index, Index),
    count: usize,
    seed: u64,
) -> (f64, f64, f64) {
    let (cos_lo, cos_hi) = lut.cos_range();
    let (wav_lo, wav_hi) = lut.wavelength_range_nm();
    let mut rng = Rng::new(seed);
    let (mut worst, mut sum_sq, mut samples) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut worst_power = 0.0_f64;
    for _ in 0..count {
        let cos_i = rng.uniform(cos_lo.max(FIRST_COS), cos_hi);
        let wavelength = rng.uniform(wav_lo, wav_hi);
        for front in [true, false] {
            let (n1, n2) = if front { media } else { (media.1, media.0) };
            let table = lut
                .lookup_amplitudes(cos_i, wavelength, n1, n2, front)
                .unwrap_or_else(|| panic!("{}: the table must cover ({cos_i}, {wavelength} nm)", case.name));
            let want = exact.amplitudes(cos_i, wavelength, n1, n2, front);
            for (got, want) in [(table.0, want.0), (table.1, want.1), (table.2, want.2), (table.3, want.3)] {
                let delta = (got - want).norm();
                worst = worst.max(delta);
                sum_sq += delta * delta;
                samples += 1.0;
            }
            let got = lut.response(cos_i, wavelength, n1, n2, front);
            let want = exact.response(cos_i, wavelength, n1, n2, front);
            for (got, want) in [(got.rs, want.rs), (got.rp, want.rp), (got.ts, want.ts), (got.tp, want.tp)] {
                worst_power = worst_power.max((got - want).abs());
            }
        }
    }
    (worst, (sum_sq / samples).sqrt(), worst_power)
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
            let (n1, n2) = if front { (case.n_front, case.n_back) } else { (case.n_back, case.n_front) };
            let table = lut
                .lookup_amplitudes(0.0, 510.0, n1, n2, front)
                .unwrap_or_else(|| panic!("{}: grazing is a node", case.name));
            let want = exact.amplitudes(0.0, 510.0, n1, n2, front);
            for (got, want) in [(table.0, want.0), (table.1, want.1), (table.2, want.2), (table.3, want.3)] {
                assert!(got.re.is_finite() && got.im.is_finite(), "{}: {got:?}", case.name);
                assert!((got - want).norm() < 1e-12, "{}: {got:?} vs {want:?}", case.name);
            }
            // navette answers the limit to its own rounding at sin θ = 1.
            assert!((table.0 + 1.0).norm() < 1e-10, "{}: r_s = {:?}", case.name, table.0);
            assert!((table.1 - 1.0).norm() < 1e-10, "{}: r_p = {:?}", case.name, table.1);
            let power = lut.response(0.0, 510.0, n1, n2, front);
            assert!(power.rs.is_finite() && power.rp.is_finite() && power.ts.is_finite() && power.tp.is_finite());
            assert!((power.rs - 1.0).abs() < 1e-10 && (power.rp - 1.0).abs() < 1e-10, "{}: {power:?}", case.name);
            assert!(power.ts < 1e-10 && power.tp < 1e-10, "{}: {power:?}", case.name);
        }
        println!(
            "{}: {}x{} nodes, measured error {:.2e} over grazing..normal",
            case.name,
            lut.nodes().0,
            lut.nodes().1,
            lut.max_error()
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
        let (worst, rms, worst_power) = amplitude_errors(&lut, &exact, case, media, 1000, 0x5EED_0000 + k as u64);
        println!(
            "{}: {}x{} nodes, {} refinements, target_met {}, measured error {:.2e}; \
             1000 random points: max {worst:.2e}, rms {rms:.2e}, powers {worst_power:.2e}",
            case.name,
            lut.nodes().0,
            lut.nodes().1,
            lut.refinements(),
            lut.target_met(),
            lut.max_error(),
        );
        assert!(lut.target_met(), "{}: the target was not reached ({:.2e})", case.name, lut.max_error());
        assert!(worst <= 1e-4, "{}: max amplitude error {worst:.2e}", case.name);
        assert!(worst_power <= 2e-3, "{}: max power error {worst_power:.2e}", case.name);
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
    assert!((low - expected).abs() < 1e-12 && (high - expected).abs() < 1e-12, "{low}..{high}");
    assert!(
        lut.cos_nodes().contains(&expected),
        "the critical cosine must be a node to the last bit"
    );

    let exact = NavetteCoating::new(case.stack.clone(), case.registry.clone());
    let (n1, n2) = (case.n_back, case.n_front);
    // At the node itself the table is the solve, in all four channels.
    let table = lut.lookup_amplitudes(expected, 510.0, n1, n2, false).unwrap_or_else(|| panic!("inside the grid"));
    let want = exact.amplitudes(expected, 510.0, n1, n2, false);
    for (got, want) in [(table.0, want.0), (table.1, want.1), (table.2, want.2), (table.3, want.3)] {
        assert!((got - want).norm() < 1e-12, "the critical angle is a solve: {got:?} vs {want:?}");
    }
    // Power in the whole total-internal-reflection region is exact by
    // construction: R = 1 and T = 0 on both sides of the kink.
    for delta in [-0.2, -0.05, -0.01, -1e-3, 0.0, 1e-9, 1e-3, 0.01, 0.05] {
        let cos_i = expected + delta;
        let power = lut.response(cos_i, 510.0, n1, n2, false);
        if cos_i < expected {
            assert!((power.rs - 1.0).abs() < 1e-9 && (power.rp - 1.0).abs() < 1e-9, "{power:?}");
            assert!(power.ts < 1e-8 && power.tp < 1e-8, "{power:?}");
        }
        // R + T + A closes by construction everywhere, and A never goes
        // negative.
        let absorptance = 1.0 - 0.5 * (power.rs + power.rp) - 0.5 * (power.ts + power.tp);
        assert!(absorptance >= -1e-12, "{absorptance:e}");
    }
    // The amplitudes still track the solver to the accuracy of the graded
    // grid: 1e-3 rad of phase on a 1e-2-wide table is what a bilinear table
    // buys near a √ kink, and the power does not depend on it.
    for delta in [1e-3, 1e-2, -1e-3, -1e-2, -5e-2] {
        let cos_i = expected + delta;
        let table = lut.lookup_amplitudes(cos_i, 510.0, n1, n2, false).unwrap_or_else(|| panic!("inside the grid"));
        let want = exact.amplitudes(cos_i, 510.0, n1, n2, false);
        for (got, want) in [(table.0, want.0), (table.1, want.1), (table.2, want.2), (table.3, want.3)] {
            assert!((got - want).norm() < 1e-2, "at cos = {cos_i}: {got:?} vs {want:?}");
        }
    }
    // The two cells that touch the node are measured like every other cell:
    // the `√` phase inside them is large and stays large until a phase-aware
    // axis lands, so they are reported rather than hidden. Their error is part
    // of the table's own measure.
    let nodes = lut.cos_nodes();
    let at = nodes.iter().position(|c| *c == expected).unwrap_or_else(|| panic!("the critical cosine is a node"));
    for (label, cell) in [("below", at - 1), ("above", at)] {
        let (lo, hi) = (nodes[cell], nodes[cell + 1]);
        let mut worst = 0.0_f64;
        for k in 0..10 {
            // The cell midpoints the builder measures, so the two numbers are
            // the same measurement.
            let wavelength = 501.0 + 2.0 * k as f64;
            let cos_i = 0.5 * (lo + hi);
            let table = lut.lookup_amplitudes(cos_i, wavelength, n1, n2, false).unwrap_or_else(|| panic!("inside the grid"));
            let want = exact.amplitudes(cos_i, wavelength, n1, n2, false);
            for (got, want) in [(table.0, want.0), (table.1, want.1), (table.2, want.2), (table.3, want.3)] {
                worst = worst.max((got - want).norm());
            }
        }
        println!("cell {label} the critical angle [{lo:.12}, {hi:.12}] (width {:.1e}): error {worst:.2e}", hi - lo);
        assert!(worst.is_finite(), "{label}: {worst}");
        assert!(
            lut.max_error() + 1e-12 >= worst,
            "{label}: the reported {} must cover the measured {worst:e}",
            lut.max_error()
        );
    }
    Ok(())
}

#[test]
fn the_reported_error_covers_every_cell_including_the_kink() {
    // The builder's number is the maximum over the midpoints of all cells, on
    // both sides. Sweeping the same midpoints through the public doors must
    // reproduce it: a skipped cell — the cells at a critical angle were once
    // excluded — would show up here as a reported error smaller than the
    // measured one.
    let case = &test_stacks()[0];
    // No square-root grading, so the two cells that touch the critical node are
    // ordinary width and their error is by far the largest of the table: if the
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
    let mut worst_cell = (0.0, 0.0);
    for side in [true, false] {
        let (n1, n2) = if side { (case.n_front, case.n_back) } else { (case.n_back, case.n_front) };
        for i in 0..nodes.len() - 1 {
            for j in 0..wavelengths.len() - 1 {
                let (cos_i, wavelength) = (0.5 * (nodes[i] + nodes[i + 1]), 0.5 * (wavelengths[j] + wavelengths[j + 1]));
                let table = lut
                    .lookup_amplitudes(cos_i, wavelength, n1, n2, side)
                    .unwrap_or_else(|| panic!("every midpoint is inside the grid"));
                let want = exact.amplitudes(cos_i, wavelength, n1, n2, side);
                for (got, want) in [(table.0, want.0), (table.1, want.1), (table.2, want.2), (table.3, want.3)] {
                    let error = (got - want).norm();
                    if error > worst {
                        worst = error;
                        worst_cell = (cos_i, wavelength);
                    }
                }
            }
        }
    }
    println!(
        "swept every cell midpoint: worst {worst:.3e} at {worst_cell:?}; the builder reports {:.3e}",
        lut.max_error()
    );
    assert!(worst > 1e-2, "the kink cell must dominate this coarse table: {worst:e}");
    assert!(
        (lut.max_error() - worst).abs() <= 1e-9 * worst.max(1.0),
        "reported {:.6e} vs swept {worst:.6e}: a cell is not being measured",
        lut.max_error()
    );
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
        ("grazing from the front (air to glass)", 0.0, case.n_front, case.n_back, true),
        ("grazing from the back (glass to air)", 0.0, case.n_back, case.n_front, false),
        ("the critical angle from the back", critical, case.n_back, case.n_front, false),
    ];
    for (label, cos_i, n1, n2, front) in queries {
        let table = lut
            .lookup_amplitudes(cos_i, 510.0, n1, n2, front)
            .unwrap_or_else(|| panic!("{label}: inside the grid"));
        let want = exact.amplitudes(cos_i, 510.0, n1, n2, front);
        for (got, want) in [(table.0, want.0), (table.1, want.1), (table.2, want.2), (table.3, want.3)] {
            assert!(got.re.is_finite() && got.im.is_finite(), "{label}: {got:?}");
            assert!((got - want).norm() < 1e-12, "{label}: {got:?} vs {want:?}");
        }
        let power = lut.response(cos_i, 510.0, n1, n2, front);
        let want = exact.response(cos_i, 510.0, n1, n2, front);
        for (got, want) in [(power.rs, want.rs), (power.rp, want.rp), (power.ts, want.ts), (power.tp, want.tp)] {
            assert!(got.is_finite() && (got - want).abs() < 1e-12, "{label}: {got} vs {want}");
        }
        // Grazing reflects everything and transmits nothing; the critical angle
        // of the back side is total internal reflection, so the same holds.
        assert!((power.rs - 1.0).abs() < 1e-8 && (power.rp - 1.0).abs() < 1e-8, "{label}: {power:?}");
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
    for cos_i in [critical, critical - 1e-9, critical + 1e-9, critical - 1e-6, critical + 1e-6, critical - 1e-3, critical + 1e-3] {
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
                assert!(entry.norm() == 0.0, "cos = {cos_i}: the transmission is zero there, got {entry:?}");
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
            let matrix = lut.jones(cos_i, 510.0, false, side).prt_matrix(&k_in, &normal, &k_out, side);
            for entry in matrix.iter() {
                assert!(finite(*entry), "{side:?} PRT matrix at cos = {cos_i}: {entry:?}");
            }
        }
    }
    // Grazing, on the side whose exit medium still propagates a wave.
    for (cos_i, front) in [(0.0, true), (0.0, false)] {
        let (a, b) = if front { (case.n_front, case.n_back) } else { (case.n_back, case.n_front) };
        let reflect = lut.jones(cos_i, 510.0, front, Side::Reflect);
        for entry in [reflect.a, reflect.b, reflect.c, reflect.d] {
            assert!(finite(entry), "grazing, front = {front}: {entry:?}");
        }
        assert!((reflect.a.norm() - 1.0).abs() < 1e-8 && (reflect.d.norm() - 1.0).abs() < 1e-8, "{reflect:?}");
        // Nothing transmits at grazing, so `t_p·cosθ₁/cosθ₂` is the limit zero.
        let transmit = lut.jones(cos_i, 510.0, front, Side::Transmit);
        for entry in [transmit.a, transmit.b, transmit.c, transmit.d] {
            assert!(finite(entry), "grazing, front = {front}: {entry:?}");
            assert!(entry.norm() == 0.0, "grazing, front = {front}: {entry:?}");
        }
        // The power doors agree: R = 1, T = 0 at grazing, and no NaN.
        let power = lut.response(cos_i, 510.0, a, b, front);
        assert!((power.rs - 1.0).abs() < 1e-8 && (power.rp - 1.0).abs() < 1e-8, "{power:?}");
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
                let (n1, n2) = if front { (case.n_front, case.n_back) } else { (case.n_back, case.n_front) };
                let p = lut.response(cos_i, wavelength, n1, n2, front);
                let absorptance = 1.0 - 0.5 * (p.rs + p.rp) - 0.5 * (p.ts + p.tp);
                worst = worst.max((p.rs + p.ts + (1.0 - p.rs - p.ts)).abs() - 1.0);
                assert!(p.rs >= 0.0 && p.rp >= 0.0 && p.ts >= 0.0 && p.tp >= 0.0, "{p:?}");
                assert!(absorptance >= -1e-12, "{}: negative absorptance {absorptance:e}", case.name);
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
        assert!((t.d - want.tp).norm() < 1e-12, "t_p at {deg}: {:?} vs {:?}", t.d, want.tp);

        // Power follows the amplitudes and the flux factor.
        let power = lut.response(cos_i, 550.0, air, glass, true);
        assert!((power.rs - rs.norm_sqr()).abs() < 1e-12 && (power.rp - rp.norm_sqr()).abs() < 1e-12);
    }
    // Normal incidence: r_p = +r_s, and the Jones matrix of the bare interface
    // carries that sign pair — the convention's defining property.
    let m = lut.jones(1.0, 550.0, true, Side::Reflect);
    assert!(m.a.re < 0.0, "air to glass: r_s = {}", m.a.re);
    assert!((m.d.re - m.a.re).abs() < 1e-12, "r_p = {} must be +r_s = {}", m.d.re, m.a.re);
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
        assert!((field.d - tp * (cos_i / cos_t)).norm() < 1e-12, "{:?} at {deg}", field.d);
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
        assert!((transmit.d - tp * (cos_i / cos_t)).norm() < 1e-15, "{} at {cos_i}", transmit.d);
        // A diagonal matrix needs no off-diagonal terms, and the reflected
        // intensity is the diagonal's magnitude squared.
        assert_eq!(reflect.b, Index::new(0.0, 0.0));
        let power = lut.response(cos_i, 530.0, n1, n2, true);
        // The power comes from its own interpolation of R, not from |r|² of the
        // interpolated amplitude, so they agree to the interpolation error.
        assert!((reflect.a.norm_sqr() - power.rs).abs() < 1e-3, "{} vs {}", reflect.a.norm_sqr(), power.rs);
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
            let table = lut.lookup_amplitudes(cos_i, wavelength, n1, n2, true).unwrap_or_else(|| panic!("node"));
            let want = exact.amplitudes(cos_i, wavelength, n1, n2, true);
            for (got, want) in [(table.0, want.0), (table.1, want.1), (table.2, want.2), (table.3, want.3)] {
                assert!((got - want).norm() < 1e-12, "node ({cos_i}, {wavelength}): {got:?} vs {want:?}");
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
    assert!(fine.max_error() <= coarse.max_error(), "{} vs {}", fine.max_error(), coarse.max_error());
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
        let (n1, n2) = if front_ray { (case.n_front, case.n_back) } else { (case.n_back, case.n_front) };
        let p = lut.response(cos_i, wavelength, n1, n2, front_ray);
        checksum += p.rs + p.ts;
    }
    let table_ns = started.elapsed().as_secs_f64() / queries.len() as f64 * 1e9;

    let exact = NavetteCoating::new(case.stack.clone(), case.registry.clone()).with_cache_capacity(0);
    let exact_queries = &queries[..2_000];
    let started = Instant::now();
    for &(cos_i, wavelength, front_ray) in exact_queries {
        let (n1, n2) = if front_ray { (case.n_front, case.n_back) } else { (case.n_back, case.n_front) };
        let p = exact.response(cos_i, wavelength, n1, n2, front_ray);
        checksum += p.rs + p.ts;
    }
    let exact_ns = started.elapsed().as_secs_f64() / exact_queries.len() as f64 * 1e9;

    println!("lookup: {table_ns:.1} ns per response, exact navette {exact_ns:.1} ns, {:.0}x faster (checksum {checksum:.3})", exact_ns / table_ns);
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

    use taffeta_core::fresnel::Index;
    use taffeta_core::nalgebra::Matrix3;
    use taffeta_core::polarization::sp_basis;
    use taffeta_core::snell::Side;
    use taffeta_core::Vec3;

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
            Side::Transmit => (ts, tp * (Index::new(cos_i.abs().clamp(0.0, 1.0), 0.0) / cos_t(cos_i, n1, n2))),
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
                let new = lut.jones(cos_i, 550.0, true, side).prt_matrix(&k_in, &normal, &k_out, side);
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
                    assert!((p_old - p_new).norm() < 1e-15, "{name} {cos_i}: a transmission's axes agree");
                }
                for state in [
                    JonesVector::linear_horizontal(),
                    JonesVector::linear_45(),
                    JonesVector::circular_left(),
                ] {
                    let e_in = s_hat.map(|v| Index::new(v, 0.0)) * state.ex
                        + p_in.map(|v| Index::new(v, 0.0)) * state.ey;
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
