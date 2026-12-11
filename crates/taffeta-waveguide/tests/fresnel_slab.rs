//! Cost of tracing Fresnel reflections at uncoated faces.
//!
//! An uncoated slab with every ray launched below the critical angle: each
//! face hit is a partial reflection (about 4 % at normal incidence), so the
//! tracer follows the reflected share until it is cut off. This is the path the
//! TIR-guided fixtures (`pupil_expansion`, `side_walls`) never take.
//!
//! Run with
//! `cargo test --release -p taffeta-waveguide --test fresnel_slab -- --ignored --nocapture`.

mod support;

use std::time::Instant;

use support::{air, n_glass};
use taffeta_core::{Ray, Vec3};
use taffeta_waveguide::{EdgeWalls, SlabBuilder, TraceConfig, Tracer};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn throughput_of_an_uncoated_slab_below_the_critical_angle() -> TestResult {
    let plate = SlabBuilder::new(n_glass(1.5), air(), 1.0)?
        .size(20.0, 20.0)?
        .walls(EdgeWalls::open())
        .build()?;
    let n = 50_000_usize;
    let rays: Vec<Ray> = (0..n)
        .map(|i| {
            // Internal angles 5..35 deg, all below the 41.8 deg critical
            // angle, spread in azimuth by the golden angle.
            let t = (5.0 + 30.0 * (i as f64) / (n as f64)).to_radians();
            let phi = (i as f64) * 2.399_963;
            Ray::new(
                Vec3::new(0.0, 0.0, 0.5),
                Vec3::new(t.sin() * phi.cos(), t.sin() * phi.sin(), t.cos()),
                support::LAMBDA_NM,
                1.0,
            )
        })
        .collect::<Result<_, _>>()?;
    let config = TraceConfig::default();
    let tracer = Tracer::new(&plate.scene, &config);
    let _ = tracer.trace(&rays)?; // warm-up

    let mut best = f64::INFINITY;
    let mut interactions = 0_u64;
    let mut out_energy = 0.0;
    for _ in 0..5 {
        let start = Instant::now();
        let results = tracer.trace(&rays)?;
        best = best.min(start.elapsed().as_secs_f64());
        interactions = results.iter().map(|r| u64::from(r.interactions)).sum();
        out_energy = results.iter().map(|r| r.escaped + r.delivered).sum::<f64>() / n as f64;
    }

    // Every ray leaves the plate one way or another; nothing is absorbed.
    assert!(out_energy > 1.0 - 1e-6, "energy out of the slab: {out_energy}");
    // The reflected share is traced, not dropped: more than one hit per ray.
    assert!(interactions > n as u64, "{interactions} interactions for {n} rays");

    println!(
        "fresnel slab: {n} rays, {interactions} interactions, best of 5 {:.3} ms = {:.0} rays/s, {:.2e} rays·hits/s, out {out_energy:.6}",
        best * 1e3,
        n as f64 / best,
        interactions as f64 / best
    );
    Ok(())
}
