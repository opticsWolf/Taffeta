//! Shared fixtures and geometric predictions for the waveguide tests.
//!
//! The predictions here come from the geometry alone, independently of the
//! tracer: the tests compare a trace against a closed-form series or a small
//! hand-rolled loop, never against the engine's own bookkeeping.

#![allow(dead_code)]

pub mod bench;
pub mod fingerprint;
pub mod oracle;
pub mod planes;

use std::sync::Arc;

use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, OrderEfficiency, TableEfficiency};
use taffeta_core::material::Constant;
use taffeta_core::{Aperture, Frame, Material, Surface, Vec3};
use taffeta_waveguide::{EdgeWalls, Face, GratingSpec, Plate, SceneSurface, SlabBuilder, SourceGrid};

/// Vacuum wavelength used by every test, nm.
pub const LAMBDA_NM: f64 = 532.0;
/// In-/out-coupler period, mm: `λ/Λ = 1.4`, so `n sin θ = 1.4` in n = 1.8.
pub const PERIOD_MM: f64 = 380e-6;
/// Plate index of the diffractive tests.
pub const N_PLATE: f64 = 1.8;
/// Plate thickness of the expansion fixture, mm.
pub const THICKNESS: f64 = 1.0;
/// Face half-width of the expansion fixture, mm.
pub const HALF_WIDTH: f64 = 12.0;
/// Launch x of the expansion fixture, mm.
pub const IN_X: f64 = 1.0;
/// Start of the out-coupler footprint, mm.
pub const OUT_FROM: f64 = 2.0;
/// End of the out-coupler footprint, mm.
pub const OUT_TO: f64 = 12.0;
/// Eye-relief plane of the fixtures, mm.
pub const DETECTOR_Z: f64 = 5.0;

/// Air.
pub fn air() -> Arc<dyn Material> {
    Arc::new(Constant::real("air", 1.0))
}

/// A non-dispersive plate material.
pub fn n_glass(n: f64) -> Arc<dyn Material> {
    Arc::new(Constant::real(format!("glass{n}"), n))
}

/// Tangential optical momentum the in-coupler adds, `λ/Λ`.
pub fn grating_momentum() -> f64 {
    LAMBDA_NM * 1e-6 / PERIOD_MM
}

/// Sine of the guided angle inside the plate: `λ/(nΛ)`.
pub fn guided_sin() -> f64 {
    grating_momentum() / N_PLATE
}

/// Tangent of the guided angle: the x run per unit z inside the plate.
pub fn guided_tan() -> f64 {
    let sin = guided_sin();
    sin / (1.0 - sin * sin).sqrt()
}

/// A fixed efficiency table.
pub fn table(pairs: Vec<(i32, f64)>) -> Arc<dyn OrderEfficiency> {
    Arc::new(TableEfficiency { orders: pairs })
}

/// Where a ray bouncing between `z = 0` and `z = thickness` meets the faces,
/// and where it finally leaves through `x = half_width`.
///
/// `start_z` and the direction cosines are given against the plate normal.
/// Returns the face hits as `(x, z)` and the exit point.
pub fn light_pipe(
    thickness: f64,
    half_width: f64,
    start_z: f64,
    sin_theta: f64,
    cos_theta: f64,
) -> (Vec<(f64, f64)>, (f64, f64, f64)) {
    let mut hits = Vec::new();
    let mut x = 0.0;
    let mut z = start_z;
    let mut dz = cos_theta;
    for _ in 0..1000 {
        let target = if dz > 0.0 { thickness } else { 0.0 };
        let t = (target - z) / dz;
        let next_x = x + sin_theta * t;
        if next_x > half_width {
            let t_edge = (half_width - x) / sin_theta;
            return (hits, (half_width, 0.0, z + dz * t_edge));
        }
        hits.push((next_x, target));
        x = next_x;
        z = target;
        dz = -dz;
    }
    (hits, (x, 0.0, z))
}

/// The geometric out-coupler series: `Σ η(1 − η)^k` for `n` hits.
pub fn geometric_total(eta: f64, n: usize) -> f64 {
    let mut remaining = 1.0;
    let mut total = 0.0;
    for _ in 0..n {
        let out = remaining * eta;
        total += out;
        remaining -= out;
    }
    total
}

/// The x positions where the guided beam meets the out-coupler of the
/// expansion fixture, from the geometry only.
pub fn out_couple_positions() -> Vec<f64> {
    let step = 2.0 * THICKNESS * guided_tan();
    let mut out = Vec::new();
    let mut x = IN_X + THICKNESS * guided_tan();
    while x <= HALF_WIDTH {
        if x >= OUT_FROM {
            out.push(x);
        }
        x += step;
    }
    out
}

/// The 1-D pupil-expansion fixture.
///
/// An in-coupler on the bottom face at `IN_X` sends the beam in with unit
/// efficiency, the top face carries a single out-coupler from [`OUT_FROM`] to
/// [`OUT_TO`] with the given efficiency model, and a detector plane at
/// [`DETECTOR_Z`] catches the out-coupled beams. Returns the plate and the
/// detector's surface id.
///
/// # Errors
/// Propagates builder errors.
pub fn expansion_plate(out_efficiency: Arc<dyn OrderEfficiency>) -> Result<(Plate, usize), taffeta_waveguide::Error> {
    // The guided beam that overshoots the out-coupler leaves through the open
    // rim and is measured in `escaped`; the edge walls of a default plate would
    // stop it instead (see `tests/side_walls.rs`).
    expansion_plate_with_rim(out_efficiency, EdgeWalls::open())
}

/// The same fixture with a chosen edge treatment.
///
/// The default rim is absorbing, so the guided leftover is booked as loss at
/// the edge instead of escaping — the delivered series is the same either way.
///
/// # Errors
/// Propagates builder errors.
pub fn expansion_plate_with_rim(
    out_efficiency: Arc<dyn OrderEfficiency>,
    walls: EdgeWalls,
) -> Result<(Plate, usize), taffeta_waveguide::Error> {
    let in_coupler = GratingSpec::with_table(
        Aperture::rectangular(0.5, 3.0).decentered(IN_X, 0.0),
        PERIOD_MM,
        0.0,
        vec![(1, 1.0)],
    )?;
    let out_coupler = GratingSpec::new(
        Aperture::rectangular((OUT_TO - OUT_FROM) / 2.0, 3.0).decentered((OUT_TO + OUT_FROM) / 2.0, 0.0),
        PERIOD_MM,
        0.0,
        vec![-1],
        out_efficiency,
    )?;
    let mut plate = SlabBuilder::new(n_glass(N_PLATE), air(), THICKNESS)?
        .size(HALF_WIDTH, 3.0)?
        .region(Face::Bottom, in_coupler)
        .region(Face::Top, out_coupler)
        .walls(walls)
        .build()?;
    let detector = plate.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, DETECTOR_Z))?)
                // Only the eyebox window: light leaving through the open plate
                // edge has missed the eye and must stay in the escaped bucket.
                .with_aperture(
                    Aperture::rectangular((OUT_TO - OUT_FROM) / 2.0, 3.0).decentered((OUT_TO + OUT_FROM) / 2.0, 0.0),
                ),
            air(),
            air(),
        )
        .detector()
        .named("detector"),
    );
    Ok((plate, detector))
}

/// A single on-axis ray launched into the expansion fixture's in-coupler.
///
/// # Errors
/// Propagates source construction errors.
pub fn expansion_source() -> Result<SourceGrid, taffeta_waveguide::Error> {
    SourceGrid::new(Vec3::new(IN_X, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])
}
