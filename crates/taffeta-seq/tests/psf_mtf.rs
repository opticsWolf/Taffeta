// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Point spread functions and modulation transfer functions, against the
//! diffraction limit, a known defocus, and Optiland 0.6.3.
//!
//! Three kinds of gate:
//!
//! 1. **The diffraction limit.** A clear pupil's MTF is
//!    `2/π(φ − cos φ sin φ)` and its Strehl ratio is exactly one. The residual a
//!    test sees is the pupil disc's *staircase* on the square grid — a rim of
//!    `2π·size/2` cells out of `π·size²/4` — which falls like `1/size^1.5`:
//!    measured 8.6e-3 at 32 samples, 3.0e-3 at 64, 8.9e-4 at 128, 3.5e-4 at 256.
//!    Each test states the sampling it uses, because that is what the tolerance
//!    is; nothing here converges faster than the mask does.
//! 2. **A known aberration.** A defocused perfect mirror has a wavefront
//!    `W₂₀·ρ²`, so Maréchal's `exp(−(2πσ)²)` bounds its Strehl ratio; the test
//!    takes `σ` from the traced wavefront and pins the two to a few percent.
//! 3. **Optiland.** The Cooke triplet's FFT MTF, geometric MTF and Strehl,
//!    printed by `docs/optiland_psf_mtf_oracle.py` on the same prescription
//!    `tests/optiland_cooke.rs` and `tests/seidel_zernike.rs` use.

mod common;
#[path = "support/sampled_mtf.rs"]
mod sampled_mtf;

use std::sync::Arc;

use taffeta_core::material::Vacuum;
use taffeta_core::nalgebra::Complex;
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Aperture, Conic, Surface, Vec2, interaction};
use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::analysis::{
    DiffractionPsf, GeometricPsf, JonesPupil, Mtf, MtfKind, PupilFunction, PupilPattern, Wavefront,
    diffraction_limited_mtf,
};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::Field;
use taffeta_seq::system::{ResolvedSystem, SeqSurface, SequentialSystem};

/// The primary wavelength of the tutorial prescription, in nm.
const PRIMARY_NM: f64 = 587.6;

#[test]
fn jones_pupil_combines_intensities_and_cancels_opposite_otf_phases() {
    let amplitude = Complex::new(std::f64::consts::FRAC_1_SQRT_2, 0.0);
    let left = JonesVector::new(amplitude, amplitude);
    let right = JonesVector::new(amplitude, -amplitude);
    let pupil = JonesPupil::new(
        2,
        &[left, right, left, right],
        Field::on_axis(),
        PRIMARY_NM,
        1.0,
        Vec2::new(0.2, 0.2),
    )
    .expect("valid Jones pupil");

    let psf = DiffractionPsf::from_jones_pupil(&pupil, 8).expect("valid FFT size");
    // At zero frequency the second component cancels. Its equal first
    // component at the Nyquist pixel makes the sagittal cut flat.
    for column in 0..8 {
        assert!((psf.at(column, 4) - 0.5).abs() < 1e-12);
    }
    let mtf = Mtf::diffraction_jones(&pupil);
    assert!((mtf.sagittal.values[0] - 1.0).abs() < 1e-12);
    assert!(mtf.sagittal.values[1].abs() < 1e-12);
    assert!((mtf.tangential.values[1] - 0.5).abs() < 1e-12);
}

/// The entrance pupil semi-diameter: Optiland's EPD is 10 mm.
const PUPIL_RADIUS_MM: f64 = 5.0;

/// The full field the Optiland oracle used, in degrees.
const FULL_FIELD_DEG: f64 = 20.0;

/// The tutorial's final prescription, `(radius_mm, thickness_mm, glass)`.
const TUTORIAL: [(f64, f64, &str); 6] = [
    (19.2459, 4.0, "n-sk16"),
    (-991.597, 2.48561, ""),
    (-35.6705, 4.0, "f2"),
    (23.7161, 1.0, ""),
    (995.722, 4.0, "n-sk16"),
    (-22.5734, 39.0944, ""),
];

/// The row of the aperture stop: Optiland's surface 4.
const STOP: usize = 3;

/// The tutorial's prescription as Optiland models it: no clear apertures at all,
/// so every sampled ray transmits and the pupil function's mask is the nominal
/// disc. That is the model the oracle prints its PSF and MTF for, and the model
/// `tests/seidel_zernike.rs` pins the Zernike fit on.
fn tutorial(catalogue: &taffeta_core::material::MaterialLibrary) -> ResolvedSystem {
    let mut builder = SystemBuilder::new();
    for (index, (radius, thickness, glass)) in TUTORIAL.into_iter().enumerate() {
        let mut row = Row::new(radius, thickness);
        if !glass.is_empty() {
            row = row.glass(glass);
        }
        if index != STOP {
            row = row.solve_semi_diameter();
        }
        builder = builder.row(row);
    }
    let mut system = builder
        .with_stop(STOP)
        .build(catalogue)
        .expect("the tutorial's prescription builds")
        .with_image_plane(39.0944, Some(40.0))
        .expect("the image plane is added");
    for surface in &mut system.surfaces {
        surface.surface.aperture = None;
    }
    system.resolve().expect("the tutorial's prescription resolves")
}

/// A paraboloid of `semi_diameter_mm` and a flat image plane. `conic` of −1 with
/// `radius_mm = −100` is a perfect on-axis imager at 50 mm, so the wavefront is a
/// sphere and the OPD vanishes: the aberration-free case, traced, not assumed.
fn parabola(semi_diameter_mm: f64, image_mm: f64) -> ResolvedSystem {
    let mut system = SequentialSystem::vacuum();
    let mirror = Surface::new(
        Arc::new(Conic::from_radius(-100.0, -1.0).expect("a parabola")),
        Arc::new(interaction::Reflective::default()),
    )
    .with_aperture(Aperture::circular(semi_diameter_mm));
    system.push(SeqSurface::new(mirror, Arc::new(Vacuum), image_mm));
    system.push(SeqSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::PassThrough)),
        Arc::new(Vacuum),
        0.0,
    ));
    system.resolve().expect("the parabola resolves")
}

fn parabola_launcher(system: &ResolvedSystem) -> Launcher<'_> {
    Launcher::new(system, common::D_LINE)
        .expect("the launcher builds")
        .with_pupil_radius(10.0)
        .with_mode(AimingMode::Paraxial)
}

/// Asserts `|actual − expected| ≤ tolerance · max(1, |expected|)`.
fn assert_close(actual: f64, expected: f64, tolerance: f64, what: &str) {
    let scale = expected.abs().max(1.0);
    assert!(
        (actual - expected).abs() <= tolerance * scale,
        "{what}: {actual:.12e} differs from {expected:.12e} by more than {tolerance:e} relative"
    );
}

#[test]
fn an_ideal_pupil_has_the_diffraction_limited_mtf_and_unit_strehl() {
    // 256 samples across the pupil: the disc's staircase alone is 3.5e-4, which
    // is what the 1e-3 below is measuring.
    let pupil = PupilFunction::ideal(256);
    let mtf = Mtf::diffraction(&pupil);
    assert_eq!(mtf.kind, MtfKind::Diffraction);
    assert_eq!(mtf.tangential.values.len(), 256);
    let cutoff = mtf.tangential.cutoff_cpmm;
    assert_close(mtf.sagittal.cutoff_cpmm, cutoff, 1e-12, "the two cutoffs");

    let mut worst: f64 = 0.0;
    for (index, frequency) in mtf.tangential.frequencies_cpmm.iter().enumerate() {
        let want = diffraction_limited_mtf(*frequency, cutoff);
        let tangential = mtf.tangential.values[index];
        let sagittal = mtf.sagittal.values[index];
        worst = worst.max((tangential - want).abs()).max((sagittal - want).abs());
        if index % 32 == 0 || index + 1 == 256 {
            println!(
                "  f/f_c {:6.3}: tangential {tangential:.9}, sagittal {sagittal:.9}, limit {want:.9}",
                frequency / cutoff
            );
        }
    }
    println!("  worst |MTF − 2/π(φ − cos φ sin φ)| = {worst:.3e} over 256 lags");
    assert!(
        worst < 1e-3,
        "the discrete disc's MTF differs from the continuous one by {worst:e}"
    );
    assert!((mtf.tangential.values[0] - 1.0).abs() < 1e-15, "MTF(0) is one");

    // Exact for the ideal pupil: the phase is zero, so every sample adds in phase
    // and the peak is the square of the transmitting count by construction.
    let psf = DiffractionPsf::from_pupil(&pupil, 256).expect("the PSF transforms");
    assert_close(psf.strehl, 1.0, 1e-12, "the Strehl ratio of a clear pupil");
    assert_eq!(psf.peak_index(), (128, 128), "the peak is the grid's centre");
    // Parseval: the energy of the transform is `grid²` times the pupil's, and the
    // peak normalisation divides by `transmitting²`, so the grid sums to
    // `grid²/transmitting`. A transform that lost or invented energy fails here.
    assert_close(
        psf.total(),
        (psf.grid_size * psf.grid_size) as f64 / pupil.transmitting as f64,
        1e-12,
        "Parseval's identity on the PSF grid",
    );
    println!(
        "  ideal pupil: Strehl {:.15}, peak at {:?}, total {:.6}",
        psf.strehl,
        psf.peak_index(),
        psf.total()
    );
}

#[test]
fn a_traced_parabola_is_aberration_free() {
    // The same claim on a system the tracer actually produced: a perfect
    // paraboloid images an axial bundle onto its focus, so every pupil sample's
    // OPD is a rounding error and the pupil function is the ideal mask.
    let system = parabola(20.0, 50.0);
    let launcher = parabola_launcher(&system);
    let wavefront = Wavefront::compute_with(&launcher, Field::on_axis(), PupilPattern::rectangular(128, 128))
        .expect("the wavefront computes");
    println!(
        "  parabola: rms {:e} waves, PV {:e} waves, {} of {} samples",
        wavefront.rms_waves.unwrap_or(f64::NAN),
        wavefront.peak_to_valley_waves.unwrap_or(f64::NAN),
        wavefront.used(),
        wavefront.samples.len()
    );
    assert!(
        wavefront.rms_waves.unwrap_or(f64::NAN) < 1e-6,
        "the wavefront must be flat"
    );

    let pupil = PupilFunction::compute(&launcher, Field::on_axis(), 128).expect("the pupil traces");
    assert_eq!(pupil.transmitting, disc_count(128), "the mask is the nominal disc");
    let psf = DiffractionPsf::from_pupil(&pupil, 256).expect("the PSF transforms");
    assert_close(psf.strehl, 1.0, 1e-6, "the Strehl ratio of a perfect parabola");

    let mtf = Mtf::diffraction(&pupil);
    let cutoff = mtf.tangential.cutoff_cpmm;
    let mut worst: f64 = 0.0;
    for (index, frequency) in mtf.tangential.frequencies_cpmm.iter().enumerate() {
        let want = diffraction_limited_mtf(*frequency, cutoff);
        worst = worst.max((mtf.tangential.values[index] - want).abs());
        worst = worst.max((mtf.sagittal.values[index] - want).abs());
    }
    println!(
        "  parabola: cutoff {cutoff:.6} cycles/mm, Strehl {:.9}, worst MTF error {worst:.3e}",
        psf.strehl
    );
    // 8.9e-4 is the 128-sample disc's own staircase; the trace adds 1e-6 waves.
    assert!(
        worst < 2e-3,
        "the traced parabola's MTF differs from the limit by {worst:e}"
    );
}

/// The number of cells of a `size × size` grid inside the unit disc, which is
/// the transmitting count of an unvignetted ideal pupil.
fn disc_count(size: usize) -> usize {
    let mut count = 0;
    for row in 0..size {
        for column in 0..size {
            let step = |index: usize| -1.0 + 2.0 * index as f64 / (size - 1) as f64;
            if step(column).hypot(step(row)) <= 1.0 {
                count += 1;
            }
        }
    }
    count
}

#[test]
fn a_known_defocus_has_the_maréchal_strehl_ratio() {
    // Wavefront `W(ρ) = W₂₀·ρ²` from a defocus `δ`: moving the image plane off the
    // parabola's focus measures the wavefront against a reference sphere of the
    // wrong radius. Maréchal's approximation `Strehl ≈ exp(−(2πσ)²)` with `σ` the
    // wavefront's RMS in waves is good to a few percent while `σ` is small, and
    // `σ = W₂₀/√12` for a pure defocus over the disc.
    //
    // `σ` is taken over the **disc**, the samples the pupil function keeps: the
    // rectangular pattern's corners are outside the pupil, and their OPD — which
    // is four times the rim's, since it goes as the angle squared — would
    // otherwise dominate the RMS of a wavefront the PSF never sees.
    let focus_mm = 50.0;
    let mut checked = 0;
    for defocus_um in [2.0_f64, 4.0, 8.0] {
        let defocus_mm = defocus_um * 1e-3;
        let system = parabola(20.0, focus_mm + defocus_mm);
        let launcher = parabola_launcher(&system);
        let pupil = PupilFunction::compute(&launcher, Field::on_axis(), 64).expect("the pupil traces");
        let psf = DiffractionPsf::from_pupil(&pupil, 256).expect("the PSF transforms");
        let wavefront = Wavefront::compute_with(&launcher, Field::on_axis(), PupilPattern::rectangular(64, 64))
            .expect("the wavefront computes");
        let disc: Vec<f64> = wavefront
            .samples
            .iter()
            .filter(|sample| sample.pupil.is_inside())
            .filter_map(|sample| sample.opd_waves)
            .collect();
        let mean = disc.iter().sum::<f64>() / disc.len() as f64;
        let sigma = (disc.iter().map(|opd| (opd - mean) * (opd - mean)).sum::<f64>() / disc.len() as f64).sqrt();
        let w20 = sigma * 12.0_f64.sqrt();
        let marechal = (-core::f64::consts::TAU * sigma * core::f64::consts::TAU * sigma).exp();
        // And the same claim from the physics: a defocus `δ` of a cone of
        // paraxial numerical aperture 0.2 is `W₂₀ = δ·NA²/(2λ)`, which is 2 % more
        // than the traced `1 − cos θ` form of the same defocus.
        let predicted = defocus_mm * 0.2_f64 * 0.2 / (2.0 * common::D_LINE * 1e-6);
        println!(
            "  defocus {defocus_um:4.1} µm: σ {sigma:.6} waves (W₂₀ {w20:.6}, δ·NA²/2λ gives {predicted:.6}), \
             Strehl {:.6}, Maréchal {marechal:.6}",
            psf.strehl
        );
        assert!(sigma > 0.01, "the defocus must actually wrong the wavefront");
        assert_close(w20, predicted, 2e-2, "W₂₀ against δ·NA²/2λ");
        let relative = (psf.strehl - marechal).abs() / marechal;
        assert!(
            relative < 0.03,
            "Strehl {:.6} against Maréchal {marechal:.6} ({relative:e})",
            psf.strehl
        );
        checked += 1;
    }
    assert_eq!(checked, 3);
}

#[test]
fn the_psf_transform_and_the_pupil_autocorrelation_agree() {
    // The two routes to the same number: the MTF is the normalized
    // autocorrelation of the pupil *and* the transform of the PSF. Here the
    // second is computed from the returned PSF grid by a direct sum (not by the
    // crate's FFT), so the test cannot pass by sharing a bug.
    let system = parabola(20.0, 50.002);
    let launcher = parabola_launcher(&system);
    let pupil = PupilFunction::compute(&launcher, Field::on_axis(), 64).expect("the pupil traces");
    let psf = DiffractionPsf::from_pupil(&pupil, 256).expect("the PSF transforms");
    let mtf = Mtf::diffraction(&pupil);
    let size = psf.grid_size;

    // Row and column sums first, so the direct transform is one phase per line.
    let rows: Vec<f64> = (0..size)
        .map(|row| (0..size).map(|column| psf.at(column, row)).sum())
        .collect();
    let columns: Vec<f64> = (0..size)
        .map(|column| (0..size).map(|row| psf.at(column, row)).sum())
        .collect();
    let total: f64 = rows.iter().sum();
    let transform = |lines: &[f64], lag: usize| -> f64 {
        let (mut real, mut imaginary) = (0.0_f64, 0.0_f64);
        for (index, value) in lines.iter().enumerate() {
            let phase = -core::f64::consts::TAU * (lag * index) as f64 / size as f64;
            let (sin, cos) = phase.sin_cos();
            real += value * cos;
            imaginary += value * sin;
        }
        real.hypot(imaginary) / total
    };

    let mut worst: f64 = 0.0;
    for lag in 0..16 {
        let tangential = transform(&rows, lag);
        let sagittal = transform(&columns, lag);
        worst = worst.max((tangential - mtf.tangential.values[lag]).abs());
        worst = worst.max((sagittal - mtf.sagittal.values[lag]).abs());
        if lag < 4 {
            println!(
                "  lag {lag}: transform {tangential:.9} vs autocorrelation {:.9}",
                mtf.tangential.values[lag]
            );
        }
    }
    println!("  worst difference over 16 lags: {worst:.3e}");
    assert!(
        worst < 1e-9,
        "the transform of the PSF and the autocorrelation differ by {worst:e}"
    );
}

#[test]
fn the_diffraction_mtf_ends_at_the_cutoff() {
    // The last lag is two pupil edges just touching, which is `1/(λ·F#)` in the
    // image space: the axis of a diffraction MTF has to end there. Checked two
    // ways — against a re-derivation from the traced rim rays, and against the
    // paraxial `F/#` of the parabola.
    let system = parabola(20.0, 50.0);
    let launcher = parabola_launcher(&system);
    let pupil = PupilFunction::compute(&launcher, Field::on_axis(), 64).expect("the pupil traces");
    let mtf = Mtf::diffraction(&pupil);

    // Independent: the two rim rays of each axis, traced here, are `2·sin θ`
    // apart across the pupil, and one full pupil of lag is `n·bandwidth/λ`.
    let wavelength_mm = common::D_LINE * 1e-6;
    let mut rim = [0.0_f64; 2];
    for (axis, a, b) in [
        (
            0usize,
            taffeta_seq::Pupil::new(-1.0, 0.0),
            taffeta_seq::Pupil::new(1.0, 0.0),
        ),
        (
            1usize,
            taffeta_seq::Pupil::new(0.0, -1.0),
            taffeta_seq::Pupil::new(0.0, 1.0),
        ),
    ] {
        let first = launcher.trace(Field::on_axis(), a).expect("the rim ray traces");
        let second = launcher.trace(Field::on_axis(), b).expect("the rim ray traces");
        let one = first.record_at_image(launcher.system()).expect("the image").direction;
        let two = second.record_at_image(launcher.system()).expect("the image").direction;
        // The image plane's normal is the optical axis for this mirror.
        rim[axis] = ((two - one) - taffeta_core::types::Vec3::z() * (two - one).z).norm();
    }
    println!(
        "  cutoff sagittal {:.6}, tangential {:.6} cycles/mm; rim cosines {:.9}, {:.9}",
        mtf.sagittal.cutoff_cpmm, mtf.tangential.cutoff_cpmm, rim[0], rim[1]
    );
    assert_close(
        mtf.sagittal.cutoff_cpmm,
        rim[0] / wavelength_mm,
        1e-12,
        "the sagittal cutoff",
    );
    assert_close(
        mtf.tangential.cutoff_cpmm,
        rim[1] / wavelength_mm,
        1e-12,
        "the tangential cutoff",
    );

    // And the physical reading: a 20 mm parabola at 50 mm is f/2.5, whose
    // `1/(λ·F#)` is 680.78 cycles/mm. The traced cone gives 674.04, 1 % less,
    // for two reasons that are both in the trace and neither in that formula:
    // a marginal ray's direction cosine is the sine of its angle, not its
    // tangent, and the rim ray leaves the *curved* mirror half a millimetre
    // nearer the axis than the vertex plane it was aimed through.
    let paraxial = 1.0 / (wavelength_mm * 2.5);
    assert_close(mtf.sagittal.cutoff_cpmm, paraxial, 2e-2, "the cutoff against 1/(λ·F#)");

    assert_close(
        *mtf.tangential.frequencies_cpmm.last().unwrap_or(&f64::NAN),
        mtf.tangential.cutoff_cpmm,
        1e-12,
        "the last lag's frequency",
    );
    assert!(
        mtf.tangential.values.last().copied().unwrap_or(1.0) < 1e-3,
        "the MTF vanishes there"
    );
    assert_eq!(mtf.tangential.values.len(), 64, "one lag per pupil sample");

    // An interpolated read at half the band, which is what a caller asking for
    // "the MTF at 337 cycles/mm" gets, against the closed form `φ = π/3`.
    let half = mtf.sagittal.cutoff_cpmm * 0.5;
    let (tangential, sagittal) = mtf.at(half);
    let want = diffraction_limited_mtf(half, mtf.sagittal.cutoff_cpmm);
    println!("  MTF at half the band: {tangential:.9} tangential, {sagittal:.9} sagittal (limit {want:.9})");
    assert!((tangential - want).abs() < 2e-3, "the interpolated half-band read");
    assert_close(want, 0.391_002_218_955_770_6, 1e-12, "2/π(π/3 − √3/4)");
    // And the limit curve of the same analysis, which is the reference a report
    // prints beside it: the same axis, the same cutoff.
    let limit = mtf.diffraction_limit();
    assert_eq!(limit.frequencies_cpmm, mtf.tangential.frequencies_cpmm);
    assert_close(limit.cutoff_cpmm, mtf.tangential.cutoff_cpmm, 0.0, "the limit's cutoff");
    assert_close(limit.values[0], 1.0, 1e-15, "the limit at zero frequency");
}

#[test]
fn the_geometric_psf_is_the_spot_density() {
    let system = tutorial(&common::dispersive_catalogue());
    let launcher = Launcher::new(&system, PRIMARY_NM)
        .expect("the launcher builds")
        .with_pupil_radius(PUPIL_RADIUS_MM);
    let psf = GeometricPsf::compute_with(
        &launcher,
        Field::angle_y(FULL_FIELD_DEG),
        64,
        PupilPattern::rectangular(80, 80),
    )
    .expect("the spot bins");
    let total: f64 = psf.samples.iter().sum();
    println!(
        "  geometric PSF: {} rays, {} cells of {:.6} mm, peak {:.4}, sum {total:.12}",
        psf.rays,
        psf.cells,
        psf.spacing_mm,
        psf.peak()
    );
    assert_close(total, 1.0, 1e-12, "the density normalisation");
    assert_eq!(psf.samples.len(), 64 * 64);
    assert!(psf.rays > 4000, "the disc holds most of an 80 × 80 grid");
    // The density integrates to one as well, by construction.
    let integrated: f64 = psf.density_per_mm2().iter().sum::<f64>() * psf.spacing_mm * psf.spacing_mm;
    assert_close(integrated, 1.0, 1e-12, "the integral of the density");
}
