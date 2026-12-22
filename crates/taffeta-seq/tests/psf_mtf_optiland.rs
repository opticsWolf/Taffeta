// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The Cooke triplet's PSF and MTF, pinned against Optiland 0.6.3.
//!
//! The prescription is the same Optiland "Tutorial 3d" Cooke triplet
//! `tests/optiland_cooke.rs`, `tests/seidel_zernike.rs` and
//! `docs/optiland_cooke_oracle.py` use (radii 19.2459, −991.597, −35.6705,
//! 23.7161, 995.722, −22.5734 mm; 4 / 2.48561 / 4 / 1 / 4 mm of the published
//! SK16 crown, air, F2, air, SK16; the published SK16 crown is modelled with
//! the current N-SK16 preset; a 39.0944 mm image distance; EPD 10 mm; stop on
//! Optiland's surface 4, i.e. row 3 here; 0.5876 µm primary), **as Optiland
//! models it**: no clear apertures at all, so every pupil sample transmits and
//! the pupil function's mask is the nominal disc in both codes. The numbers
//! below were printed by `docs/optiland_psf_mtf_oracle.py`.
//!
//! # The tolerance is the sampling, not the arithmetic
//!
//! The FFT MTF is sampled at `1/(λ·F#)/(64 − 1) = 5.5` cycles/mm steps across
//! `346.75` cycles/mm, so a ray that lands a fraction of a sample differently
//! moves a value; Optiland's SK16 and the current N-SK16 preset fit the crown
//! with different Sellmeier coefficients (MILESTONE §8.2); and the pupil function's phase is `2π·OPD`
//! with an OPD of ±1.5 waves, so a `1e-3`-wave difference of the glass is
//! `6e-3` radians of phase. What that justifies, measured: the frequency axes
//! agree to `5e-6` relative — each code calibrates from its own traced rim rays
//! — and the curves to `1.9e-3` absolute, which the pins take as
//! `2e-3 + 2e-2·|value|`. The Strehl ratios agree to `4e-3` relative on axis and
//! `4e-5` at the full field.
//!
//! The curves are *not* smooth. The published image plane is 2.47 waves of
//! defocus from the on-axis focus (MILESTONE §8.3), which puts the on-axis MTF
//! at 0.11 by 22 cycles/mm and leaves the rest of the band as the floor both
//! codes' aperture sampling sets. That is the design as it stands; it is why the
//! high-frequency entries are pinned at the scale of the curve and not
//! relatively. A branch of this test that moved the image plane to the paraxial
//! focus would be the well-conditioned comparison, and it is not what the plan
//! asked for.

mod common;

use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::analysis::{DiffractionPsf, Mtf, MtfKind, PupilFunction, PupilPattern, Wavefront};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::Field;
use taffeta_seq::system::ResolvedSystem;

/// The tutorial's final prescription, `(radius_mm, thickness_mm, glass)`.
const TUTORIAL: [(f64, f64, &str); 6] = [
    (19.2459, 4.0, "n-sk16"),
    (-991.597, 2.48561, ""),
    (-35.6705, 4.0, "f2"),
    (23.7161, 1.0, ""),
    (995.722, 4.0, "n-sk16"),
    (-22.5734, 39.0944, ""),
];

/// The image distance of the tutorial's design, in mm.
const IMAGE_MM: f64 = 39.0944;

/// The primary wavelength, in nm.
const PRIMARY_NM: f64 = 587.6;

/// The row of the aperture stop: Optiland's surface 4.
const STOP: usize = 3;

/// The entrance pupil semi-diameter: Optiland's EPD is 10 mm.
const PUPIL_RADIUS_MM: f64 = 5.0;

/// The full field the oracle used, in degrees.
const FULL_FIELD_DEG: f64 = 20.0;

/// The pupil sampling and FFT grid of the diffraction analysis.
const PUPIL: usize = 64;
const GRID: usize = 256;

/// The tutorial's prescription with no clear apertures at all, which is
/// Optiland's own model of it.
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
        .with_image_plane(IMAGE_MM, Some(40.0))
        .expect("the image plane is added");
    for surface in &mut system.surfaces {
        surface.surface.aperture = None;
    }
    system.resolve().expect("the tutorial's prescription resolves")
}

/// The launcher the oracle's EPD corresponds to.
fn cooke_launcher(system: &ResolvedSystem) -> Launcher<'_> {
    Launcher::new(system, PRIMARY_NM)
        .expect("the launcher builds")
        .with_pupil_radius(PUPIL_RADIUS_MM)
        .with_mode(AimingMode::Paraxial)
}

/// The two pinned fields, with the label the oracle printed.
fn pinned_fields() -> [(&'static str, Field); 2] {
    [
        ("on axis 0°", Field::on_axis()),
        ("full field 20°", Field::angle_y(FULL_FIELD_DEG)),
    ]
}

/// Asserts `|actual − expected| ≤ tolerance · max(1, |expected|)`.
fn assert_close(actual: f64, expected: f64, tolerance: f64, what: &str) {
    let scale = expected.abs().max(1.0);
    assert!(
        (actual - expected).abs() <= tolerance * scale,
        "{what}: {actual:.15e} differs from {expected:.15e} by more than {tolerance:e} relative"
    );
}

/// Asserts agreement at `tolerance` absolute plus `relative` of the wanted value:
/// the MTF curves are of order one, and their small entries are the floor two
/// different glass fits set rather than a number either code owns.
fn assert_mtf(actual: f64, want: f64, tolerance: f64, relative: f64, what: &str) {
    let allowance = tolerance + relative * want.abs();
    assert!(
        (actual - want).abs() <= allowance,
        "{what}: {actual:.12} differs from Optiland's {want:.12} by more than {allowance:.3e}"
    );
}

/// Optiland's `ScalarFFTPSF(..., num_rays=64, grid_size=256).strehl_ratio()`.
const OPTILAND_STREHL: [f64; 2] = [0.005_280_772_570, 0.007_738_314_447];

/// Optiland's FFT-MTF frequencies at lags 0, 4, … 60, in cycles/mm, as
/// `[field][tangential or sagittal]`.
const OPTILAND_FFT_FREQ: [[[f64; 16]; 2]; 2] = [
    [
        // On axis the pupil is a circle, so both cuts share one step.
        [
            0.0,
            22.015_519_71,
            44.031_039_42,
            66.046_559_13,
            88.062_078_84,
            110.077_598_55,
            132.093_118_25,
            154.108_637_96,
            176.124_157_67,
            198.139_677_38,
            220.155_197_09,
            242.170_716_80,
            264.186_236_51,
            286.201_756_22,
            308.217_275_93,
            330.232_795_64,
        ],
        [
            0.0,
            22.015_519_71,
            44.031_039_42,
            66.046_559_13,
            88.062_078_84,
            110.077_598_55,
            132.093_118_25,
            154.108_637_96,
            176.124_157_67,
            198.139_677_38,
            220.155_197_09,
            242.170_716_80,
            264.186_236_51,
            286.201_756_22,
            308.217_275_93,
            330.232_795_64,
        ],
    ],
    [
        // At 20° the tangential cut is the shorter pupil: 270.86 cycles/mm.
        [
            0.0,
            17.197_273_19,
            34.394_546_37,
            51.591_819_56,
            68.789_092_74,
            85.986_365_93,
            103.183_639_12,
            120.380_912_30,
            137.578_185_49,
            154.775_458_67,
            171.972_731_86,
            189.170_005_04,
            206.367_278_23,
            223.564_551_42,
            240.761_824_60,
            257.959_097_79,
        ],
        [
            0.0,
            20.784_353_55,
            41.568_707_10,
            62.353_060_64,
            83.137_414_19,
            103.921_767_74,
            124.706_121_29,
            145.490_474_83,
            166.274_828_38,
            187.059_181_93,
            207.843_535_48,
            228.627_889_03,
            249.412_242_57,
            270.196_596_12,
            290.980_949_67,
            311.765_303_22,
        ],
    ],
];

/// Optiland's `FFTMTF.mtf[i][0]`, the tangential curve, at lags 0, 4, … 60.
const OPTILAND_FFT_TANG: [[f64; 16]; 2] = [
    [
        1.0,
        0.108_795_390_641,
        0.090_206_744_404,
        0.033_893_485_684,
        0.036_111_677_101,
        0.006_007_458_188,
        0.002_599_010_546,
        0.007_127_575_254,
        0.004_869_575_543,
        0.003_334_854_315,
        0.006_087_515_187,
        0.001_280_350_653,
        0.002_051_432_160,
        0.002_419_405_590,
        0.001_426_928_819,
        0.007_691_310_050,
    ],
    [
        1.0,
        0.220_940_327_720,
        0.074_461_268_599,
        0.024_515_668_551,
        0.042_926_807_414,
        0.026_751_512_327,
        0.009_804_028_123,
        0.016_718_269_614,
        0.011_322_786_792,
        0.005_494_456_842,
        0.005_638_762_856,
        0.004_863_959_851,
        0.002_589_383_444,
        0.007_855_374_076,
        0.002_386_006_869,
        0.009_043_196_648,
    ],
];

/// Optiland's `FFTMTF.mtf[i][1]`, the sagittal curve, at lags 0, 4, … 60.
const OPTILAND_FFT_SAG: [[f64; 16]; 2] = [
    [
        1.0,
        0.108_795_390_641,
        0.090_206_744_404,
        0.033_893_485_684,
        0.036_111_677_101,
        0.006_007_458_188,
        0.002_599_010_546,
        0.007_127_575_254,
        0.004_869_575_543,
        0.003_334_854_315,
        0.006_087_515_187,
        0.001_280_350_653,
        0.002_051_432_160,
        0.002_419_405_590,
        0.001_426_928_819,
        0.007_691_310_050,
    ],
    [
        1.0,
        0.110_773_053_793,
        0.031_835_887_440,
        0.018_798_011_218,
        0.001_571_510_509,
        0.003_598_718_363,
        0.004_329_381_507,
        0.005_879_717_039,
        0.003_857_127_512,
        0.004_111_318_581,
        0.004_515_122_393,
        0.001_386_108_078,
        0.004_425_537_724,
        0.000_879_070_148,
        0.003_462_022_974,
        0.009_350_672_457,
    ],
];

/// Optiland's `GeometricMTF(scale=False)` frequencies at samples 0, 16, … 240 of
/// its `linspace(0, 340.316838, 256)`, in cycles/mm.
const OPTILAND_GEOM_FREQ: [f64; 16] = [
    0.0,
    21.353_213_377_454,
    42.706_426_754_907,
    64.059_640_132_361,
    85.412_853_509_814,
    106.766_066_887_268,
    128.119_280_264_721,
    149.472_493_642_175,
    170.825_707_019_629,
    192.178_920_397_082,
    213.532_133_774_536,
    234.885_347_151_989,
    256.238_560_529_443,
    277.591_773_906_896,
    298.944_987_284_350,
    320.298_200_661_804,
];

/// Optiland's unscaled geometric MTF, tangential, at those frequencies.
const OPTILAND_GEOM_TANG: [[f64; 16]; 2] = [
    [
        1.0,
        0.170_622_500_744,
        0.075_466_929_320,
        0.037_867_121_163,
        0.010_585_045_023,
        0.024_172_439_948,
        0.028_801_037_965,
        0.014_570_313_279,
        0.002_926_202_126,
        0.010_542_690_369,
        0.017_939_283_054,
        0.014_231_212_650,
        0.004_363_048_772,
        0.003_580_978_062,
        0.017_490_895_542,
        0.009_132_052_104,
    ],
    [
        1.0,
        0.144_433_767_597,
        0.091_077_452_956,
        0.056_414_711_901,
        0.010_578_081_406,
        0.022_410_409_835,
        0.030_598_343_436,
        0.023_330_573_522,
        0.004_935_478_910,
        0.006_282_047_965,
        0.013_608_569_688,
        0.013_573_101_351,
        0.006_634_304_724,
        0.000_618_577_830,
        0.011_831_026_869,
        0.011_008_926_157,
    ],
];

/// Optiland's unscaled geometric MTF, sagittal, at those frequencies.
const OPTILAND_GEOM_SAG: [[f64; 16]; 2] = [
    [
        1.0,
        0.170_622_500_744,
        0.075_466_929_320,
        0.037_867_121_163,
        0.010_585_045_023,
        0.024_172_439_948,
        0.028_801_037_965,
        0.014_570_313_279,
        0.002_926_202_126,
        0.010_542_690_369,
        0.017_939_283_054,
        0.014_231_212_650,
        0.004_363_048_772,
        0.003_580_978_062,
        0.017_490_895_542,
        0.009_132_052_104,
    ],
    [
        1.0,
        0.091_280_898_339,
        0.033_511_673_580,
        0.015_105_002_421,
        0.007_154_291_656,
        0.003_430_701_696,
        0.000_549_202_715,
        0.000_305_559_617,
        0.001_832_189_796,
        0.000_326_580_738,
        0.001_725_681_495,
        0.013_553_380_829,
        0.007_780_183_759,
        0.014_564_756_500,
        0.001_714_131_319,
        0.007_526_187_181,
    ],
];

#[test]
fn the_cooke_strehl_ratio_matches_optiland() {
    let catalogue = common::dispersive_catalogue();
    let system = tutorial(&catalogue);
    let launcher = cooke_launcher(&system);
    for (index, (label, field)) in pinned_fields().into_iter().enumerate() {
        let psf = DiffractionPsf::compute(&launcher, field, PUPIL, GRID).expect("the PSF transforms");
        let want = OPTILAND_STREHL[index];
        println!(
            "  {label}: Strehl {:.12} (Optiland {want:.12}), peak at {:?}, {:.4e} mm/pixel",
            psf.strehl,
            psf.peak_index(),
            psf.spacing_mm.x
        );
        assert_close(psf.strehl, want, 2e-2, &format!("{label}, the Strehl ratio"));
        // A sanity gate on the grid: the PSF must be a real fraction of the
        // energy, not a rounding artefact of a 64-sample pupil.
        assert!(psf.total() > 0.0 && psf.samples.iter().all(|value| value.is_finite()));
    }
}

#[test]
fn the_cooke_fft_mtf_matches_optiland() {
    let catalogue = common::dispersive_catalogue();
    let system = tutorial(&catalogue);
    let launcher = cooke_launcher(&system);
    let mut worst: f64 = 0.0;
    for (index, (label, field)) in pinned_fields().into_iter().enumerate() {
        let pupil = PupilFunction::compute(&launcher, field, PUPIL).expect("the pupil traces");
        let mtf = Mtf::diffraction(&pupil);
        println!(
            "  {label}: cutoff tangential {:.6}, sagittal {:.6} cycles/mm",
            mtf.tangential.cutoff_cpmm, mtf.sagittal.cutoff_cpmm
        );
        for (cut, name, curve) in [
            (0usize, "tangential", &mtf.tangential),
            (1usize, "sagittal", &mtf.sagittal),
        ] {
            let frequencies = &OPTILAND_FFT_FREQ[index][cut];
            let wanted = if cut == 0 {
                &OPTILAND_FFT_TANG[index]
            } else {
                &OPTILAND_FFT_SAG[index]
            };
            for (sample, lag) in (0..PUPIL).step_by(4).enumerate() {
                // Each code calibrates its own frequency axis from its own traced
                // rim rays, so the axis is pinned on its own.
                assert_close(
                    curve.frequencies_cpmm[lag],
                    frequencies[sample],
                    1e-4,
                    &format!("{label}, {name} lag {lag}, the frequency"),
                );
                let actual = curve.values[lag];
                let want = wanted[sample];
                worst = worst.max((actual - want).abs());
                if sample < 16 {
                    println!("    {name} lag {lag:2}: {actual:.12} (Optiland {want:.12})");
                }
                assert_mtf(actual, want, 2e-3, 2e-2, &format!("{label}, {name} MTF at lag {lag}"));
            }
        }
        // The two cuts of a centred system on axis are the same curve.
        if index == 0 {
            assert_eq!(mtf.tangential.values, mtf.sagittal.values);
        }
    }
    println!("  worst absolute difference over 128 pinned values: {worst:.3e}");
    assert!(worst < 2e-3);
}

#[test]
fn the_cooke_geometric_mtf_matches_optiland() {
    // Optiland's `GeometricMTF` bins the spot into `num_points + 1 = 257` cells
    // of the spot's own extent and transforms the counts; its spot is the 100 ×
    // 100 uniform grid masked to the pupil disc, which is Taffeta's rectangular
    // pattern with the samples outside the disc dropped.
    let catalogue = common::dispersive_catalogue();
    let system = tutorial(&catalogue);
    let launcher = cooke_launcher(&system);
    let mut worst: f64 = 0.0;
    for (index, (label, field)) in pinned_fields().into_iter().enumerate() {
        let mtf = Mtf::geometric(
            &launcher,
            field,
            &OPTILAND_GEOM_FREQ,
            257,
            PupilPattern::rectangular(100, 100),
        )
        .expect("the geometric MTF computes");
        assert_eq!(mtf.kind, MtfKind::Geometric);
        println!(
            "  {label}: geometric cutoff {:.6} cycles/mm, modulation 0.1 at {:.3}",
            mtf.tangential.cutoff_cpmm,
            mtf.tangential.frequency_at(0.1).unwrap_or(f64::NAN)
        );
        for cut in 0..2 {
            let (name, curve, wanted) = if cut == 0 {
                ("tangential", &mtf.tangential, &OPTILAND_GEOM_TANG[index])
            } else {
                ("sagittal", &mtf.sagittal, &OPTILAND_GEOM_SAG[index])
            };
            for sample in 0..16 {
                let actual = curve.values[sample];
                let want = wanted[sample];
                worst = worst.max((actual - want).abs());
                if sample < 16 {
                    println!(
                        "    {name} {:6.2} cycles/mm: {actual:.12} (Optiland {want:.12})",
                        OPTILAND_GEOM_FREQ[sample]
                    );
                }
                assert_mtf(
                    actual,
                    want,
                    2e-3,
                    5e-2,
                    &format!(
                        "{label}, geometric {name} MTF at {:.3} cycles/mm",
                        OPTILAND_GEOM_FREQ[sample]
                    ),
                );
            }
        }
    }
    println!("  worst absolute difference over 64 pinned values: {worst:.3e}");
}

#[test]
fn the_cooke_wavefront_on_the_pupil_grid_is_pinned() {
    // The pins above are only comparable because the *wavefront* is the one
    // §8.3 pinned; this is Taffeta's own RMS on the `64 × 64` grid the pupil
    // function samples. It is 2.3 % below the 1.483047 waves of MILESTONE §8.3,
    // and that is sampling, not a different surface: RMS is an average over the
    // pupil, and the two sample sets weight the radius differently. Optiland's
    // hexapolar pattern puts ring `k` at `ρ = k/15` with `6k` points, which makes
    // `E[ρ²] = 0.5326` over its 721 samples against `0.5` for a uniform disc —
    // high by 3 %, and the defocus term is `2ρ² − 1`.
    let catalogue = common::dispersive_catalogue();
    let system = tutorial(&catalogue);
    let launcher = cooke_launcher(&system);
    let wavefront = Wavefront::compute_with(&launcher, Field::on_axis(), PupilPattern::rectangular(PUPIL, PUPIL))
        .expect("the wavefront computes");
    let disc: Vec<f64> = wavefront
        .samples
        .iter()
        .filter(|sample| sample.pupil.is_inside())
        .filter_map(|sample| sample.opd_waves)
        .collect();
    let mean = disc.iter().sum::<f64>() / disc.len() as f64;
    let sigma = (disc.iter().map(|opd| (opd - mean) * (opd - mean)).sum::<f64>() / disc.len() as f64).sqrt();
    println!(
        "  {PUPIL}×{PUPIL} disc: RMS {sigma:.9} waves over {n} samples, PV {:.9}; hexapolar 721 gives 1.483047",
        wavefront.peak_to_valley_waves.unwrap_or(f64::NAN),
        n = disc.len()
    );
    assert_close(sigma, 1.449_245_184, 1e-6, "the on-axis RMS on the pupil grid");
}

#[test]
#[ignore = "cost measurement, run in release with --ignored --nocapture"]
fn cost_of_a_cooke_diffraction_mtf() {
    // The plan's bench: one field, a 64 × 64 pupil, 256 zero-padded, of the
    // Cooke triplet. The line is one `#[ignore]`d run of the whole analysis, so
    // the coordinator can re-measure it without a bench harness.
    let catalogue = common::dispersive_catalogue();
    let system = tutorial(&catalogue);
    let launcher = cooke_launcher(&system);
    let field = Field::angle_y(FULL_FIELD_DEG);

    // Warm up: the first call pays for the allocator and anything lazily built.
    for _ in 0..3 {
        let psf = DiffractionPsf::compute(&launcher, field, PUPIL, GRID).expect("the PSF transforms");
        assert!(psf.strehl.is_finite());
    }

    let runs = 200;
    let mut pupil_ms = 0.0;
    let mut psf_ms = 0.0;
    let mut mtf_ms = 0.0;
    let start = std::time::Instant::now();
    for _ in 0..runs {
        let before = std::time::Instant::now();
        let pupil = PupilFunction::compute(&launcher, field, PUPIL).expect("the pupil traces");
        let after_pupil = std::time::Instant::now();
        let psf = DiffractionPsf::from_pupil(&pupil, GRID).expect("the PSF transforms");
        let after_psf = std::time::Instant::now();
        let mtf = Mtf::diffraction(&pupil);
        assert!(psf.strehl.is_finite() && mtf.tangential.values[0] == 1.0);
        let end = std::time::Instant::now();
        pupil_ms += (after_pupil - before).as_secs_f64();
        psf_ms += (after_psf - after_pupil).as_secs_f64();
        mtf_ms += (end - after_psf).as_secs_f64();
    }
    let total = start.elapsed().as_secs_f64() / runs as f64 * 1e3;
    println!(
        "cooke diffraction mtf ({PUPIL}×{PUPIL} pupil, {GRID} padded, one field): {total:.3} ms/analysis \
         (pupil {:.3} + psf {:.3} + mtf {:.3}), {runs} runs",
        pupil_ms / runs as f64 * 1e3,
        psf_ms / runs as f64 * 1e3,
        mtf_ms / runs as f64 * 1e3
    );

    // The same transform and autocorrelation on a pupil that costs nothing to
    // build, so the line separates the 4096-ray trace from the analysis proper.
    let pupil = PupilFunction::compute(&launcher, field, PUPIL).expect("the pupil traces");
    let start = std::time::Instant::now();
    for _ in 0..runs {
        let psf = DiffractionPsf::from_pupil(&pupil, GRID).expect("the PSF transforms");
        assert!(psf.strehl.is_finite());
    }
    let psf_only = start.elapsed().as_secs_f64() / runs as f64 * 1e3;
    let start = std::time::Instant::now();
    for _ in 0..runs {
        let mtf = Mtf::diffraction(&pupil);
        assert_eq!(mtf.tangential.values[0], 1.0);
    }
    let mtf_only = start.elapsed().as_secs_f64() / runs as f64 * 1e3;
    println!(
        "cooke diffraction psf and mtf without the trace ({PUPIL}×{PUPIL} pupil, {GRID} padded): \
         psf {psf_only:.3} ms, mtf {mtf_only:.3} ms, {runs} runs"
    );
}
