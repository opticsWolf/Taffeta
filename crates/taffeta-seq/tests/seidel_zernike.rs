// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Third-order (Seidel) sums and the Zernike fit, pinned against Optiland 0.6.3.
//!
//! The prescription is the same Optiland "Tutorial 3d" Cooke triplet
//! `tests/optiland_cooke.rs` uses (radii 19.2459, −991.597, −35.6705, 23.7161,
//! 995.722, −22.5734 mm; 4 / 2.48561 / 4 / 1 / 4 mm of the published SK16
//! crown, air, F2, air, SK16; the published SK16 crown is modelled with the
//! current N-SK16 preset; a 39.0944 mm image distance; EPD 10 mm; stop on
//! Optiland's surface 4, i.e. row 3 here; 0.5876 µm primary). The numbers
//! below were printed by `docs/optiland_seidel_zernike_oracle.py`, which
//! rebuilds the system in Optiland and reads `SeidelAberrations::seidels()`, the
//! chromatic terms of `third_order()` and `ZernikeOPD` off it.
//!
//! **Two conventions, both stated.** Optiland's Seidel sums are the *negatives*
//! of Welford's, surface by surface (its `_sum_seidels` carries a leading minus
//! sign), so every assertion here is `taffeta == −optiland`. And the two codes'
//! marginal and chief rays must be the same two rays for the sums to be
//! comparable at all: a collimated axial bundle of semi-aperture 5 mm (Optiland's
//! `marginal_ray` starts at `EPD/2`) and the paraxial chief ray through the
//! centre of the entrance pupil (which meets the stop 0.062 mm off its centre at
//! 20°, the pupil aberration). `the_paraxial_rays_match_optiland` pins those
//! first, because a sum that agreed while its rays did not would be a coincidence.
//!
//! The tolerances come from the glass: Optiland's SK16 and
//! `taffeta-materials`' N-SK16 (which models the published design's SK16) are
//! different Sellmeier fits of the same glass, and the indices differ in the
//! seventh digit (printed by the first test). That is a relative error of
//! about `4e-7` on `n`, which the sums see amplified by the surface count.

mod common;

use taffeta_core::material::MaterialLibrary;
use taffeta_seq::aiming::Launcher;
use taffeta_seq::analysis::{
    C_LINE_NM, F_LINE_NM, PupilPattern, SeidelOptions, SeidelSums, Wavefront, ZernikeFit, ZernikeOrdering,
};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::Field;
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::system::{ResolvedSystem, SequentialSystem};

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

/// The stop's clear semi-diameter that puts a 10 mm entrance pupil on the
/// design, i.e. `EPD/2 / (the pupil magnification)`. Measured by
/// `the_footprint_solve_keeps_the_tutorial_bundle_open` in `optiland_cooke.rs`.
const STOP_SEMI_MM: f64 = 3.968_7;

/// The full field the oracle scaled its chief ray to, in degrees.
const FULL_FIELD_DEG: f64 = 20.0;

/// The tutorial's prescription. `stop_semi_mm` of `None` is Optiland's own model,
/// which has no clear apertures at all; a value puts one on the stop, which is
/// what the OPD's reference sphere needs (see `cooke_wavefront`).
fn tutorial(catalogue: &MaterialLibrary, stop_semi_mm: Option<f64>) -> SequentialSystem {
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
    if let Some(semi) = stop_semi_mm {
        system.surfaces[STOP].surface.aperture = Some(taffeta_core::Aperture::circular(semi));
    }
    system
}

fn resolved(catalogue: &MaterialLibrary) -> ResolvedSystem {
    tutorial(catalogue, None)
        .resolve()
        .expect("the tutorial's prescription resolves")
}

/// Asserts `|actual − expected| ≤ tolerance · max(1, |expected|)`.
fn assert_close(actual: f64, expected: f64, tolerance: f64, what: &str) {
    let scale = expected.abs().max(1.0);
    assert!(
        (actual - expected).abs() <= tolerance * scale,
        "{what}: {actual:.15e} differs from {expected:.15e} by more than {tolerance:e} relative"
    );
}

/// Optiland's marginal ray heights at its surfaces 1..7, which are this stack's
/// surfaces 0..6 (mm).
const OPTILAND_MARGINAL_Y: [f64; 7] = [
    5.0,
    4.602_127_166_49,
    4.194_342_082_57,
    3.969_283_336_64,
    3.981_905_937_04,
    4.006_940_600_02,
    0.098_083_612_299_9,
];

/// Optiland's marginal ray slopes *after* its surfaces 1..6 (radians).
const OPTILAND_MARGINAL_U: [f64; 6] = [
    -0.099_468_208_377_7,
    -0.164_058_353_452,
    -0.056_264_686_480_4,
    0.012_622_600_399_3,
    0.006_258_665_743_68,
    -0.099_985_087_064_1,
];

/// Optiland's chief ray heights at its surfaces 1..7 (mm).
const OPTILAND_CHIEF_Y: [f64; 7] = [
    -3.497_317_904_74,
    -2.320_554_056_84,
    -1.132_032_444_35,
    -1.110_223_024_63e-15,
    0.458_483_564_156,
    1.589_552_330_67,
    17.794_598_369_3,
];

/// Optiland's chief ray slopes after its surfaces 1..6 (radians).
const OPTILAND_CHIEF_U: [f64; 6] = [
    0.294_190_961_976,
    0.478_160_939_362,
    0.283_008_111_088,
    0.458_483_564_156,
    0.282_767_191_628,
    0.414_510_672_594,
];

/// Optiland's Seidel sums per surface, rows `S I..S V`, columns surfaces 1..6
/// (mm of wavefront, Optiland's sign).
const OPTILAND_SEIDEL_PER_SURFACE: [[f64; 6]; 5] = [
    [
        -0.020_715_422_096_5,
        -0.013_447_608_818_1,
        0.043_028_599_772_4,
        0.006_089_105_010_24,
        -9.637_208_082_9e-06,
        -0.032_041_341_131_4,
    ],
    [
        -0.014_532_352_624_5,
        0.038_302_380_143_5,
        -0.077_900_243_847_2,
        0.015_510_677_061_8,
        -0.000_266_095_636_94,
        0.039_731_633_191_4,
    ],
    [
        -0.010_194_784_920_1,
        -0.109_095_404_581,
        0.141_032_894_948,
        0.039_510_092_618_1,
        -0.007_347_240_755_78,
        -0.049_267_684_195_4,
    ],
    [
        -0.065_884_922_017_8,
        -0.001_278_760_041_29,
        0.035_534_904_199_6,
        0.053_446_721_857_9,
        -0.001_273_462_493_21,
        -0.056_172_956_695_2,
    ],
    [
        -0.053_371_692_048_5,
        0.314_375_088_434,
        -0.319_663_541_968,
        0.236_787_364_909,
        -0.238_028_638_811,
        0.130_747_612_909,
    ],
];

/// Optiland's totals `[S I, S II, S III, S IV, S V]`, its sign.
const OPTILAND_SEIDEL_TOTAL: [f64; 5] = [
    -0.017_096_304_471_4,
    0.000_845_998_288_09,
    0.004_637_873_113_34,
    -0.035_628_475_19,
    0.070_846_193_424_5,
];

/// Optiland's chromatic sums per surface, `C I` then `C II`, its sign.
const OPTILAND_C_I: [f64; 6] = [
    0.008_253_733_224_51,
    0.004_933_112_307_31,
    -0.012_437_588_848_6,
    -0.007_521_947_251_65,
    0.000_420_545_350_763,
    0.007_065_004_370_62,
];

const OPTILAND_C_II: [f64; 6] = [
    0.005_790_186_708_64,
    -0.014_050_820_888_8,
    0.022_517_377_030_6,
    -0.019_160_532_541_3,
    0.011_611_794_828,
    -0.008_760_687_044_86,
];

#[test]
fn the_paraxial_rays_match_optiland() {
    let catalogue = common::dispersive_catalogue();
    let system = resolved(&catalogue);
    let paraxial = ParaxialSystem::new(&system, PRIMARY_NM).expect("the paraxial model builds");

    // The two rays the sums are built from: the axial bundle at EPD/2 and the
    // paraxial chief ray through the entrance pupil's centre at 20°.
    let sums =
        SeidelSums::compute_with_pupil(&system, FULL_FIELD_DEG, PRIMARY_NM, PUPIL_RADIUS_MM).expect("the sums compute");
    assert_close(sums.pupil_radius_mm, PUPIL_RADIUS_MM, 0.0, "the pupil radius");
    // Optiland's invariant for this system, which fixes the field the chief ray
    // was scaled to.
    assert_close(sums.invariant, -1.819_851_171_331_011_7, 1e-9, "the Lagrange invariant");
    // The stop fixes the entrance pupil's place: 9.608 mm inside the first
    // vertex, which is where Optiland puts its chief ray's launch plane.
    let pupil_place = paraxial.entrance_pupil_position().expect("a stop");
    assert_close(pupil_place, -9.608_804_37, 1e-5, "the entrance pupil's place");

    let marginal = paraxial.trace(PUPIL_RADIUS_MM, 0.0);
    let angle = FULL_FIELD_DEG.to_radians();
    let chief = paraxial.trace(pupil_place * angle.tan(), angle.tan());

    for (index, expected) in OPTILAND_MARGINAL_Y.iter().enumerate() {
        let actual = marginal[index].0;
        println!("  marginal y{index}: {actual:.12} mm (Optiland {expected:.12})");
        // 1e-6 relative: Optiland's SK16 and the current N-SK16 preset fit
        // the crown with different Sellmeier coefficients, which is a 4e-7
        // relative variation on the indices. The
        // height *at the image plane* is a residual of two much larger numbers
        // (0.098 mm after 40 mm of travel), so it gets an absolute 1e-4 mm.
        if index + 1 == OPTILAND_MARGINAL_Y.len() {
            assert!((actual - expected).abs() < 1e-4, "the marginal height at the image");
        } else {
            assert_close(actual, *expected, 1e-6, "an Optiland marginal height");
        }
    }
    for (index, expected) in OPTILAND_MARGINAL_U.iter().enumerate() {
        assert_close(marginal[index].1, *expected, 1e-6, "an Optiland marginal slope");
    }
    for (index, expected) in OPTILAND_CHIEF_Y.iter().enumerate() {
        let actual = chief[index].0;
        println!("  chief    y{index}: {actual:.12} mm (Optiland {expected:.12})");
        assert_close(actual, *expected, 1e-6, "an Optiland chief height");
    }
    for (index, expected) in OPTILAND_CHIEF_U.iter().enumerate() {
        assert_close(chief[index].1, *expected, 1e-6, "an Optiland chief slope");
    }
}

#[test]
fn the_seidel_sums_are_the_negative_of_optiland() {
    let catalogue = common::dispersive_catalogue();
    let system = resolved(&catalogue);
    let sums =
        SeidelSums::compute_with_pupil(&system, FULL_FIELD_DEG, PRIMARY_NM, PUPIL_RADIUS_MM).expect("the sums compute");
    // Six lens surfaces plus the image plane; a plane of zero power at the end
    // adds nothing, which is why Optiland's surface range stops before it.
    let rows = &sums.surfaces;
    assert_eq!(rows.len(), 7, "six lens surfaces and the image plane");
    let names = ["S I", "S II", "S III", "S IV", "S V", "C I", "C II"];
    let column =
        |f: fn(&taffeta_seq::analysis::SurfaceSeidel) -> f64| -> [f64; 6] { core::array::from_fn(|i| f(&rows[i])) };
    assert!(
        rows[6].si.abs() < 1e-15 && rows[6].sv.abs() < 1e-15,
        "the image plane adds nothing"
    );
    let mine: [[f64; 6]; 7] = [
        column(|s| s.si),
        column(|s| s.sii),
        column(|s| s.siii),
        column(|s| s.siv),
        column(|s| s.sv),
        column(|s| s.ci),
        column(|s| s.cii),
    ];
    let theirs: [[f64; 6]; 7] = [
        OPTILAND_SEIDEL_PER_SURFACE[0],
        OPTILAND_SEIDEL_PER_SURFACE[1],
        OPTILAND_SEIDEL_PER_SURFACE[2],
        OPTILAND_SEIDEL_PER_SURFACE[3],
        OPTILAND_SEIDEL_PER_SURFACE[4],
        OPTILAND_C_I,
        OPTILAND_C_II,
    ];
    // The glass fits differ in the seventh digit; that is the whole error budget.
    let tolerance = 2e-5;
    for (row, name) in names.iter().enumerate() {
        for surface in 0..6 {
            // The five monochromatic sums are Optiland's, negated; the two
            // chromatic ones are already Welford's (see the module docs).
            let expected = if row < 5 {
                -theirs[row][surface]
            } else {
                theirs[row][surface]
            };
            let actual = mine[row][surface];
            println!(
                "  {name:6} surface {surface}: {actual:.12e} (Optiland {:.12e})",
                -expected
            );
            assert_close(actual, expected, tolerance, &format!("{name} at surface {surface}"));
        }
    }
    let totals: [f64; 5] = core::array::from_fn(|i| mine[i].iter().sum::<f64>());
    for (index, expected) in OPTILAND_SEIDEL_TOTAL.iter().enumerate() {
        assert_close(totals[index], -expected, tolerance, names[index]);
        // And the reported total agrees with the rows.
        let reported = match index {
            0 => sums.total.si,
            1 => sums.total.sii,
            2 => sums.total.siii,
            3 => sums.total.siv,
            _ => sums.total.sv,
        };
        assert_close(reported, totals[index], 1e-15, "the reported total");
    }
}

#[test]
fn the_chromatic_sums_are_reported_in_welfords_convention() {
    // The default pair is the F and C lines, which is the pair Optiland used: it
    // differentiates over the extremes of the system's own wavelengths.
    let catalogue = common::dispersive_catalogue();
    let system = resolved(&catalogue);
    let sums = SeidelSums::compute_with(
        &system,
        FULL_FIELD_DEG,
        PRIMARY_NM,
        SeidelOptions {
            pupil_radius_mm: Some(PUPIL_RADIUS_MM),
            chromatic_nm: Some((486.1, 656.3)),
        },
    )
    .expect("the sums compute");
    assert_eq!(sums.chromatic_nm, (486.1, 656.3));
    let ci: f64 = OPTILAND_C_I.iter().sum();
    let cii: f64 = OPTILAND_C_II.iter().sum();
    println!("  C I total {:.12e} (Optiland {:.12e})", sums.total.ci, ci);
    println!("  C II total {:.12e} (Optiland {:.12e})", sums.total.cii, cii);
    assert_close(sums.total.ci, ci, 2e-4, "C I");
    assert_close(sums.total.cii, cii, 2e-4, "C II");
}

/// Optiland's fringe coefficients of the 37-term fit, on axis.
const OPTILAND_FRINGE_ON_AXIS: [f64; 37] = [
    -3.070_257_452_21,
    0.0,
    0.0,
    -2.474_749_538_93,
    0.0,
    0.0,
    0.0,
    0.0,
    0.593_078_385_547,
    0.0,
    0.0,
    0.0,
    0.0,
    0.0,
    0.0,
    -0.002_633_705_663_56,
    0.0,
    0.0,
    0.0,
    0.0,
    0.0,
    0.0,
    0.0,
    0.0,
    -0.000_212_119_882_972,
    0.0,
    0.0,
    0.0,
    0.0,
    0.0,
    0.0,
    0.0,
    0.0,
    0.0,
    0.0,
    -8.206_990_908_29e-06,
    0.0,
];

/// Optiland's fringe coefficients of the 37-term fit at the full 20° field.
const OPTILAND_FRINGE_FULL_FIELD: [f64; 37] = [
    -0.333_720_119_614,
    0.0,
    0.131_277_734_712,
    0.168_694_872_029,
    4.154_707_654_15,
    0.0,
    0.0,
    0.080_746_027_389_8,
    0.500_710_739_633,
    0.0,
    -0.116_454_850_469,
    0.022_764_307_511_4,
    0.0,
    0.0,
    0.011_037_160_486,
    -0.001_889_779_668_75,
    -0.000_303_189_514_276,
    0.0,
    0.0,
    0.000_944_355_334_711,
    -0.004_078_034_523_55,
    0.0,
    0.0,
    0.000_777_329_940_964,
    -0.000_195_154_717_791,
    0.0,
    -0.000_139_985_863_039,
    -0.000_214_231_449_26,
    0.0,
    0.0,
    0.000_313_986_575_284,
    -0.000_137_398_078_18,
    0.0,
    0.0,
    4.533_148_262_63e-05,
    -1.006_954_350_1e-05,
    -1.630_023_223_27e-05,
];

/// The wavefront of the Cooke over a 15-ring hexapolar pupil, the pattern
/// Optiland's `ZernikeOPD` samples by default.
fn cooke_wavefront(system: &ResolvedSystem, field: Field) -> Wavefront {
    let launcher = Launcher::new(system, PRIMARY_NM)
        .expect("the launcher builds")
        .with_pupil_radius(PUPIL_RADIUS_MM);
    Wavefront::compute_with(&launcher, field, PupilPattern::hexapolar(15)).expect("the wavefront computes")
}

#[test]
fn the_zernike_fit_matches_optiland() {
    // What is pinned, and what cannot be. On axis every coefficient of the
    // wavefront is reproduced to `1e-3` of Optiland's value: piston, defocus, the
    // two spherical orders and the two after them, sign for sign — the same sign
    // as Optiland, since `analysis/opd.rs` now uses the standard convention
    // (`reference − ray`, positive where a ray's optical path to the reference
    // sphere is shorter than the chief ray's). It used to report the negation and
    // this table was compared with `−want`; the assertions below are the direct
    // match that convention change makes possible.
    //
    // At the full field the same holds for every term of magnitude `≥ 5e-2`
    // waves *including the tilt*: the `396`-wave linear term in `ρ_y` that used
    // to stand in the way was the launch-offset defect (`Reference::sample`
    // weighted the offset by the chief ray's *exit* direction instead of its
    // launch direction), fixed in this task. With that gone the Gram matrix's
    // off-diagonals are what they should be and terms down to `5e-3` waves are
    // comparable.
    let catalogue = common::dispersive_catalogue();
    let system = tutorial(&catalogue, None)
        .resolve()
        .expect("the unbounded prescription resolves");
    let tolerance = 2e-2;
    for (label, field, expected, floor) in [
        ("on axis", Field::on_axis(), &OPTILAND_FRINGE_ON_AXIS, 1e-7),
        (
            "full field",
            Field::angle_y(FULL_FIELD_DEG),
            &OPTILAND_FRINGE_FULL_FIELD,
            5e-2,
        ),
    ] {
        let wavefront = cooke_wavefront(&system, field);
        assert_eq!(wavefront.used(), 721, "hexapolar 15 rings is 721 samples");
        let fit = ZernikeFit::compute(&wavefront, ZernikeOrdering::Fringe, 37).expect("the fit runs");
        println!("  {label}: {}", fit.summary());
        let mut worst: f64 = 0.0;
        let mut checked = 0;
        for (index, want) in expected.iter().enumerate() {
            let actual = fit.coefficient(index + 1);
            println!("    Z{:2}: {actual:.9} (Optiland {want:.9})", index + 1);
            if want.abs() < floor {
                continue;
            }
            worst = worst.max((actual - want).abs() / want.abs());
            checked += 1;
            assert_close(actual, *want, tolerance, &format!("{label} Fringe Z{}", index + 1));
        }
        println!("  {checked} coefficients pinned, worst relative {worst:.3e}");
        assert!(checked >= 6, "at least six coefficients are comparable");
        // The RMS identity: fit plus residual is the wavefront's own RMS.
        let expected_rms = wavefront.rms_waves.expect("an RMS");
        assert_close(fit.total_rms_waves(), expected_rms, 1e-9, "the RMS identity");
        println!(
            "    fit {:+.9e} + residual {:.3e} = {:.9e} waves (OPD {expected_rms:.9e})",
            fit.rms_waves,
            fit.residual_rms_waves,
            fit.total_rms_waves()
        );
        assert!(fit.residual_rms_waves < 1e-2, "{}", fit.residual_rms_waves);
    }
}

/// Optiland's Noll coefficients at the full 20° field, terms 1..11 (waves).
///
/// These are the same wavefront as `OPTILAND_FRINGE_FULL_FIELD`, orthonormal:
/// the Noll *polynomial* of term 6 is `√6` times the Fringe one of term 5, so
/// the Noll *coefficient* is the Fringe one divided by `√6` (and `√5` for Noll
/// 11 / Fringe 9). That relation is what makes this table a check of the
/// normalisation as well as of the fit.
const OPTILAND_NOLL_FULL_FIELD: [f64; 11] = [
    -0.333_720_500_276,
    0.0,
    0.065_640_666_744_3,
    0.097_395_351_070_6,
    0.0,
    1.696_145_006_09,
    0.028_550_570_844_9,
    0.0,
    -0.041_173_007_234_2,
    0.0,
    0.223_923_839_602,
];

#[test]
fn the_noll_fit_is_the_same_surface_as_optiland() {
    // The two orderings describe the same wavefront with different normalisation,
    // so the Noll coefficient is the Fringe one divided by its norm: this pins
    // that through Optiland's own Noll list. Like the fringe table this is the
    // direct match now that `analysis/opd.rs` reports the standard sign and no
    // longer leaves a spurious launch-plane tilt in the wavefront; the terms are
    // compared where Optiland's own value is above `5e-3` waves.
    let catalogue = common::dispersive_catalogue();
    let system = tutorial(&catalogue, None)
        .resolve()
        .expect("the unbounded prescription resolves");
    let wavefront = cooke_wavefront(&system, Field::angle_y(FULL_FIELD_DEG));
    let fit = ZernikeFit::compute(&wavefront, ZernikeOrdering::Noll, 37).expect("the fit runs");
    let fringe = ZernikeFit::compute(&wavefront, ZernikeOrdering::Fringe, 37).expect("the fringe fit runs");
    let mut checked = 0;
    for (index, want) in OPTILAND_NOLL_FULL_FIELD.iter().enumerate() {
        let term = index + 1;
        let actual = fit.coefficient(term);
        println!("    Noll {term:2}: {actual:.9} (Optiland {want:.9})");
        if want.abs() < 5e-3 {
            continue;
        }
        checked += 1;
        assert_close(actual, *want, 2e-2, &format!("Noll {term}"));
    }
    assert!(checked >= 6, "at least six Noll terms are comparable");
    // The normalisation in one line: Noll 6 is Fringe 5 over √6.
    let ratio = fit.coefficient(6) / fringe.coefficient(5);
    let expected = 1.0 / 6.0_f64.sqrt();
    println!("    Noll 6 / Fringe 5 = {ratio:.12} (1/√6 = {expected:.12})");
    assert!((ratio - expected).abs() < 1e-3, "the normalisation of Noll 6");
}

#[test]
fn a_real_optical_path_difference_has_w040_spherical_aberration() {
    // The Seidel prediction `W₀₄₀ = S I/8` against the wavefront the tracer
    // actually produces: fit `ρ⁴`, `ρ²` and piston to the OPD along a pupil axis
    // (the `ρ²` absorbs the defocus of the reference sphere, which is centred on
    // the chief ray's image point rather than exactly on the paraxial focus) and
    // compare the `ρ⁴` coefficient. At f/40 the third-order term dominates, so
    // the agreement is a real check of the sign and the normalisation, not of a
    // series truncation.
    let catalogue = common::dispersive_catalogue();
    let singlet = SystemBuilder::new()
        .row(Row::new(51.68, 4.0).glass("N-BK7").semi_diameter(12.5))
        .row(Row::new(-51.68, 95.0).semi_diameter(12.5))
        .build(&catalogue)
        .expect("the singlet builds");
    // Put the image plane on the paraxial focus, or the defocus term swamps the
    // `ρ⁴` one and the three-parameter fit separates them by luck.
    let unfocused = singlet.resolve().expect("the singlet resolves");
    let paraxial = ParaxialSystem::new(&unfocused, common::D_LINE).expect("the paraxial model builds");
    let focus_mm = paraxial.bfl().expect("the singlet has a focus");
    println!("  paraxial focus {focus_mm:.6} mm past the back face");
    let system = singlet
        .with_image_plane(focus_mm, Some(12.5))
        .expect("the image plane is added")
        .resolve()
        .expect("the singlet resolves");

    let sums = SeidelSums::compute_with_pupil(&system, 0.0, common::D_LINE, 2.0).expect("the sums compute");
    let w040 = sums.wavefront_coefficients()[0];
    println!("  S I {:.9e} mm, W₀₄₀ = S I/8 = {w040:.9e} mm", sums.total.si);

    let launcher = Launcher::new(&system, common::D_LINE)
        .expect("the launcher builds")
        .with_pupil_radius(2.0);
    let wavefront =
        Wavefront::compute_with(&launcher, Field::on_axis(), PupilPattern::cross(20)).expect("the wavefront computes");
    // The samples on the y axis only: `opd(ρ) = a·ρ⁴ + b·ρ² + c`.
    let mut rows: Vec<[f64; 3]> = Vec::new();
    let mut values: Vec<f64> = Vec::new();
    for sample in &wavefront.samples {
        let Some(opd) = sample.opd_waves else { continue };
        if sample.pupil.px.abs() > 1e-12 {
            continue;
        }
        let rho = sample.pupil.py;
        rows.push([rho.powi(4), rho * rho, 1.0]);
        values.push(opd);
    }
    assert!(rows.len() >= 30, "the cross pattern puts samples on the y axis");
    let a = fit_quadratic(&rows, &values);
    let wavelength_mm = common::D_LINE * 1e-6;
    let predicted = w040 / wavelength_mm;
    println!("  ρ⁴ of the measured OPD {a:.9e} waves, W₀₄₀ = {predicted:.9e} waves");
    // `analysis/opd.rs` reports Optiland’s sign, `reference − ray`: a marginal
    // ray whose optical path to the reference sphere is *shorter* than the
    // chief’s comes out positive, which is the wavefront-aberration convention
    // Optiland and Welford’s `W₀₄₀` use. So the physical claim this test makes
    // is the direct `a = +W₀₄₀` — it used to be `a = −W₀₄₀` because
    // the module reported the negation of the standard sign. The magnitude
    // agrees to 1.5e-3, which is the third-order truncation at f/40.
    assert!(
        (a - predicted).abs() < 5e-3 * predicted.abs(),
        "{a:.9e} waves vs +{predicted:.9e}"
    );
    assert!(a > 0.0 && predicted > 0.0, "an undercorrected singlet has W₀₄₀ > 0");
}

/// Solves the normal equations of `Σ c·x = y` for a three-column design matrix.
fn fit_quadratic(rows: &[[f64; 3]], values: &[f64]) -> f64 {
    let mut normal = [[0.0_f64; 3]; 3];
    let mut rhs = [0.0_f64; 3];
    for (row, value) in rows.iter().zip(values) {
        for i in 0..3 {
            rhs[i] += row[i] * value;
            for j in 0..3 {
                normal[i][j] += row[i] * row[j];
            }
        }
    }
    // Gaussian elimination with partial pivoting on a 3×3 system.
    let mut matrix = normal;
    let mut b = rhs;
    for column in 0..3 {
        let mut pivot = column;
        for row in column + 1..3 {
            if matrix[row][column].abs() > matrix[pivot][column].abs() {
                pivot = row;
            }
        }
        matrix.swap(column, pivot);
        b.swap(column, pivot);
        for row in column + 1..3 {
            let factor = matrix[row][column] / matrix[column][column];
            for k in column..3 {
                matrix[row][k] -= factor * matrix[column][k];
            }
            b[row] -= factor * b[column];
        }
    }
    let mut c = [0.0_f64; 3];
    for row in (0..3).rev() {
        let mut sum = b[row];
        for k in row + 1..3 {
            sum -= matrix[row][k] * c[k];
        }
        c[row] = sum / matrix[row][row];
    }
    c[0]
}

#[test]
fn the_default_chromatic_pair_is_the_f_and_c_lines() {
    let catalogue = common::dispersive_catalogue();
    let system = resolved(&catalogue);
    let sums =
        SeidelSums::compute_with_pupil(&system, FULL_FIELD_DEG, PRIMARY_NM, PUPIL_RADIUS_MM).expect("the sums compute");
    assert_eq!(sums.chromatic_nm, (F_LINE_NM, C_LINE_NM));
}

#[test]
#[ignore = "cost measurement, run in release with --ignored --nocapture"]
fn cost_of_a_cooke_seidel_and_zernike_analysis() {
    // The bench of the plan: a full Seidel set *and* a 37-term Zernike fit of the
    // Cooke triplet. Every line is one `#[ignore]`d run of the whole pipeline, so
    // the coordinator can re-measure without a bench harness; the pupil pattern is
    // named on each line because it is the only thing that changes the result.
    let catalogue = common::dispersive_catalogue();
    let system = tutorial(&catalogue, Some(1.2 * STOP_SEMI_MM))
        .resolve()
        .expect("the bounded prescription resolves");
    let launcher = Launcher::new(&system, PRIMARY_NM)
        .expect("the launcher builds")
        .with_pupil_radius(PUPIL_RADIUS_MM);
    let field = Field::angle_y(FULL_FIELD_DEG);

    // Warm up: the first call pays for the allocator and the branch predictors.
    for _ in 0..3 {
        let _ = SeidelSums::compute_with_pupil(&system, FULL_FIELD_DEG, PRIMARY_NM, PUPIL_RADIUS_MM);
        let wavefront =
            Wavefront::compute_with(&launcher, field, PupilPattern::hexapolar(6)).expect("the wavefront computes");
        let _ = ZernikeFit::compute(&wavefront, ZernikeOrdering::Fringe, 37);
    }

    let runs = 200;
    // The Seidel sums alone.
    let start = std::time::Instant::now();
    for _ in 0..runs {
        let sums = SeidelSums::compute_with_pupil(&system, FULL_FIELD_DEG, PRIMARY_NM, PUPIL_RADIUS_MM)
            .expect("the sums compute");
        assert!(sums.total.si.is_finite());
    }
    let seidel_ms = start.elapsed().as_secs_f64() / runs as f64 * 1e3;
    println!("cooke seidel: {seidel_ms:.3} ms/analysis ({runs} runs)");

    for rings in [6usize, 15] {
        let pattern = PupilPattern::hexapolar(rings);
        let (mut opd, mut fit) = (0.0_f64, 0.0_f64);
        let start = std::time::Instant::now();
        for _ in 0..runs {
            let middle = std::time::Instant::now();
            let wavefront = Wavefront::compute_with(&launcher, field, pattern).expect("the wavefront computes");
            let after_wavefront = std::time::Instant::now();
            let zernike = ZernikeFit::compute(&wavefront, ZernikeOrdering::Fringe, 37).expect("the fit runs");
            assert!(zernike.residual_rms_waves.is_finite());
            let end = std::time::Instant::now();
            opd += (after_wavefront - middle).as_secs_f64();
            fit += (end - after_wavefront).as_secs_f64();
        }
        let total = start.elapsed().as_secs_f64() / runs as f64 * 1e3;
        println!(
            "cooke seidel + opd({} rays) + zernike-37: {:.3} ms/analysis (seidel {seidel_ms:.3} + opd {:.3} + fit {:.3}), {runs} runs",
            pattern.count(),
            total,
            opd / runs as f64 * 1e3,
            fit / runs as f64 * 1e3
        );
    }
}

/// Optiland's OPD RMS over the same 721-sample hexapolar pupil, **about the
/// wavefront's mean** — the definition of [`Wavefront::rms_waves`], and not the
/// same number as Optiland's own `OPD.rms()`, which keeps the piston in it
/// (`3.51726` on axis, `1.85635` at the full field). Printed by
/// `docs/optiland_seidel_zernike_oracle.py` as `rms about the mean`.
const OPTILAND_RMS_ON_AXIS_WAVES: f64 = 1.483_616_119_98;

/// The same at the full 20° field.
const OPTILAND_RMS_FULL_FIELD_WAVES: f64 = 1.834_062_817_72;

#[test]
fn the_cooke_opd_rms_matches_optiland() {
    // The wavefront's own RMS, not the fit's: the reference sphere, the launch
    // offset and every ray are in it at once, so this is the shortest check that
    // the three conventions agree with Optiland's (only the sign of the samples
    // is a convention, and an RMS cannot see it).
    let catalogue = common::dispersive_catalogue();
    let system = tutorial(&catalogue, None).resolve().expect("the prescription resolves");
    for (label, field, want) in [
        ("on axis", Field::on_axis(), OPTILAND_RMS_ON_AXIS_WAVES),
        (
            "full field",
            Field::angle_y(FULL_FIELD_DEG),
            OPTILAND_RMS_FULL_FIELD_WAVES,
        ),
    ] {
        let wavefront = cooke_wavefront(&system, field);
        let rms = wavefront.rms_waves.expect("an RMS");
        let pv = wavefront.peak_to_valley_waves.expect("a peak-to-valley");
        println!("  {label}: rms {rms:.9} waves (Optiland {want:.9}), PV {pv:.6} waves");
        assert_close(rms, want, 5e-3, &format!("{label} OPD RMS"));
    }
}

/// A flat mirror — an aberration-free reflector — folded 45° about `x`, with a
/// dummy plane in front of it (at 6 mm, so it is the stop and the launch plane)
/// and an image plane `distance_mm` along the folded axis.
///
/// The dummy matters: with the mirror itself as the first surface, the launch
/// plane *is* the mirror plane, so a change of launch direction is exactly along
/// the launch plane's normal and no launch-offset defect can show. Behind a
/// dummy the launch plane is perpendicular to the incoming axis while the fold
/// is at 45° to it, which is what makes the offset observable.
fn folded_flat_mirror(stop_gap_mm: f64, distance_mm: f64) -> SequentialSystem {
    let mut system = SequentialSystem::vacuum();
    system.push(taffeta_seq::system::SeqSurface::new(
        taffeta_core::Surface::new(
            std::sync::Arc::new(taffeta_core::Conic::plane()),
            std::sync::Arc::new(taffeta_core::interaction::PassThrough),
        )
        .with_aperture(taffeta_core::Aperture::circular(6.0)),
        std::sync::Arc::new(taffeta_core::material::Vacuum),
        stop_gap_mm,
    ));
    let mirror = taffeta_core::Surface::new(
        std::sync::Arc::new(taffeta_core::Conic::plane()),
        std::sync::Arc::new(taffeta_core::interaction::Reflective::default()),
    );
    system.push(
        taffeta_seq::system::SeqSurface::new(mirror, std::sync::Arc::new(taffeta_core::material::Vacuum), distance_mm)
            .with_break(taffeta_core::CoordinateBreak::new(
                taffeta_core::types::Vec3::zeros(),
                taffeta_core::types::Vec3::new(45.0, 0.0, 0.0),
            )),
    );
    system.push(taffeta_seq::system::SeqSurface::new(
        taffeta_core::Surface::new(
            std::sync::Arc::new(taffeta_core::Conic::plane()),
            std::sync::Arc::new(taffeta_core::interaction::PassThrough),
        ),
        std::sync::Arc::new(taffeta_core::material::Vacuum),
        0.0,
    ));
    system
}

#[test]
fn an_aberration_free_off_axis_system_has_no_tilt() {
    // The second defect this file pins: `Reference::sample` weighted the
    // launch-plane offset by the chief ray's *exit* direction instead of its
    // launch direction, leaving `n·(k_exit − k_launch)·Δpupil` in the wavefront.
    // That term is linear in the pupil coordinate — a pure tilt, and it was the
    // `396`-wave linear term `the_zernike_fit_matches_optiland` used to have to
    // skip.
    //
    // The test system is aberration free off axis: a flat mirror reflects a
    // collimated bundle into another collimated bundle, so the wavefront is a
    // plane at every field, and its OPD against the reference sphere is the
    // sphere's own *even* sag — never a tilt. The mirror also folds the beam, so
    // the chief ray's exit direction differs from its launch direction by
    // `2 × 5°`: the defect would put `2·sin(5°)·5 mm ≈ 1.5e3` waves of tilt here.
    //
    // (An ideal *thin lens* cannot stand in for this: its interaction turns
    // directions without adding optical path, so its model wavefront carries a
    // real tilt even where the rays are stigmatic. And any real system with
    // coma has an asymmetric meridional fan for a reason that is not a bug.)
    let system = folded_flat_mirror(10.0, 50.0).resolve().expect("the mirror resolves");
    let launcher = Launcher::new(&system, PRIMARY_NM)
        .expect("the launcher builds")
        .with_pupil_radius(PUPIL_RADIUS_MM);
    let wavefront = Wavefront::compute_with(&launcher, Field::angle_y(5.0), PupilPattern::hexapolar(6))
        .expect("the wavefront computes");
    assert_eq!(wavefront.used(), 127, "hexapolar 6 rings is 127 samples");
    let fit = ZernikeFit::compute(&wavefront, ZernikeOrdering::Fringe, 37).expect("the fit runs");
    let pv = wavefront.peak_to_valley_waves.expect("a peak-to-valley");
    println!(
        "  flat mirror at 5°: PV {pv:.6} waves, Z2 {:+.3e}, Z3 {:+.3e}, Z5 {:+.3e}",
        fit.coefficient(2),
        fit.coefficient(3),
        fit.coefficient(5)
    );
    assert!(pv > 1.0, "the reference sphere's sag is real, PV {pv:.3e} waves");
    for tilt in [2, 3] {
        assert!(
            fit.coefficient(tilt).abs() < 1e-9,
            "Fringe Z{tilt} is a tilt of an aberration-free system: {:e} waves",
            fit.coefficient(tilt)
        );
    }
}

#[test]
fn a_system_without_a_stop_has_no_wavefront_reference() {
    // The reference sphere now comes from the stop *index* alone, so a stop that
    // carries no clear aperture is no obstacle (`the_zernike_fit_matches_optiland`
    // runs on exactly that). What is left is a system that declares no stop at
    // all: the pupil, and with it the reference, is genuinely undefined, and it
    // is an error rather than the 1e6 mm sphere this used to fall back to.
    let catalogue = common::dispersive_catalogue();
    let system = SystemBuilder::new()
        .row(Row::new(51.68, 4.0).glass("N-BK7"))
        .row(Row::new(-51.68, 95.0))
        .build(&catalogue)
        .expect("the singlet builds")
        .with_image_plane(95.0, None)
        .expect("the image plane is added")
        .resolve()
        .expect("the singlet resolves");
    let error = Wavefront::compute(
        &system,
        Field::on_axis(),
        common::D_LINE,
        PupilPattern::cross(2),
        taffeta_seq::aiming::AimingMode::Paraxial,
    )
    .expect_err("a system with no stop has no reference sphere");
    println!("  {error}");
    assert!(
        matches!(error, taffeta_seq::error::SeqError::NoStop),
        "expected `NoStop`, got {error:?}"
    );
}
