//! Viewer colour conversions and waveguide integration.

use taffeta_color::{Observer, cmf, uv_prime, wavelength_display_rgb, xyz_to_display_rgb};
use taffeta_view::colour::{
    ColourRequest, Estimator, Source, White, analyse, analyse_configured, spectral_locus,
    wavelength_legend,
};
use taffeta_view::config::{Branching, ControlVariate, Domain, Settings, Solver};
use taffeta_view::presets::Preset;

#[test]
fn integrated_d65_displays_white() -> Result<(), Box<dyn std::error::Error>> {
    let d65 = Source::D65.spectrum()?;
    assert!(
        d65.rgb
            .iter()
            .all(|value| (1.0 - value).abs() <= 1.0 / 255.0)
    );
    Ok(())
}

#[test]
fn configured_hero_polarized_beam_and_control_trace_light() -> Result<(), Box<dyn std::error::Error>>
{
    let request = ColourRequest {
        preset: Preset::Cascade,
        source: Source::D65,
        estimator: Estimator::Nearest,
        white: White::D65,
    };
    let mut hero = Settings {
        rays: 64,
        ..Settings::default()
    };
    hero.hero.wavelengths = 3;
    hero.hero.batches = 3;
    let controlled = Settings {
        solver: Solver::Stochastic,
        rays: 16,
        branching: Branching::Plain,
        polarized: true,
        control_variate: ControlVariate::Unit,
        domain: Domain::Fixed,
        ..Settings::default()
    };
    let beam = Settings {
        solver: Solver::Beam,
        rays: 8,
        polarized: true,
        domain: Domain::Fixed,
        ..Settings::default()
    };
    for settings in [hero, controlled, beam] {
        let report = analyse_configured(request.clone(), Some(&settings), None, |_, _| true)?
            .ok_or("Trace unexpectedly cancelled")?;
        assert!(
            report.map.summary.included_cells > 0,
            "{:?}",
            settings.solver
        );
    }
    Ok(())
}

#[test]
fn monochromatic_gamut_mapping_preserves_y_and_moves_towards_white() {
    let xyz = cmf(Observer::Cie1931_2deg, 520.0).map(|c| c * 0.1);
    let raw_r = 3.240_454_2 * xyz[0] - 1.537_138_5 * xyz[1] - 0.498_531_4 * xyz[2];
    assert!(raw_r < 0.0);
    let [r, g, b] = xyz_to_display_rgb(xyz, 1.0).map(|c| {
        if c < 0.04045 {
            c / 12.92
        } else {
            ((c + 0.055) / 1.055).powf(2.4)
        }
    });
    let mapped = [
        0.412_456_4 * r + 0.357_576_1 * g + 0.180_437_5 * b,
        0.212_672_9 * r + 0.715_152_2 * g + 0.072_175 * b,
        0.019_333_9 * r + 0.119_192 * g + 0.950_304_1 * b,
    ];
    // Navette's display matrix uses the rounded IEC coefficients.
    assert!((mapped[1] - xyz[1]).abs() < 1e-5);
    let (u, v) = uv_prime(xyz);
    let (u1, v1) = uv_prime(mapped);
    let (uw, vw) = uv_prime([0.95047, 1.0, 1.08883]);
    assert!((u1 - uw).hypot(v1 - vw) < (u - uw).hypot(v - vw));
    assert!(((u1 - uw) * (v - vw) - (v1 - vw) * (u - uw)).abs() < 1e-5);
}

#[test]
fn legend_and_locus_follow_the_visible_cmf_range() {
    assert_eq!(
        wavelength_legend().next(),
        Some((380.0, wavelength_display_rgb(380.0)))
    );
    assert_eq!(
        wavelength_legend().last(),
        Some((780.0, wavelength_display_rgb(780.0)))
    );
    let locus = spectral_locus();
    assert_eq!(locus.first(), locus.last());
    assert!(locus.iter().any(|&(u, v)| u < 0.05 && v > 0.55));
}

#[test]
fn cascade_analysis_can_be_cancelled_and_reports_cell_and_summary_uncertainties()
-> Result<(), Box<dyn std::error::Error>> {
    let request = ColourRequest {
        preset: Preset::Cascade,
        source: Source::D65,
        estimator: Estimator::Nearest,
        white: White::D65,
    };
    assert!(analyse(request.clone(), |_, _| false)?.is_none());
    let result = analyse(request, |_, _| true)?.ok_or("Trace unexpectedly cancelled")?;
    assert!(result.map.summary.included_cells > 0);
    assert!(result.map.summary_uncertainty.is_some());
    assert!(result.uv.se.iter().any(Option::is_some));
    assert!(result.de_chroma.se.iter().flatten().any(|&se| se > 0.0));
    assert!(
        result
            .display_rgb(0.0)
            .iter()
            .flatten()
            .any(|&value| value > 0.5)
    );
    Ok(())
}

#[test]
fn planar_presets_deliver_colour_in_both_ray_and_beam_modes()
-> Result<(), Box<dyn std::error::Error>> {
    for (preset, estimator) in [
        (Preset::Cascade, Estimator::M1),
        (Preset::Slab, Estimator::M1),
        (Preset::Slab, Estimator::Kde),
        (Preset::Facets, Estimator::Cic),
        (Preset::Facets, Estimator::M1),
        (Preset::Facets2d, Estimator::M1),
    ] {
        let report = analyse(
            ColourRequest {
                preset,
                source: Source::Led,
                estimator,
                white: White::Source,
            },
            |_, _| true,
        )?
        .ok_or("Trace unexpectedly cancelled")?;
        assert!(
            report.map.summary.included_cells > 0,
            "{preset:?} {estimator:?} has no lit cells"
        );
        assert_eq!(
            report.map.summary_uncertainty.is_none(),
            estimator == Estimator::M1
        );
    }
    Ok(())
}
