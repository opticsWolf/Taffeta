//! The schematic eye of `examples/schematic_eye.rs` against its published data.

#[path = "../examples/schematic_eye.rs"]
mod eye;

use eye::{CORNEA, Fallible, PUBLISHED, WAVELENGTH_NM, cardinal_points, sequential_eye, sequential_spot, sky, spot};
use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::analysis::{PupilPattern, SpotDiagram};
use taffeta_seq::field::Field;

#[test]
fn the_cardinal_points_are_the_published_ones() -> Fallible<()> {
    for ((name, published), computed) in PUBLISHED.iter().zip(cardinal_points(CORNEA)?) {
        assert!((computed - published).abs() < 6e-4, "{name}: {computed} vs {published}");
    }
    // The index printed for the cornea does not belong to the printed powers.
    let misprint = cardinal_points(1.367)?;
    assert!((misprint[0] - PUBLISHED[0].1).abs() > 0.15, "{} D", misprint[0]);
    Ok(())
}

#[test]
fn a_spherical_retina_keeps_the_field_sharp() -> Fallible<()> {
    // On axis the retinas touch. 5.384 µm is an independent meridional trace.
    for curved in [false, true] {
        let axis = spot(curved, 0.0, 4000)?;
        assert!((axis.rms_mm - 5.384e-3).abs() < 2e-5, "{}", axis.rms_mm);
        // The sequential engine has the stop on the lens instead of in front of
        // it, which the same trace puts at 5.455 µm.
        let sequential = sequential_spot(curved, 0.0)?;
        assert!((sequential - 5.455e-3).abs() < 2e-5, "{sequential}");
    }
    let mut last = 0.0;
    for field in [10.0, 20.0, 30.0, 40.0] {
        let (flat, curved) = (spot(false, field, 1500)?, spot(true, field, 1500)?);
        assert!(curved.rms_mm < 0.35 * flat.rms_mm, "at {field}°");
        assert!(curved.incidence_deg < 0.75 * flat.incidence_deg, "at {field}°");
        assert!(curved.rms_mm > last);
        // The sequential diagram is the spot projected on the plane of the vertex.
        let sequential = sequential_spot(true, field)?;
        assert!(
            (sequential / curved.projected_rms_mm - 1.0).abs() < 0.02,
            "at {field}°: {sequential}"
        );
        last = curved.rms_mm;
        // The nodal point sees the image where the eye sees the object.
        assert!((curved.seen_deg - field).abs() < 0.3, "{} at {field}°", curved.seen_deg);
    }
    Ok(())
}

#[test]
fn the_edge_of_the_pupil_is_in_the_spot() -> Fallible<()> {
    let resolved = sequential_eye(CORNEA, true)?.resolve()?;
    let launcher = Launcher::new(&resolved, WAVELENGTH_NM)?.with_mode(AimingMode::RealIterative);
    for field in [0.0, 10.0, 20.0, 30.0, 40.0] {
        let diagram = SpotDiagram::compute_with(&launcher, Field::angle_y(field), PupilPattern::hexapolar(24))?;
        assert!(diagram.points.iter().all(|p| p.blocked.is_none()), "at {field}°");
        if field == 0.0 {
            // The independent meridional trace, over the same rings.
            assert!(
                (diagram.rms_radius_mm - 5.803e-3).abs() < 1e-6,
                "{}",
                diagram.rms_radius_mm
            );
        }
    }
    Ok(())
}

#[test]
fn an_even_sky_lights_a_spherical_retina_almost_evenly() -> Fallible<()> {
    let (flat, curved) = (sky(false, 20_000)?, sky(true, 20_000)?);
    assert!(curved[3] > 0.9 && curved[3] < 1.0, "{curved:?}");
    assert!(flat[3] > 0.4 && flat[3] < 0.6, "{flat:?}");
    Ok(())
}
