//! The schematic eye of `examples/schematic_eye.rs` against its published data.

#[path = "../examples/schematic_eye.rs"]
mod eye;

use eye::{CORNEA, Fallible, PUBLISHED, WAVELENGTH_NM, cardinal_points, sequential_eye, sequential_spot, sky, spot};
use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::analysis::{Mtf, PupilFunction, PupilPattern, SpotDiagram, SurfaceSpot};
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

/// The separate meridional trace on the spherical retina, stop on the lens: the
/// slope of the retina in degrees, the height of the chief ray's hit, and the
/// tangential bandwidth in the plane of the vertex and in the tangent plane. Then,
/// at −1, −½, ½ and 1 of the pupil, the distance from the chief ray's hit in µm:
/// projected, in the tangent plane and in space.
type Meridional = (f64, [f64; 4], [[f64; 3]; 4]);
const MERIDIONAL: [Meridional; 2] = [
    (
        20.0,
        [27.447_796, 5.531_282_932, 0.147_771_825, 0.150_889_691],
        [
            [-17.766_205, -20.011_145, 20.011_152],
            [-5.599_145, -6.308_524, 6.308_524],
            [-11.331_099, -12.764_900, 12.764_901],
            [-49.033_839, -55.187_765, 55.187_911],
        ],
    ),
    (
        40.0,
        [54.014_205, 9.709_952_386, 0.127_416_170, 0.139_600_609],
        [
            [-21.335_747, -36.235_593, 36.235_634],
            [-3.536_810, -6.017_157, 6.017_157],
            [-18.788_667, -31.917_648, 31.917_676],
            [-68.146_263, -115.215_227, 115.216_555],
        ],
    ),
];

#[test]
fn values_along_the_retina_are_those_of_a_separate_trace() -> Fallible<()> {
    let near = |got: f64, want: f64, tolerance: f64, what: &str| {
        assert!((got - want).abs() < tolerance, "{what}: {got} against {want}");
    };
    let resolved = sequential_eye(CORNEA, true)?.resolve()?;
    let launcher = Launcher::new(&resolved, WAVELENGTH_NM)?.with_mode(AimingMode::RealIterative);
    for (degrees, [slope, height, flat_bandwidth, bandwidth], points) in MERIDIONAL {
        let field = Field::angle_y(degrees);
        let pattern = PupilPattern::cross(2);
        let projected = SpotDiagram::compute_with(&launcher, field, pattern)?;
        let surface = SurfaceSpot::compute_with(&launcher, field, pattern)?;
        near(surface.plane.slope_deg(), slope, 1e-6, "slope");
        near(surface.plane.point.y, height, 1e-8, "height");
        let chief = projected.chief.ok_or("no chief ray")?;
        for (py, [want_flat, want_tangent, want_space]) in [-1.0, -0.5, 0.5, 1.0].into_iter().zip(points) {
            let at = |diagram: &SpotDiagram| {
                let on = |p: &&taffeta_seq::analysis::SpotPoint| p.pupil.px == 0.0 && (p.pupil.py - py).abs() < 1e-12;
                diagram
                    .points
                    .iter()
                    .find(on)
                    .and_then(|p| p.point)
                    .ok_or("no such ray")
            };
            let (flat, tangent) = (at(&projected)? - chief, at(&surface.diagram)?);
            near(1e3 * flat.y, want_flat, 2e-6, "projected, µm");
            near(1e3 * tangent.y, want_tangent, 2e-6, "tangent plane, µm");
            // Back to space: the retina's sag below its tangent plane.
            let sag = 12.0 - (144.0 - tangent.norm_squared()).sqrt();
            near(1e3 * tangent.norm().hypot(sag), want_space, 2e-6, "space, µm");
        }
        // The spot in space and in the plane hardly differ.
        assert!((surface.rms_radius_mm / surface.diagram.rms_radius_mm - 1.0).abs() < 1e-4);

        let to_cutoff = 1.336 / (WAVELENGTH_NM * 1e-6);
        let (flat, along) = (
            PupilFunction::compute(&launcher, field, 32)?,
            PupilFunction::compute_on_surface(&launcher, field, 32)?,
        );
        near(flat.bandwidth.y, flat_bandwidth, 2e-9, "projected bandwidth");
        near(along.bandwidth.y, bandwidth, 2e-9, "bandwidth");
        let limit = Mtf::diffraction_on_surface(&launcher, field, 32)?;
        near(limit.tangential.cutoff_cpmm, bandwidth * to_cutoff, 1e-5, "cutoff");
        assert_eq!(
            limit.tangential.values,
            Mtf::diffraction_with(&launcher, field, 32)?.tangential.values
        );

        // One target on the retina: `cos` of the slope times the frequency.
        let cos = slope.to_radians().cos();
        let pattern = PupilPattern::rectangular(48, 48);
        let frequencies = [3.0, 6.0, 12.0];
        let on_retina = frequencies.map(|f| f * cos);
        let flat = Mtf::geometric(&launcher, field, &frequencies, 256, pattern)?;
        let along = Mtf::geometric_on_surface(&launcher, field, &on_retina, 256, pattern)?;
        near(along.tangential.cutoff_cpmm, bandwidth * to_cutoff, 1e-5, "cutoff");
        for (a, b) in flat.tangential.values.iter().zip(&along.tangential.values) {
            near(*b, *a, 5e-3, "modulation");
        }
        assert!(flat.tangential.values[2] < 0.9, "{:?}", flat.tangential.values);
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
