// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Spot, MTF and irradiance measured along the image surface.
//!
//! The schematic eye, against a separate ray trace, is in
//! `crates/taffeta/tests/schematic_eye.rs`.

use taffeta_core::Aperture;
use taffeta_core::irradiance::{Binning, MapGrid};
use taffeta_core::material::MaterialLibrary;
use taffeta_core::types::{Vec2, Vec3};
use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::analysis::{
    IrradianceAnalysis, IrradianceSurface, Mtf, MtfSampleDomain, PupilPattern, SampledMtf, Sequence, SpotDiagram,
    SurfaceSpot, TangentPlane, surface_cell_areas_mm2,
};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::{Field, Pupil};
use taffeta_seq::system::ResolvedSystem;

const NM: f64 = 587.5618;

/// A singlet of about 100 mm focal length with its stop in front. `stop` is the
/// stop's aperture, `clear` the clear radius of the lens, `image` the last row.
fn singlet(stop: Aperture, clear: f64, image: Row) -> ResolvedSystem {
    SystemBuilder::new()
        .row(Row::new(f64::INFINITY, 10.0).index(1.0).aperture(stop).stop())
        .row(Row::new(61.0, 4.0).index(1.5168).semi_diameter(clear))
        .row(Row::new(-320.0, 95.0).semi_diameter(clear))
        .row(image.image())
        .build(&MaterialLibrary::new())
        .expect("builds")
        .resolve()
        .expect("resolves")
}

fn close(got: f64, want: f64, tolerance: f64, what: &str) {
    assert!((got / want - 1.0).abs() < tolerance, "{what}: {got} against {want}");
}

#[test]
fn a_flat_image_gives_the_same_values_both_ways() {
    for image in [
        Row::new(f64::INFINITY, 0.0),
        Row::new(f64::INFINITY, 0.0).tilt_deg(Vec3::new(20.0, -7.0, 0.0)),
    ] {
        let system = singlet(Aperture::circular(5.0), 20.0, image);
        let launcher = Launcher::new(&system, NM)
            .expect("launcher")
            .with_mode(AimingMode::RealIterative);
        let field = Field::angle(2.0, 6.0);
        let pattern = PupilPattern::hexapolar(6);
        let flat = SpotDiagram::compute_with(&launcher, field, pattern).expect("traces");
        let along = SurfaceSpot::compute_with(&launcher, field, pattern).expect("traces");
        assert!(along.plane.slope_deg() < 1e-9);
        for got in [along.rms_radius_mm, along.diagram.rms_radius_mm] {
            close(got, flat.rms_radius_mm, 1e-10, "RMS radius");
        }
        close(
            along.geometric_radius_mm,
            flat.geometric_radius_mm,
            1e-10,
            "geometric radius",
        );

        let frequencies = [0.0, 3.0, 11.0];
        let sampling = SampledMtf {
            points: 256,
            scrambles: 4,
            sequence: Sequence::Sobol,
        };
        let domain = MtfSampleDomain::default();
        let pairs = [
            (
                Mtf::geometric(&launcher, field, &frequencies, 64, pattern).expect("mtf"),
                Mtf::geometric_on_surface(&launcher, field, &frequencies, 64, pattern).expect("mtf"),
            ),
            (
                Mtf::geometric_sampled(&launcher, field, &frequencies, &sampling)
                    .expect("mtf")
                    .mtf,
                Mtf::geometric_sampled_on_surface(&launcher, field, &frequencies, &sampling, &domain, None)
                    .expect("mtf")
                    .mtf,
            ),
            (
                Mtf::diffraction_with(&launcher, field, 16).expect("mtf"),
                Mtf::diffraction_on_surface(&launcher, field, 16).expect("mtf"),
            ),
        ];
        for (projected, surface) in &pairs {
            for (a, b) in [
                (&projected.tangential, &surface.tangential),
                (&projected.sagittal, &surface.sagittal),
            ] {
                close(b.cutoff_cpmm, a.cutoff_cpmm, 1e-10, "cutoff");
                for (x, y) in a.values.iter().zip(&b.values) {
                    assert!((x - y).abs() < 1e-8, "{x} against {y}");
                }
            }
        }
    }
}

#[test]
fn the_plane_touches_the_surface_and_turns_the_shortest_way() {
    let system = singlet(Aperture::circular(5.0), 30.0, Row::new(-40.0, 0.0));
    let launcher = Launcher::new(&system, NM)
        .expect("launcher")
        .with_mode(AimingMode::RealIterative);
    let plane = TangentPlane::at_field(&launcher, Field::angle(9.0, 12.0)).expect("a plane");
    // The outward normal of a sphere of 40 mm about (0, 0, −40).
    let normal = (plane.point + Vec3::z() * 40.0) / 40.0;
    assert!((plane.axes.z - normal).norm() < 1e-12);
    close(plane.slope_deg(), normal.z.acos().to_degrees(), 1e-12, "slope");
    // The rotation leaves its own axis alone: x̂' and ŷ' have the components of x̂
    // and ŷ along ẑ × n.
    let axis = Vec3::z().cross(&normal).normalize();
    assert!((plane.axes.x.dot(&axis) - axis.x).abs() < 1e-14);
    assert!((plane.axes.y.dot(&axis) - axis.y).abs() < 1e-14);
    // Points of the plane keep their distances.
    let step = plane.axes.x * 0.3 - plane.axes.y * 0.4;
    assert!((plane.project(&(plane.point + step)).norm() - 0.5).abs() < 1e-14);
}

#[test]
fn a_clipped_or_obscured_pupil_still_has_a_scale() {
    let field = Field::angle_y(10.0);
    let bandwidth = |stop: Aperture, clear: f64| {
        let system = singlet(stop, clear, Row::new(-40.0, 0.0));
        let launcher = Launcher::new(&system, NM)
            .expect("launcher")
            .with_mode(AimingMode::RealIterative);
        // The diffraction pupil needs a chief ray, the geometric MTF does not.
        let pattern = PupilPattern::hexapolar(6);
        let cutoffs = |mtf: Mtf| Vec2::new(mtf.sagittal.cutoff_cpmm, mtf.tangential.cutoff_cpmm);
        // The incidence of the chief ray, if there is one, on the sphere.
        let chief = launcher.trace(field, Pupil::on_axis()).expect("traces");
        let cos = chief.image_record().map_or(f64::NAN, |hit| {
            let normal = (hit.local + Vec3::z() * 40.0) / 40.0;
            hit.direction.dot(&normal)
        });
        (
            cos,
            cutoffs(Mtf::geometric_on_surface(&launcher, field, &[0.0], 16, pattern).expect("mtf")),
            cutoffs(Mtf::geometric(&launcher, field, &[0.0], 16, pattern).expect("mtf")),
        )
    };
    let (_, open, flat) = bandwidth(Aperture::circular(5.0), 30.0);
    // The image slopes against the chief ray, so the two scales differ.
    assert!((open.y / flat.y - 1.0).abs() > 0.02, "{open:?} {flat:?}");
    // The chief ray is blocked: the plane sits between the marginal rays.
    let (_, obscured, _) = bandwidth(Aperture::annular(2.0, 5.0), 30.0);
    close(obscured.y, open.y, 1e-3, "obscured");
    // The lens cuts a marginal ray of `y`: both scales then use the paraxial slope,
    // this one as the chief ray's tilt foreshortens it.
    let (cos, clipped, clipped_flat) = bandwidth(Aperture::circular(5.0), 5.5);
    assert!(cos < 0.97, "{cos}");
    close(clipped.y, cos * clipped_flat.y, 1e-12, "clipped, tangential");
    // The paraxial slope leaves out the greater power for oblique light.
    close(clipped.y, open.y, 0.05, "clipped, against the real rays");
    close(clipped.x, open.x, 1e-12, "sagittal, not clipped");
}

#[test]
fn irradiance_per_true_area_keeps_the_power() {
    let radius = 25.0;
    let system = singlet(Aperture::circular(5.0), 30.0, Row::new(-radius, -60.0).image());
    let launcher = Launcher::new(&system, NM)
        .expect("launcher")
        .with_mode(AimingMode::RealIterative);
    let grid = MapGrid::new((-6.0, 6.0), (4.0, 20.0), 12, 16).expect("a grid");
    let image = IrradianceSurface::Image;
    let map = IrradianceAnalysis::compute_with(
        &launcher,
        Field::angle_y(8.0),
        PupilPattern::hexapolar(20),
        image,
        &grid,
        &Binning::default(),
    )
    .expect("a map");
    let areas = surface_cell_areas_mm2(&system, image, &grid).expect("areas");
    let surface = map.per_true_area(&system).expect("a map");
    let power: f64 = map.map.values.iter().sum::<f64>() * grid.cell_area();
    assert!(power > 0.5, "{power}");
    close(
        surface.iter().zip(&areas).map(|(e, a)| e * a).sum(),
        power,
        1e-13,
        "power",
    );
    for iy in 0..grid.ny {
        for ix in 0..grid.nx {
            let (i, at) = (iy * grid.nx + ix, grid.cell_center(ix, iy));
            // The slope of the sphere at the middle of the cell.
            let cos = (1.0 - at.norm_squared() / (radius * radius)).sqrt();
            assert!((surface[i] - map.map.values[i] * cos).abs() <= 0.01 * map.map.values[i]);
        }
    }

    // A flat surface of the same system is untouched.
    let stop = IrradianceSurface::Index(0);
    let grid = MapGrid::new((-6.0, 6.0), (-6.0, 6.0), 8, 8).expect("a grid");
    let pattern = PupilPattern::hexapolar(6);
    let map = IrradianceAnalysis::compute_with(&launcher, Field::on_axis(), pattern, stop, &grid, &Binning::default())
        .expect("a map");
    assert_eq!(map.per_true_area(&system).expect("a map"), map.map.values);
    let error = surface_cell_areas_mm2(&system, IrradianceSurface::Index(9), &grid).expect_err("no such surface");
    assert!(error.to_string().contains("out of range"), "{error}");
}
