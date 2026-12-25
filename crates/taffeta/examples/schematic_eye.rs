//! The Navarro schematic eye with a flat and with a spherical retina.
//!
//! ```sh
//! cargo run --release -p taffeta --example schematic_eye
//! ```
//!
//! Three tables:
//!
//! 1. the cardinal points and powers against the published ones;
//! 2. the spot on each retina over the field, for a 3 mm iris;
//! 3. the retinal irradiance under an evenly bright, unpolarized sky, read by a
//!    [`SensorMap`] whose cells are angles from the nodal point.
//!
//! # Where the numbers come from
//!
//! M. Kaschke, K.-H. Donnerhacke, M. S. Rill, *Optical Devices in Ophthalmology and
//! Optometry* (Wiley-VCH, 2014), Table 2.3, the relaxed eye at 589.3 nm, from the
//! publisher's sample chapter
//! <https://application.wiley-vch.de/books/sample/3527410686_c02.pdf>. The model is
//! R. Navarro, J. Santamaría, J. Bescós, J. Opt. Soc. Am. A 2, 1273 (1985); its
//! tables were not available to read.
//!
//! - The table prints 1.3670 for the index of the cornea. That is a misprint for
//!   1.376: with 1.367 the powers of the same table do not come out, with 1.376 all
//!   of them do. `crates/taffeta/tests/schematic_eye.rs` checks both.
//! - The spherical retina of 12 mm belongs to the wide-angle version by I.
//!   Escudero-Sanz and R. Navarro, J. Opt. Soc. Am. A 16, 1881 (1999). Its radius,
//!   and the iris in the plane of the lens vertex, are quoted by T. Liu and
//!   L. N. Thibos (2017), <https://pmc.ncbi.nlm.nih.gov/articles/PMC5404965/>.
//!
//! The clear radii of the surfaces are not part of the model. They only have to
//! pass the light of the iris.

use std::sync::Arc;

use taffeta_core::geometry::{Conic, Geometry};
use taffeta_core::interaction::{Absorbing, Interaction, Refractive};
use taffeta_core::irradiance::MapGrid;
use taffeta_core::material::{Constant, MaterialLibrary};
use taffeta_core::polarization::as_complex;
use taffeta_core::{Aperture, Frame, Material, Ray, Surface, Vec3};
use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::analysis::sampling::PupilPattern;
use taffeta_seq::analysis::spot::SpotDiagram;
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::Field;
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::system::SequentialSystem;
use taffeta_waveguide::{ProjectingSensor, Scene, SceneSurface, SensorCoordinates, SensorMap, TraceConfig, Tracer};

/// The result type of this example.
pub type Fallible<T> = Result<T, Box<dyn std::error::Error>>;

/// The wavelength of the indices, nm.
pub const WAVELENGTH_NM: f64 = 589.3;
/// The index of the cornea that belongs to the published powers.
pub const CORNEA: f64 = 1.376;
/// The indices of the aqueous humour and of the lens.
const AQUEOUS: f64 = 1.3374;
const LENS: f64 = 1.42;
/// The index of the vitreous humour.
pub const VITREOUS: f64 = 1.336;
/// Radius, conic constant, distance to the next vertex and clear radius, mm:
/// front and back of the cornea, front and back of the lens.
const SURFACES: [[f64; 4]; 4] = [
    [7.72, -0.26, 0.55, 6.0],
    [6.50, 0.0, 3.05, 5.0],
    [10.20, -3.1316, 4.00, 4.5],
    [-6.00, -1.0, 16.403_98, 4.5],
];
/// The front vertex of the lens, where the iris is, mm behind the cornea.
const IRIS_Z: f64 = 3.6;
const IRIS_RADIUS: f64 = 1.5;
/// The vertex of the retina, mm behind the cornea.
pub const RETINA_Z: f64 = 24.003_98;
/// The radius of the retina, concave towards the lens.
const RETINA_RADIUS: f64 = -12.0;

/// The retina, flat or spherical.
pub fn retina(curved: bool) -> Fallible<Conic> {
    Ok(if curved {
        Conic::sphere(RETINA_RADIUS)?
    } else {
        Conic::plane()
    })
}

/// The eye as a sequential system, with the given index of the cornea.
pub fn sequential_eye(cornea: f64, curved: bool) -> Fallible<SequentialSystem> {
    let mut builder = SystemBuilder::new();
    for (i, (&[radius, conic, distance, clear], index)) in
        SURFACES.iter().zip([cornea, AQUEOUS, LENS, VITREOUS]).enumerate()
    {
        let row = Row::new(radius, distance).conic(conic).index(index);
        builder = builder.row(if i == 2 {
            // The sequential engine has its stop on the lens itself.
            row.semi_diameter(IRIS_RADIUS).stop()
        } else {
            row.semi_diameter(clear)
        });
    }
    let radius = if curved { RETINA_RADIUS } else { f64::INFINITY };
    Ok(builder
        .row(Row::new(radius, 0.0).index(VITREOUS).image())
        .build(&MaterialLibrary::default())?)
}

/// The published quantities, in the order of [`PUBLISHED`].
pub fn cardinal_points(cornea: f64) -> Fallible<[f64; 9]> {
    let resolved = sequential_eye(cornea, true)?.resolve()?;
    let eye = ParaxialSystem::new(&resolved, WAVELENGTH_NM)?;
    // The focal length is measured in the vitreous humour.
    let behind = eye.efl().ok_or("the eye has no focal length")?;
    let in_front = behind / VITREOUS;
    let focus = SURFACES[..3].iter().map(|s| s[2]).sum::<f64>() + eye.bfl().ok_or("no back focus")?;
    // A ray through the front focus leaves parallel to the axis.
    let slope = |y: f64, u: f64| -> Fallible<f64> { Ok(eye.trace(y, u).last().ok_or("no surfaces")?.1) };
    let front_focus = slope(0.0, 1.0)? / slope(1.0, 0.0)?;
    Ok([
        1000.0 / in_front,
        front_focus,
        focus,
        front_focus + in_front,
        focus - behind,
        front_focus + behind,
        focus - in_front,
        // Given as the distance in front of the cornea.
        -eye.entrance_pupil_position()?,
        RETINA_Z + eye.exit_pupil_position()?,
    ])
}

/// Table 2.3 of Kaschke et al.; places in mm behind the cornea.
pub const PUBLISHED: [(&str, f64); 9] = [
    ("power of the eye, D", 60.416),
    ("object-side focal point F", -14.969),
    ("image-side focal point F'", 24.004),
    ("object-side principal point P", 1.583),
    ("image-side principal point P'", 1.890),
    ("object-side nodal point N", 7.145),
    ("image-side nodal point N'", 7.452),
    ("entrance pupil E", 3.042),
    ("exit pupil E'", 3.682),
];

/// The eye as a scene, and the id of its retina.
pub fn eye_scene(curved: bool) -> Fallible<(Scene, usize)> {
    let medium = |name: &str, index: f64| -> Arc<dyn Material> { Arc::new(Constant::real(name, index)) };
    let media = [
        medium("air", 1.0),
        medium("cornea", CORNEA),
        medium("aqueous humour", AQUEOUS),
        medium("lens", LENS),
        medium("vitreous humour", VITREOUS),
    ];
    let surface = |shape: Conic, what: Arc<dyn Interaction>, z: f64, aperture: Aperture| -> Fallible<Surface> {
        let shape: Arc<dyn Geometry> = Arc::new(shape);
        Ok(Surface::new(shape, what)
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z))?)
            .with_aperture(aperture))
    };
    let mut scene = Scene::new();
    let mut z = 0.0;
    for (i, &[radius, conic, distance, clear]) in SURFACES.iter().enumerate() {
        let shape = Conic::from_radius(radius, conic)?;
        // No reflected branch: this is the image, not its ghosts.
        let refract = Arc::new(Refractive { branching: false });
        scene.push(SceneSurface::new(
            surface(shape, refract, z, Aperture::circular(clear))?,
            Arc::clone(&media[i]),
            Arc::clone(&media[i + 1]),
        ));
        z += distance;
    }
    let iris = Aperture::annular(IRIS_RADIUS, 12.0);
    scene.push(SceneSurface::new(
        surface(Conic::plane(), Arc::new(Absorbing), IRIS_Z, iris)?,
        Arc::clone(&media[2]),
        Arc::clone(&media[2]),
    ));
    let clear = Aperture::circular(if curved { -RETINA_RADIUS } else { 60.0 });
    let retina = scene.push(
        SceneSurface::new(
            surface(retina(curved)?, Arc::new(Absorbing), z, clear)?,
            Arc::clone(&media[4]),
            Arc::clone(&media[4]),
        )
        .detector(),
    );
    Ok((scene, retina))
}

/// Nearly even points in the unit square.
#[allow(clippy::cast_precision_loss)]
fn even(n: usize) -> impl Iterator<Item = (f64, f64)> {
    (0..n).map(move |i| {
        (
            (i as f64 + 0.5) / n as f64,
            (i as f64 * 0.618_033_988_749_894_9).fract(),
        )
    })
}

/// A ray towards the entrance pupil: direction from its angle to the axis and
/// azimuth, and a point of a disc of 2.5 mm across it.
fn ray(tilt: f64, azimuth: f64, disc: (f64, f64)) -> Fallible<(Ray, Vec3, Vec3)> {
    let (sin, cos) = tilt.sin_cos();
    let k = Vec3::new(sin * azimuth.cos(), sin * azimuth.sin(), cos);
    let p = Vec3::new(cos * azimuth.cos(), cos * azimuth.sin(), -sin);
    let s = Vec3::new(-azimuth.sin(), azimuth.cos(), 0.0);
    let (r, turn) = (2.5 * disc.0.sqrt(), std::f64::consts::TAU * disc.1);
    let at = Vec3::new(0.0, 0.0, 3.042) + p * (r * turn.cos()) + s * (r * turn.sin());
    Ok((Ray::new(at - k * 20.0, k, WAVELENGTH_NM, 1.0)?, p, s))
}

/// What a collimated beam makes on a retina.
pub struct Spot {
    /// RMS distance of the hits from their centroid, in space, mm.
    pub rms_mm: f64,
    /// The same in the plane of the retina's vertex, mm.
    pub projected_rms_mm: f64,
    /// The angle of the centroid from the axis, seen from the nodal point, degrees.
    pub seen_deg: f64,
    /// The incidence angle of the central ray on the retina, degrees.
    pub incidence_deg: f64,
}

/// Traces a beam of `n` rays at `field_deg` to the axis.
pub fn spot(curved: bool, field_deg: f64, n: usize) -> Fallible<Spot> {
    let (scene, _) = eye_scene(curved)?;
    let config = TraceConfig::deterministic();
    let tracer = Tracer::new(&scene, &config);
    let mut hits = Vec::new();
    for disc in even(n) {
        let (ray, ..) = ray(field_deg.to_radians(), std::f64::consts::FRAC_PI_2, disc)?;
        hits.extend(
            tracer
                .trace_one(&ray, 1)?
                .detector_hits
                .iter()
                .map(|hit| (hit.point, hit.direction)),
        );
    }
    #[allow(clippy::cast_precision_loss)]
    let count = hits.len() as f64;
    let centroid = hits.iter().map(|hit| hit.0).sum::<Vec3>() / count;
    let along = hits.iter().map(|hit| hit.1).sum::<Vec3>().normalize();
    let rms = (hits.iter().map(|hit| (hit.0 - centroid).norm_squared()).sum::<f64>() / count).sqrt();
    let mean = |square: &dyn Fn(Vec3) -> f64| hits.iter().map(|hit| square(hit.0 - centroid)).sum::<f64>() / count;
    let normal = if curved {
        (centroid - Vec3::new(0.0, 0.0, RETINA_Z + RETINA_RADIUS)).normalize()
    } else {
        Vec3::z()
    };
    let nodal = cardinal_points(CORNEA)?[6];
    Ok(Spot {
        rms_mm: rms,
        projected_rms_mm: mean(&|d| d.xy().norm_squared()).sqrt(),
        seen_deg: centroid.y.abs().atan2(centroid.z - nodal).to_degrees(),
        incidence_deg: along.dot(&normal).min(1.0).acos().to_degrees(),
    })
}

/// The RMS radius the sequential spot diagram gives, in the plane of the vertex.
pub fn sequential_spot(curved: bool, field_deg: f64) -> Fallible<f64> {
    let resolved = sequential_eye(CORNEA, curved)?.resolve()?;
    let launcher = Launcher::new(&resolved, WAVELENGTH_NM)?.with_mode(AimingMode::RealIterative);
    // Points inside the pupil only: rays on its very edge may be lost to round-off.
    let pattern = PupilPattern::Sobol { points: 4096, seed: 1 };
    Ok(SpotDiagram::compute_with(&launcher, Field::angle_y(field_deg), pattern)?.rms_radius_mm)
}

/// The retinal irradiance under an even sky out to 50°, per true area, in rings
/// of 10° seen from the nodal point; the first ring is one.
pub fn sky(curved: bool, rays: usize) -> Fallible<Vec<f64>> {
    let (scene, retina) = eye_scene(curved)?;
    let from_z_mm = cardinal_points(CORNEA)?[6] - RETINA_Z;
    let grid = MapGrid::new((-40.0, 40.0), (-40.0, 40.0), 80, 80)?;
    let mut map = SensorMap::new(retina, grid, ProjectingSensor::new())?
        .with_coordinates(SensorCoordinates::FieldAngle { from_z_mm })?;
    let config = TraceConfig::deterministic();
    let tracer = Tracer::new(&scene, &config);
    let edge = 1.0 - 50.0_f64.to_radians().cos();
    for (i, (share, turn)) in even(rays).enumerate() {
        // Even in solid angle, and even over the disc across each direction: the
        // power of a constant radiance.
        #[allow(clippy::cast_precision_loss)]
        let i = i as f64;
        let disc = ((i * 0.754_877_666_246_693).fract(), (i * 0.569_840_290_998_053).fract());
        let (ray, p, s) = ray((1.0 - edge * share).acos(), std::f64::consts::TAU * turn, disc)?;
        // Two polarizations of equal power are unpolarized light.
        for field in [p, s] {
            let trace = tracer.trace_one_polarized_field(&ray, &as_complex(&field), 1)?;
            map.accumulate(&scene, &trace.trace, WAVELENGTH_NM)?;
        }
    }
    let areas = map.cell_areas_mm2(&scene)?;
    let mut rings = [(0.0, 0.0); 4];
    for (cell, (power, area)) in map.signal_map().iter().zip(&areas).enumerate() {
        let from_centre = grid.cell_center(cell % grid.nx, cell / grid.nx).norm();
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        if let Some(ring) = rings.get_mut((from_centre / 10.0) as usize) {
            ring.0 += power;
            ring.1 += area;
        }
    }
    let first = rings[0].0 / rings[0].1;
    Ok(rings.iter().map(|(power, area)| power / area / first).collect())
}

#[allow(dead_code)]
fn main() -> Fallible<()> {
    println!("The Navarro eye at {WAVELENGTH_NM} nm          computed  published");
    for ((name, published), computed) in PUBLISHED.iter().zip(cardinal_points(CORNEA)?) {
        println!("  {name:<32} {computed:>9.3}  {published:>9.3}");
    }

    println!("\nRMS spot radius for a 3 mm iris, µm: in space, and as the sequential diagram has it");
    println!("  field   flat retina            curved retina          seen from N'  incidence flat/curved");
    for field in [0.0, 10.0, 20.0, 30.0, 40.0] {
        let (flat, curved) = (spot(false, field, 4000)?, spot(true, field, 4000)?);
        println!(
            "  {field:>4}°  {:>8.1} {:>8.1}      {:>8.1} {:>8.1}      {:>6.1}°       {:>5.1}° / {:.1}°",
            1e3 * flat.rms_mm,
            1e3 * sequential_spot(false, field)?,
            1e3 * curved.rms_mm,
            1e3 * sequential_spot(true, field)?,
            curved.seen_deg,
            flat.incidence_deg,
            curved.incidence_deg,
        );
    }

    println!("\nRetinal irradiance under an even sky, per true area, centre = 1");
    println!("  seen from N'      0–10°   10–20°   20–30°   30–40°");
    for (name, curved) in [("flat", false), ("curved", true)] {
        print!("  {name:<14}");
        for value in sky(curved, 60_000)? {
            print!("  {value:>6.3} ");
        }
        println!();
    }
    Ok(())
}
