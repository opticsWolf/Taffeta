//! The scenes and the ray bundles the `obvhs` experiment is measured on.
//!
//! Not public API: this file is a module of the `obvhs_bench` example, and
//! `tests/obvhs.rs` pulls it in by path so the benchmark and the equivalence
//! test run on the very same scenes rather than on two look-alikes. Each of the
//! two uses a different part of it — the test never builds a cascade, the
//! benchmark never scatters rays — so unused items are expected here.
//!
//! Two fixtures:
//!
//! - [`Slab::new`] — the synthetic case the experiment scales: a glass slab with
//!   two large faces, four absorbing rim walls (one of them a detector) and `n`
//!   small tilted mirror facets spread through its interior on a fixed 3 mm
//!   pitch. The slab grows with `n` rather than thickening, so the facet density
//!   and the facet size stay put and the only thing that changes between cases is
//!   how many surfaces a ray has to be searched against. The walls are the
//!   interesting part for a broad phase: each of them spans the whole slab, which
//!   is exactly the box that ruins a hierarchy.
//! - [`cascade`] — the 40-mirror partial-mirror cascade of the crate's own
//!   fixture, as a reference point at the size the crate actually traces.
//!
//! The slab's faces are mirrors rather than refracting faces, so nothing leaves
//! the slab through a face and a ray cannot be lost to the critical angle: it
//! walks from facet to facet, deflected by each one, until it reaches a wall.
//! Rays are launched *inside* the slab on a wide fan, so what a ray costs is
//! however many hops it takes to reach the rim — which is the broad phase's
//! work, not one forward intersection's.

#![allow(dead_code)]

use std::sync::Arc;

use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, Reflective};
use taffeta_core::material::Constant;
use taffeta_core::{Aperture, Frame, Material, Ray, Surface, Vec3};
use taffeta_waveguide::{CascadeBuilder, Error, MirrorSpec, Rng, Scene, SceneSurface};

/// Distance between neighbouring facets, mm.
///
/// The slab grows with the facet count at this pitch, so a facet always owns the
/// same cell and the cases differ only in how many of them there are.
const PITCH_MM: f64 = 3.0;

/// Half-width of one facet, mm (along its own local x).
const FACET_HALF_WIDTH_MM: f64 = 1.2;

/// Half-height of one facet, mm (along its own local y).
const FACET_HALF_HEIGHT_MM: f64 = 0.9;

/// Largest tilt of a facet off the slab's plane, in degrees.
///
/// Chosen so a facet of this size stays inside the slab's thickness at any tilt
/// and two neighbours cannot cross: `1.2 mm × sin 25° = 0.51 mm`.
const FACET_TILT_DEG: f64 = 25.0;

/// Jitter on a facet's cell position, mm; small enough that a facet stays inside
/// its own cell (`1.2 + 0.2 < 1.5`).
const JITTER_MM: f64 = 0.2;

/// Index of refraction of the slab.
const N_SLAB: f64 = 1.5;

/// A synthetic slab full of mirror facets, with the box it occupies.
#[derive(Debug)]
pub struct Slab {
    /// The scene: two faces, four rim walls, `facets` facets.
    pub scene: Scene,
    /// Half the slab's width (its x extent), mm.
    pub half_width: f64,
    /// Half the slab's height (its y extent), mm.
    pub half_height: f64,
    /// The slab's thickness (its z extent), mm.
    pub thickness: f64,
    /// Number of facets in the slab.
    pub facets: usize,
}

/// Air.
fn air() -> Arc<dyn Material> {
    Arc::new(Constant::real("air", 1.0))
}

/// The slab's glass.
fn glass() -> Arc<dyn Material> {
    Arc::new(Constant::real("slab", N_SLAB))
}

/// A flat mirror between two layers of glass: no coating, so it is ideal and
/// reflects all of the power that reaches it.
fn mirror(origin: Vec3, tilt_x_deg: f64, tilt_y_deg: f64, half_width: f64, half_height: f64) -> Result<Surface, Error> {
    Ok(
        Surface::new(Arc::new(Conic::plane()), Arc::new(Reflective { branching: false }))
            .with_frame(Frame::from_tilts_deg(origin, tilt_x_deg, tilt_y_deg, 0.0)?)
            .with_aperture(Aperture::rectangular(half_width, half_height)),
    )
}

/// One face of the slab: a mirror across the whole footprint, so a ray is turned
/// back into the slab wherever it meets one and no path is lost to the critical
/// angle. It does not branch, so a trace stays one path per ray.
fn face(origin: Vec3, half_width: f64, half_height: f64) -> Result<Surface, Error> {
    Ok(
        Surface::new(Arc::new(Conic::plane()), Arc::new(Reflective { branching: false }))
            .with_frame(Frame::translation(origin)?)
            .with_aperture(Aperture::rectangular(half_width, half_height)),
    )
}

/// An absorbing plane, for a rim wall: no coating and no refraction, so what
/// reaches it leaves the trace.
fn wall(origin: Vec3, across: bool, half_width: f64, half_height: f64) -> Result<Surface, Error> {
    let (tilt_x_deg, tilt_y_deg) = if across { (0.0, 90.0) } else { (90.0, 0.0) };
    Ok(Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::from_tilts_deg(origin, tilt_x_deg, tilt_y_deg, 0.0)?)
        .with_aperture(Aperture::rectangular(half_width, half_height)))
}

impl Slab {
    /// A slab of `facets` tilted mirrors, laid out on a fixed pitch with a fixed
    /// seed, so a run is reproducible.
    ///
    /// The slab is [`Slab::thickness`] thick, `⌈√n⌉` cells wide by however many
    /// rows that leaves tall, and each facet is placed in its own cell with a
    /// little jitter and a random tilt. Its surfaces, in order: the bottom face,
    /// the top face, the four rim walls and then the facets, so the facets carry
    /// the high ids a search has to work for.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `facets` is zero or a frame cannot be built.
    pub fn new(facets: usize, seed: u64) -> Result<Self, Error> {
        if facets == 0 {
            return Err(Error::InvalidParameter("a slab needs at least one facet".into()));
        }
        let thickness = 4.0;
        let columns = columns(facets);
        let rows = facets.div_ceil(columns);
        #[allow(clippy::cast_precision_loss)]
        let half_width = columns as f64 * PITCH_MM / 2.0;
        #[allow(clippy::cast_precision_loss)]
        let half_height = rows as f64 * PITCH_MM / 2.0;

        let mut scene = Scene::new();
        // The two mirrored faces of the slab.
        scene.push(SceneSurface::new(face(Vec3::zeros(), half_width, half_height)?, glass(), glass()).named("bottom"));
        scene.push(
            SceneSurface::new(
                face(Vec3::new(0.0, 0.0, thickness), half_width, half_height)?,
                glass(),
                glass(),
            )
            .named("top"),
        );
        // The rim: four walls that each span the slab. The first three absorb
        // what leaves the slab sideways.
        for (name, origin, across, half_width, half_height) in [
            (
                "rim.front",
                Vec3::new(0.0, -half_height, thickness / 2.0),
                false,
                half_width,
                thickness / 2.0,
            ),
            (
                "rim.back",
                Vec3::new(0.0, half_height, thickness / 2.0),
                false,
                half_width,
                thickness / 2.0,
            ),
            (
                "rim.left",
                Vec3::new(-half_width, 0.0, thickness / 2.0),
                true,
                half_height,
                thickness / 2.0,
            ),
        ] {
            scene.push(
                SceneSurface::new(wall(origin, across, half_width, half_height)?, glass(), glass())
                    .edge()
                    .named(name),
            );
        }
        // The far wall is where the light ends up: a detector, so the ledger says
        // something reached somewhere.
        scene.push(
            SceneSurface::new(
                wall(
                    Vec3::new(half_width, 0.0, thickness / 2.0),
                    true,
                    half_height,
                    thickness / 2.0,
                )?,
                glass(),
                glass(),
            )
            .detector()
            .named("rim.detector"),
        );

        let mut rng = Rng::new(seed);
        for index in 0..facets {
            let column = index % columns;
            let row = index / columns;
            #[allow(clippy::cast_precision_loss)]
            let centre = Vec3::new(
                (column as f64 + 0.5) * PITCH_MM - half_width + jitter(&mut rng),
                (row as f64 + 0.5) * PITCH_MM - half_height + jitter(&mut rng),
                0.5 * thickness + jitter(&mut rng),
            );
            scene.push(
                SceneSurface::new(
                    mirror(
                        centre,
                        signed(&mut rng) * FACET_TILT_DEG,
                        signed(&mut rng) * FACET_TILT_DEG,
                        FACET_HALF_WIDTH_MM,
                        FACET_HALF_HEIGHT_MM,
                    )?,
                    glass(),
                    glass(),
                )
                .named(format!("facet.{index}")),
            );
        }
        Ok(Self {
            scene,
            half_width,
            half_height,
            thickness,
            facets,
        })
    }

    /// A bundle of `count` rays launched inside the slab, within
    /// [`Slab::ARC_DEG`] of +x, so each one walks the slab rather than crossing
    /// it.
    ///
    /// # Errors
    /// [`Error::NumericalSingularity`] if a ray cannot be built.
    pub fn rays(&self, count: usize, seed: u64) -> Result<Vec<Ray>, Error> {
        let mut rng = Rng::new(seed);
        let mut rays = Vec::with_capacity(count);
        for _ in 0..count {
            let along = signed(&mut rng) * Self::ARC_DEG * std::f64::consts::PI / 180.0;
            let across = signed(&mut rng) * Self::ACROSS_DEG * std::f64::consts::PI / 180.0;
            let origin = Vec3::new(
                -self.half_width + 0.05,
                signed(&mut rng) * 0.95 * self.half_height,
                0.5 * self.thickness + signed(&mut rng) * 0.4,
            );
            let direction = Vec3::new(along.cos() * across.cos(), across.sin(), along.sin() * across.cos());
            rays.push(Ray::new(origin, direction, 550.0, 1.0)?);
        }
        Ok(rays)
    }

    /// How far off +x a launched ray may be, in degrees.
    ///
    /// Round trips inside the slab are the point — a ray has to meet many facets
    /// to be worth measuring — and a wider fan turns into a proper random walk
    /// between the mirrored faces instead of a straight run down the slab.
    pub const ARC_DEG: f64 = 55.0;

    /// How far off the slab's mid-plane a launched ray may point, in degrees.
    pub const ACROSS_DEG: f64 = 15.0;
}

/// Columns of the facet grid for `facets` facets: square, so the slab does not
/// become a needle at either end of the range.
fn columns(facets: usize) -> usize {
    let mut columns = 1;
    while columns * columns < facets {
        columns += 1;
    }
    columns
}

/// A number in `[-1, 1)` from the generator.
fn signed(rng: &mut Rng) -> f64 {
    rng.next_f64() * 2.0 - 1.0
}

/// A number in `[-JITTER_MM, JITTER_MM)` from the generator.
fn jitter(rng: &mut Rng) -> f64 {
    signed(rng) * JITTER_MM
}

/// The 40-mirror partial-mirror cascade of `tests/broad_phase.rs`, with the
/// detector plane its reflected beams land on.
///
/// # Errors
/// [`Error::InvalidParameter`] if the cascade cannot be built.
pub fn cascade(mirrors: usize) -> Result<Scene, Error> {
    let splitter = Arc::new(taffeta_core::coating::IdealCoating::splitter(0.25));
    let thickness = 4.0 * f64_from(mirrors) + 10.0;
    let mut builder = CascadeBuilder::new(Arc::new(Constant::real("slab", N_SLAB)), air(), thickness)?
        .size(20.0, 20.0)?
        .coat_faces(Arc::new(taffeta_core::coating::IdealCoating::splitter(0.0)));
    for k in 0..mirrors {
        builder = builder.mirror(MirrorSpec::new(
            Vec3::new(0.0, 0.0, 2.0 + 4.0 * f64_from(k)),
            2.0,
            8.0,
            (0.0, 45.0, 0.0),
            splitter.clone(),
        )?);
    }
    let mut built = builder.build()?;
    built.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::from_tilts_deg(Vec3::new(-50.0, 0.0, 0.0), 0.0, 90.0, 0.0)?)
                .with_aperture(Aperture::rectangular(40.0, 40.0)),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );
    Ok(built.scene)
}

/// A bundle of `count` rays straight up +z through the cascade, the launch of
/// `tests/partial_mirror.rs`.
///
/// # Errors
/// [`Error::NumericalSingularity`] if a ray cannot be built.
pub fn cascade_rays(count: usize, seed: u64) -> Result<Vec<Ray>, Error> {
    let mut rng = Rng::new(seed);
    let mut rays = Vec::with_capacity(count);
    for _ in 0..count {
        let origin = Vec3::new(signed(&mut rng) * 8.0, signed(&mut rng) * 8.0, 0.5);
        rays.push(Ray::new(origin, Vec3::z(), 532.0, 1.0)?);
    }
    Ok(rays)
}

/// `value` as an `f64`, spelled out so the facet arithmetic reads as geometry
/// rather than as a cast.
#[allow(clippy::cast_precision_loss)]
fn f64_from(value: usize) -> f64 {
    value as f64
}
