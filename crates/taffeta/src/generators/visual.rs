//! Eyepieces and telescopes.

use std::sync::Arc;

use rayon::prelude::*;
use taffeta_core::material::lines;
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::{SequentialSystem, SurfaceRole};

use super::design::{Design, Requirements, select};
use super::library::DesignLibrary;
use super::makers::use_preferred;
use super::objective::{ObjectiveKind, ObjectiveSpec, objectives};
use super::performance::{Probe, evaluate};
use super::solve::{minimise, newton};
use crate::error::{Error, Result};
use crate::lenses::{MirrorSpec, fold_mirror, mirror_row};

/// An eyepiece to design.
#[derive(Debug, Clone, PartialEq)]
pub struct EyepieceSpec {
    /// Focal length in mm.
    pub focal_length_mm: f64,
    /// Half of the apparent field in degrees.
    pub half_field_deg: f64,
    /// Diameter of the exit pupil in mm.
    pub exit_pupil_mm: f64,
    /// Smallest distance from the last lens to the eye, in mm.
    pub min_eye_relief_mm: Option<f64>,
    /// Whether the image has to lie outside the lenses, where a reticle can sit.
    pub outer_image: bool,
    /// Most lens elements.
    pub max_elements: Option<usize>,
    /// Whether lenses with patents that may still be in force are allowed.
    pub recent_patents: bool,
    /// Most designs to return.
    pub count: usize,
}

impl EyepieceSpec {
    /// An eyepiece without further limits.
    #[must_use]
    pub fn new(focal_length_mm: f64, half_field_deg: f64, exit_pupil_mm: f64) -> Self {
        Self {
            focal_length_mm,
            half_field_deg,
            exit_pupil_mm,
            min_eye_relief_mm: None,
            outer_image: false,
            max_elements: None,
            recent_patents: false,
            count: 5,
        }
    }
}

/// A generated eyepiece, stored with the eye in front: its first surface is the exit pupil.
#[derive(Debug, Clone)]
pub struct Eyepiece {
    /// The design.
    pub design: Design,
    /// Distance from the exit pupil to the nearest lens, in mm.
    pub eye_relief_mm: f64,
}

impl Eyepiece {
    /// The blur the eye sees, as an RMS radius in arcminutes. The eye resolves about one.
    #[must_use]
    pub fn blur_arcmin(&self) -> f64 {
        (self.design.performance.mean_spot_mm() / self.design.efl_mm)
            .atan()
            .to_degrees()
            * 60.0
    }
}

/// Designs eyepieces from the catalogue, smallest blur first; empty when none fits.
///
/// # Errors
/// The errors of [`select`].
pub fn eyepieces(library: &DesignLibrary, spec: &EyepieceSpec) -> Result<Vec<Eyepiece>> {
    let mut wanted = Requirements::new(
        spec.focal_length_mm,
        spec.focal_length_mm / spec.exit_pupil_mm,
        spec.half_field_deg,
    );
    wanted.categories = vec!["eyepiece".to_string()];
    wanted.min_back_focus_mm = spec.outer_image.then_some(0.0);
    wanted.max_elements = spec.max_elements;
    wanted.recent_patents = spec.recent_patents;
    wanted.count = usize::MAX;
    // Glasses are exchanged below, once the few eyepieces to return are known.
    wanted.preferred_glasses = false;
    let mut found: Vec<Eyepiece> = select(library, &wanted)?
        .designs
        .into_iter()
        .filter_map(|design| {
            let first = design.system.surfaces.first()?;
            let eye_relief_mm = (first.role == SurfaceRole::Stop).then_some(first.thickness_mm)?;
            Some(Eyepiece { design, eye_relief_mm })
        })
        .filter(|eyepiece| {
            spec.min_eye_relief_mm
                .is_none_or(|limit| eyepiece.eye_relief_mm >= limit)
        })
        .collect();
    found.truncate(spec.count);
    let limits = [wanted];
    let mut found: Vec<Eyepiece> = found
        .into_par_iter()
        .filter_map(|eyepiece| {
            let mut group = vec![eyepiece.design];
            use_preferred(library, &mut group, &limits);
            group.pop().map(|design| Eyepiece { design, ..eyepiece })
        })
        .collect();
    found.sort_by(|a, b| {
        a.design
            .performance
            .mean_spot_mm()
            .total_cmp(&b.design.performance.mean_spot_mm())
    });
    Ok(found)
}

/// The construction of a telescope.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TelescopeKind {
    /// Refractor with a two-element objective.
    Achromat(ObjectiveKind),
    /// Paraboloid with a flat mirror that turns the light sideways.
    Newtonian,
    /// Paraboloid and hyperboloid: free of spherical aberration.
    Cassegrain,
    /// Two hyperboloids: free of spherical aberration and coma.
    RitcheyChretien,
    /// Two spherical mirrors behind an aspheric plate.
    SchmidtCassegrain,
    /// Two spherical mirrors behind a deep meniscus lens; every surface is a sphere.
    MaksutovCassegrain,
}

/// How a telescope is looked through.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Viewing {
    /// Magnification.
    pub magnification: f64,
    /// Half of the apparent field in degrees.
    pub half_field_deg: f64,
}

/// A telescope to design.
#[derive(Debug, Clone, PartialEq)]
pub struct TelescopeSpec {
    /// Construction.
    pub kind: TelescopeKind,
    /// Diameter of the front opening in mm.
    pub aperture_mm: f64,
    /// F-number of the whole objective.
    pub f_number: f64,
    /// Half of the sharp field in degrees.
    pub half_field_deg: f64,
    /// For looking through: adds matching eyepieces.
    pub viewing: Option<Viewing>,
    /// Glass of the corrector as `(maker, name)`, for the types that have one.
    pub corrector_glass: (String, String),
    /// Makers to take the glass of a refractor from. Empty for Schott and Hoya, and others if those
    /// are not good enough.
    pub vendors: Vec<String>,
}

impl TelescopeSpec {
    /// A telescope for a camera, sharp to 0.25° from the axis.
    #[must_use]
    pub fn new(kind: TelescopeKind, aperture_mm: f64, f_number: f64) -> Self {
        Self {
            kind,
            aperture_mm,
            f_number,
            half_field_deg: 0.25,
            viewing: None,
            corrector_glass: ("SCHOTT".to_string(), "N-BK7".to_string()),
            vendors: Vec::new(),
        }
    }
}

/// A generated telescope.
#[derive(Debug, Clone)]
pub struct TelescopeDesign {
    /// The objective, best first; mirror telescopes have one.
    pub objectives: Vec<Design>,
    /// Eyepieces for the wanted magnification, best first.
    pub eyepieces: Vec<Eyepiece>,
}

/// Designs a telescope.
///
/// The hole in a primary and the shadow of a secondary mirror are not part of the traced lens; the
/// note on the design gives the size of the shadow.
///
/// # Errors
/// [`Error::InvalidParameter`] for sizes that make no telescope, [`Error::UnknownGlass`] for an
/// unknown corrector glass, and the errors of [`objectives`] and [`eyepieces`].
pub fn telescope(library: &DesignLibrary, spec: &TelescopeSpec) -> Result<TelescopeDesign> {
    let positive = |value: f64| value.is_finite() && value > 0.0;
    if !(positive(spec.aperture_mm) && positive(spec.f_number) && positive(spec.half_field_deg)) {
        return Err(Error::InvalidParameter(format!(
            "a telescope needs a positive aperture, f-number and field, got {} mm, f/{}, ±{}°",
            spec.aperture_mm, spec.f_number, spec.half_field_deg
        )));
    }
    let objectives = match spec.kind {
        TelescopeKind::Achromat(kind) => {
            let mut wanted = ObjectiveSpec::new(spec.aperture_mm * spec.f_number, spec.f_number, kind);
            wanted.half_field_deg = spec.half_field_deg;
            wanted.vendors.clone_from(&spec.vendors);
            objectives(library, &wanted)?
        }
        TelescopeKind::Newtonian => vec![newtonian(library, spec)?],
        _ => vec![two_mirrors(library, spec)?],
    };
    let eyepieces = match spec.viewing {
        None => Vec::new(),
        Some(viewing) => {
            if !positive(viewing.magnification) {
                return Err(Error::InvalidParameter(format!(
                    "a telescope needs a positive magnification, got {}",
                    viewing.magnification
                )));
            }
            let wanted = EyepieceSpec::new(
                spec.aperture_mm * spec.f_number / viewing.magnification,
                viewing.half_field_deg,
                spec.aperture_mm / viewing.magnification,
            );
            eyepieces(library, &wanted)?
        }
    };
    Ok(TelescopeDesign { objectives, eyepieces })
}

fn shadow_note(across: f64) -> String {
    format!(
        "the small mirror shades {:.0} % of the diameter; the trace leaves this out",
        100.0 * across
    )
}

fn newtonian(library: &DesignLibrary, spec: &TelescopeSpec) -> Result<Design> {
    let (semi, focal) = (0.5 * spec.aperture_mm, spec.aperture_mm * spec.f_number);
    // The image comes out this far beside the axis: past the tube, with room to focus.
    let beside = semi + (0.25 * spec.aperture_mm).max(40.0);
    let along = focal - beside;
    if along <= 0.0 {
        return Err(Error::InvalidParameter(format!(
            "a Newtonian of {} mm at f/{} has its image inside the tube",
            spec.aperture_mm, spec.f_number
        )));
    }
    // The cone of the axis, widened by the field.
    let small = semi * beside / focal + along * spec.half_field_deg.to_radians().tan();
    let primary = MirrorSpec::new(focal)?.conic_constant(-1.0).semi_diameter_mm(semi);
    let system = SystemBuilder::new()
        .with_stop(0)
        .row(mirror_row(&primary)?.thickness(along))
        // Tilted by 45°, the mirror needs √2 of the beam in one direction.
        .row(fold_mirror(90.0, Some(small * std::f64::consts::SQRT_2))?)
        .build(&library.materials)?;
    let name = format!("Newtonian telescope {} mm f/{}", spec.aperture_mm, spec.f_number);
    let mut design = Design::measure(name, &system, &Probe::visible(spec.half_field_deg).rings(6))?;
    design.notes.push(shadow_note(small / semi));
    Ok(design)
}

/// A telescope whose light goes to a primary, back to a convex secondary, and out behind the primary.
fn two_mirrors(library: &DesignLibrary, spec: &TelescopeSpec) -> Result<Design> {
    let (semi, focal) = (0.5 * spec.aperture_mm, spec.aperture_mm * spec.f_number);
    let kind = spec.kind;
    let lens_corrected = matches!(
        kind,
        TelescopeKind::SchmidtCassegrain | TelescopeKind::MaksutovCassegrain
    );
    // A fast primary makes the tube short; the mirrors with a corrector are usually faster.
    let primary_ratio = if lens_corrected {
        (spec.f_number / 4.0).clamp(2.0, 3.0)
    } else {
        (spec.f_number / 3.0).clamp(2.0, 4.0)
    };
    let primary_focal = primary_ratio * spec.aperture_mm;
    let enlargement = focal / primary_focal;
    if enlargement < 1.5 {
        return Err(Error::InvalidParameter(format!(
            "f/{} is too fast for two mirrors with the image behind the primary; it takes about f/{} or slower",
            spec.f_number,
            1.5 * primary_ratio
        )));
    }
    // Image this far behind the primary, and the mirror distance that puts it there.
    let behind = 0.6 * spec.aperture_mm;
    let apart = (focal - behind) / (enlargement + 1.0);
    let second_focal = (primary_focal - apart) * enlargement / (enlargement - 1.0);
    let small = semi * (1.0 - apart / primary_focal) + apart * spec.half_field_deg.to_radians().tan();
    let glass = library.glass(&spec.corrector_glass.0, &spec.corrector_glass.1);

    let mirrors = |front: Vec<Row>, conics: [f64; 2], second_focal: f64| -> Result<SequentialSystem> {
        let primary = MirrorSpec::new(primary_focal)?
            .conic_constant(conics[0])
            .semi_diameter_mm(1.05 * semi);
        let second = MirrorSpec::new(-second_focal)?
            .conic_constant(conics[1])
            .semi_diameter_mm(1.1 * small);
        let mut builder = SystemBuilder::new().with_stop(0);
        let corrected = !front.is_empty();
        for row in front {
            builder = builder.row(row);
        }
        let primary = mirror_row(&primary)?;
        let primary = if corrected {
            primary
        } else {
            primary.semi_diameter(semi)
        };
        let mut system = builder
            .row(primary.thickness(apart))
            .row(mirror_row(&second)?)
            .build(&library.materials)?;
        if corrected {
            system.surfaces[0].medium_after = Arc::clone(&glass.as_ref().map_err(|_| unknown_glass(spec))?.material);
        }
        Ok(system)
    };
    // Placeholder index: `mirrors` puts the real glass in.
    let plate = |radius: f64, thickness: f64| Row::new(radius, thickness).index(1.5).semi_diameter(semi);

    // A corrector has a little power, so the secondary is set for the focal length.
    let focused = |make: &dyn Fn(f64) -> Result<SequentialSystem>| -> Result<SequentialSystem> {
        let second = newton(vec![1.0], |x| {
            let system = make(x[0] * second_focal).ok()?;
            let efl = ParaxialSystem::new(&system.resolve().ok()?, lines::D).ok()?.efl()?;
            Some(vec![focal / efl.abs() - 1.0])
        })
        .ok_or_else(|| Error::InvalidParameter("no secondary gives the focal length".to_string()))?;
        make(second[0] * second_focal)
    };

    // What is left free, in units that make it of order one, and how to build a telescope from it.
    let hyperboloid = -((enlargement + 1.0) / (enlargement - 1.0)).powi(2);
    let build = |free: &[f64]| -> Result<SequentialSystem> {
        match kind {
            TelescopeKind::RitcheyChretien => mirrors(Vec::new(), [free[0], free[1]], second_focal),
            TelescopeKind::SchmidtCassegrain => {
                let thickness = 0.03 * spec.aperture_mm;
                let bend = [free[1] / primary_focal, free[0] / primary_focal.powi(3)];
                focused(&|second| {
                    let back = Row::new(0.0, apart)
                        .even_asphere([0.5 * bend[0], bend[1]])
                        .semi_diameter(semi);
                    mirrors(vec![plate(0.0, thickness), back], [0.0; 2], second)
                })
            }
            TelescopeKind::MaksutovCassegrain => {
                let thickness = 0.1 * spec.aperture_mm;
                let front = -free[0].abs() * primary_focal;
                let back = front - free[1] * thickness;
                focused(&|second| {
                    let back = Row::new(back, apart).semi_diameter(semi);
                    mirrors(vec![plate(front, thickness), back], [0.0; 2], second)
                })
            }
            _ => mirrors(Vec::new(), [-1.0, hyperboloid], second_focal),
        }
    };
    let start: Vec<f64> = match kind {
        TelescopeKind::RitcheyChretien => vec![-1.05, hyperboloid - 0.1],
        TelescopeKind::SchmidtCassegrain => vec![0.06, 0.0],
        // Maksutov's condition for a meniscus free of colour: the radii differ by t·(1 − 1/n²).
        TelescopeKind::MaksutovCassegrain => {
            let n = glass.as_ref().map_err(|_| unknown_glass(spec))?.nd;
            vec![0.8, 1.0 - 1.0 / (n * n)]
        }
        _ => Vec::new(),
    };
    let probe = Probe::visible(spec.half_field_deg);
    let system = if start.is_empty() {
        build(&[])?
    } else {
        let cost = |free: &[f64]| {
            build(free)
                .and_then(|system| evaluate(&system, &probe))
                .map_or(f64::INFINITY, |performance| performance.mean_spot_mm())
        };
        let step = if kind == TelescopeKind::SchmidtCassegrain {
            0.02
        } else {
            0.1
        };
        let (free, blur) = minimise(&start, step, 150, cost);
        if !blur.is_finite() {
            return Err(Error::InvalidParameter(format!(
                "no {} of {} mm at f/{} can be traced",
                name_of(kind),
                spec.aperture_mm,
                spec.f_number
            )));
        }
        build(&free)?
    };
    let name = format!(
        "{} telescope {} mm f/{}",
        name_of(kind),
        spec.aperture_mm,
        spec.f_number
    );
    let mut design = Design::measure(name, &system, &probe.rings(6))?;
    design.notes.push(shadow_note(small / semi));
    Ok(design)
}

fn unknown_glass(spec: &TelescopeSpec) -> Error {
    Error::UnknownGlass {
        surface: 0,
        name: format!("{} {}", spec.corrector_glass.0, spec.corrector_glass.1),
        suggestion: None,
    }
}

fn name_of(kind: TelescopeKind) -> &'static str {
    match kind {
        TelescopeKind::Achromat(_) => "refracting",
        TelescopeKind::Newtonian => "Newtonian",
        TelescopeKind::Cassegrain => "Cassegrain",
        TelescopeKind::RitcheyChretien => "Ritchey-Chrétien",
        TelescopeKind::SchmidtCassegrain => "Schmidt-Cassegrain",
        TelescopeKind::MaksutovCassegrain => "Maksutov-Cassegrain",
    }
}
