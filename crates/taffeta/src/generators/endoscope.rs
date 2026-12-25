//! Endoscopes: a wide objective at the tip, and rod-lens relays that carry its image along the tube.
//!
//! A relay is two equal halves around a stop. In each half a long glass rod takes the place of the
//! air between a field lens and an achromat, Hopkins's arrangement, which lets more light through a
//! thin tube than small lenses in air. The curvatures follow from three conditions: light from a
//! point of the image runs parallel through the stop, the chief rays leave the image parallel to the
//! axis, and the F and C lines focus together.

use std::sync::Arc;

use rayon::prelude::*;
use taffeta_core::interaction::Refractive;
use taffeta_core::material::{Material, Vacuum, lines};
use taffeta_core::{Aperture, Conic, Surface};
use taffeta_seq::{Conjugate, Field, SeqSurface, SequentialSystem};

use super::design::{Design, Requirements, Selection, join, select};
use super::library::{DesignLibrary, Glass};
use super::makers::{PREFERRED_MAKERS, diffraction_mm, preferred_first};
use super::objective::{distinct, pairs};
use super::patents::Patents;
use super::performance::{Mapping, Probe, evaluate};
use super::solve::{Stack, minimise, newton, sag, thickness};
use super::visual::{Eyepiece, EyepieceSpec, eyepieces};
use crate::error::{Error, Result};

/// A rod-lens relay that images one plane onto another at the same size, upside down.
#[derive(Debug, Clone, PartialEq)]
pub struct RelaySpec {
    /// Distance from image to image in mm.
    pub length_mm: f64,
    /// Diameter of the rods in mm.
    pub diameter_mm: f64,
    /// Radius of the image in mm.
    pub image_radius_mm: f64,
    /// F-number of the light in the image.
    pub f_number: f64,
    /// Makers to take glass from. Empty for Schott and Hoya, and others if those are not good enough.
    pub vendors: Vec<String>,
    /// Most designs to return.
    pub count: usize,
}

/// A generated relay.
#[derive(Debug, Clone)]
pub struct Relay {
    /// The design; its object plane lies `object_gap_mm` in front of the first surface.
    pub design: Design,
    /// Distance from the object plane to the first surface, in mm.
    pub object_gap_mm: f64,
}

/// Air between an image plane and the nearest rod, over the rod's radius: dust on the glass must
/// stay out of focus.
const IMAGE_GAP: f64 = 0.6;

/// Designs relays, smallest blur first.
///
/// # Errors
/// [`Error::InvalidParameter`] for impossible sizes, or when no glass pair makes the relay.
pub fn relays(library: &DesignLibrary, spec: &RelaySpec) -> Result<Vec<Relay>> {
    let sizes = [spec.length_mm, spec.diameter_mm, spec.image_radius_mm, spec.f_number];
    if sizes.iter().any(|value| !(value.is_finite() && *value > 0.0)) || spec.image_radius_mm > 0.45 * spec.diameter_mm
    {
        return Err(Error::InvalidParameter(format!(
            "a relay needs positive sizes and an image narrower than 90 % of its rods, got {} mm length, \
             {} mm rods, an image of {} mm radius at f/{}",
            spec.length_mm, spec.diameter_mm, spec.image_radius_mm, spec.f_number
        )));
    }
    preferred_first(
        &spec.vendors,
        diffraction_mm(spec.f_number),
        |relay: &Relay| relay.design.performance.mean_spot_mm(),
        |vendors| search(library, spec, vendors),
    )
}

/// The relays with glasses of `vendors`, or of all makers if there are none.
fn search(library: &DesignLibrary, spec: &RelaySpec, vendors: &[String]) -> Result<Vec<Relay>> {
    let glasses = distinct(library, vendors, false, 1.0);
    let probe = Probe::new(
        [0.0, 0.7, 1.0]
            .map(|h| Field::height(0.0, h * spec.image_radius_mm))
            .to_vec(),
    )
    .rings(3);
    let mut found: Vec<(f64, Vec<&Glass>, SequentialSystem)> = pairs(&glasses)
        .into_par_iter()
        // The rod is the crown, so its colour error is small.
        .filter(|pair| pair[0].vd > pair[1].vd)
        .filter_map(|pair| {
            // Free: half the air around the stop, over the radius of the rods.
            let build = |free: &[f64]| relay_system(spec, &pair, free[0].abs());
            let cost = |free: &[f64]| {
                build(free)
                    .and_then(|system| evaluate(&system, &probe).ok())
                    .filter(|performance| performance.transmitted() > 0.5)
                    .map_or(f64::INFINITY, |performance| performance.mean_spot_mm())
            };
            let (free, blur) = minimise(&[0.5], 1.0, 25, cost);
            blur.is_finite().then_some(())?;
            Some((blur, pair.clone(), build(&free)?))
        })
        .collect();
    if found.is_empty() {
        return Err(Error::InvalidParameter(format!(
            "no glass pair makes a relay of {} mm with {} mm rods at f/{}: shorten it or let less light through",
            spec.length_mm, spec.diameter_mm, spec.f_number
        )));
    }
    found.sort_by(|a, b| a.0.total_cmp(&b.0));
    found.truncate(spec.count);
    found
        .iter()
        .map(|(_, pair, system)| {
            let name = format!(
                "rod-lens relay {:.2} mm, rods {} mm, {} + {}",
                spec.length_mm,
                spec.diameter_mm,
                pair[0].label(),
                pair[1].label()
            );
            let mut design = Design::measure(name, system, &probe)?;
            design.f_number = spec.f_number;
            Ok(Relay {
                design,
                object_gap_mm: IMAGE_GAP * 0.5 * spec.diameter_mm,
            })
        })
        .collect()
}

/// The relay for one glass pair, with `spacing` rod radii of air on each side of the stop.
fn relay_system(spec: &RelaySpec, pair: &[&Glass], spacing: f64) -> Option<SequentialSystem> {
    let radius = 0.5 * spec.diameter_mm;
    // The mount covers the outermost part of the rods.
    let clear = 0.95 * radius;
    let object_gap = IMAGE_GAP * radius;
    let stop_gap = (0.1 + spacing) * radius;
    let flint_mm = 0.6 * radius;
    let rod_mm = 0.5 * spec.length_mm - object_gap - stop_gap - flint_mm;
    if rod_mm < radius {
        return None;
    }
    let air: Arc<dyn Material> = Arc::new(Vacuum);
    let half = |x: &[f64]| {
        let mut stack = Stack::default();
        stack.push(x[0] / rod_mm, rod_mm, &pair[0].material, clear);
        stack.push(x[1] / rod_mm, flint_mm, &pair[1].material, clear);
        stack.push(x[2] / rod_mm, 0.0, &air, clear);
        stack
    };
    // Field lens and achromat each focus over the length of the rod.
    let spread = pair[0].vd - pair[1].vd;
    let field = pair[0].nd / (pair[0].nd - 1.0);
    let cement = -pair[0].nd * pair[0].vd / spread / (pair[0].nd - 1.0);
    let last = cement + pair[0].nd * pair[1].vd / spread / (pair[1].nd - 1.0);
    let solved = newton(vec![field, cement, last], |x| {
        let stack = half(x);
        let [a, _, c, d] = stack.matrix(lines::D);
        let parallel = |line: f64| {
            let [_, _, c, d] = stack.matrix(line);
            c * object_gap + d
        };
        let miss = vec![
            c * object_gap + d,
            a + c * stop_gap,
            parallel(lines::F) - parallel(lines::C),
        ];
        miss.iter().all(|value| value.is_finite()).then_some(miss)
    })?;
    let stack = half(&solved);
    for (curvature, semi) in stack.curvatures.iter().zip(&stack.semi_mm) {
        sag(*curvature, *semi)?;
    }
    // The flint keeps an edge.
    let edge = flint_mm + sag(stack.curvatures[2], clear)? - sag(stack.curvatures[1], clear)?;
    if edge < 0.1 * radius {
        return None;
    }
    let [a, b, _, _] = stack.matrix(lines::D);
    let stop_radius = (a * object_gap + b).abs() / (2.0 * spec.f_number);
    if stop_radius > clear {
        return None;
    }
    let mut system = stack.system(false).ok()?;
    system.surfaces.last_mut()?.thickness_mm = stop_gap;
    let stop = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()))
        .with_aperture(Aperture::circular(stop_radius));
    system.push(SeqSurface::new(stop, air, stop_gap));
    let at = system.len() - 1;
    for surface in stack.reversed().system(false).ok()?.surfaces {
        system.push(surface);
    }
    system.with_stop(at).ok().map(|system| {
        system.with_conjugate(Conjugate::Finite {
            distance_mm: object_gap,
        })
    })
}

/// Where the image of an endoscope goes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum EndoscopeKind {
    /// Onto a sensor at the tip.
    ChipOnTip {
        /// Radius of the image on the sensor, in mm.
        image_radius_mm: f64,
    },
    /// Through rod-lens relays to the outer end.
    Rigid {
        /// Length of the relays together, in mm.
        working_length_mm: f64,
        /// Half of the apparent field for an eyepiece, in degrees; `None` for no eyepiece.
        ocular_half_field_deg: Option<f64>,
    },
}

/// An endoscope to design.
#[derive(Debug, Clone, PartialEq)]
pub struct EndoscopeSpec {
    /// Half field at the tip, in degrees.
    pub half_field_deg: f64,
    /// F-number of the image behind the objective.
    pub f_number: f64,
    /// Largest diameter of the lenses, in mm.
    pub diameter_mm: f64,
    /// Where the image goes.
    pub kind: EndoscopeKind,
    /// Which objectives are taken, by the age of their patents.
    pub patents: Patents,
    /// Makers to take the glass of the relays from. Empty for Schott and Hoya, and others if those are
    /// not good enough.
    pub vendors: Vec<String>,
    /// Most objectives to return.
    pub count: usize,
}

/// A generated endoscope.
#[derive(Debug, Clone)]
pub struct EndoscopeDesign {
    /// Objectives for the tip, best first, and why others dropped out.
    pub objectives: Selection,
    /// The relay, used `relay_count` times.
    pub relay: Option<Relay>,
    /// Number of relays: odd, so that the image ends upright.
    pub relay_count: usize,
    /// The best objective and all relays as one lens.
    pub train: Option<Design>,
    /// Eyepieces, best first.
    pub eyepieces: Vec<Eyepiece>,
}

/// Largest angle of the chief rays that enter a relay, in degrees.
const MOST_CHIEF_DEG: f64 = 6.0;

/// `tip` with a single lens near its image that turns the chief rays parallel to the axis.
fn with_field_lens(library: &DesignLibrary, tip: &Design, spec: &EndoscopeSpec, image_radius: f64) -> Option<Design> {
    let makers = PREFERRED_MAKERS.map(str::to_string);
    // High index keeps the lens flat, low dispersion its colour error small.
    let glass = distinct(library, &makers, false, 1.0)
        .into_iter()
        .filter(|glass| glass.vd > 45.0)
        .max_by(|a, b| a.nd.total_cmp(&b.nd))?;
    let semi = (1.25 * image_radius).min(0.475 * spec.diameter_mm);
    let last = tip.system.semi_diameters_mm();
    let bare = super::performance::without_image(&tip.system);
    let end = bare.surfaces.last()?;
    let end_semi = last.get(bare.len() - 1).copied().flatten().unwrap_or(semi).min(semi);
    let end_sag = end.surface.geometry.sag(0.0, end_semi)?;
    let air: Arc<dyn Material> = Arc::new(Vacuum);
    let build = |free: &[f64]| -> Option<SequentialSystem> {
        let (front, back) = (free[0] / image_radius, free[1] / image_radius);
        // Lens and objective stay apart in the middle and at the edge.
        let room = (end_sag - sag(front, end_semi)?).max(0.0) + 0.05 * image_radius;
        let gap = room + free[2].abs() * image_radius;
        let mut lens = Stack::default();
        lens.push(front, thickness(front, back, semi)?, &glass.material, semi);
        lens.push(back, 0.0, &air, semi);
        sag(back, semi)?;
        Some(join(&bare, &lens.system(false).ok()?, gap))
    };
    let probe = Probe::visible(spec.half_field_deg).mapping(Mapping::Equidistant);
    let height = |performance: &super::performance::Performance| {
        performance
            .fields
            .last()
            .map_or(0.0, |field| field.image_mm[0].hypot(field.image_mm[1]))
    };
    let cost = |free: &[f64]| {
        let Some(performance) = build(free).and_then(|system| evaluate(&system, &probe).ok()) else {
            return f64::INFINITY;
        };
        let bent = (performance.chief_angle_deg() - 0.8 * MOST_CHIEF_DEG).max(0.0) / MOST_CHIEF_DEG;
        let size = (height(&performance) / image_radius - 1.0).abs() - 0.05;
        // The image has to lie outside the glass.
        let inside = (0.05 - performance.focus_mm / image_radius).max(0.0);
        performance.mean_spot_mm() + 0.1 * image_radius * (bent + size.max(0.0) + inside)
    };
    let power = tip.performance.chief_angle_deg().to_radians().tan() / (glass.nd - 1.0);
    let far = (tip.back_focus_mm() / image_radius - 1.0).max(0.1);
    let mut starts: Vec<(f64, [f64; 3])> = [[0.5, -0.5], [0.0, -1.0], [1.0, 0.0]]
        .into_iter()
        .flat_map(|[front, back]| [far, 0.5 * far, 0.1].map(|gap| [front * power, back * power, gap]))
        .map(|start| (cost(&start), start))
        .collect();
    // Only the most promising shapes are worth refining.
    starts.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (free, _) = starts
        .iter()
        .take(2)
        .map(|(_, start)| minimise(start, 0.3, 80, cost))
        .min_by(|a, b| a.1.total_cmp(&b.1))?;
    let name = format!("{}, field lens of {}", tip.name, glass.label());
    let mut design = Design::measure(name, &build(&free)?, &probe).ok()?;
    let fits = design.performance.chief_angle_deg() <= MOST_CHIEF_DEG
        && design.back_focus_mm() > 0.0
        && design.performance.transmitted() > 0.3
        && (height(&design.performance) / image_radius - 1.0).abs() < 0.15;
    fits.then_some(())?;
    design.origin.clone_from(&tip.origin);
    design.notes.clone_from(&tip.notes);
    Some(design)
}

/// Endoscope objectives, then other lenses until there are enough.
///
/// All are sharper than the diffraction at this size, so a miniature camera lens of many elements would
/// win by a blur that nobody can see.
fn tips_for_a_chip(library: &DesignLibrary, mut wanted: Requirements) -> Result<Selection> {
    let others = wanted.categories.split_off(1);
    let mut found = select(library, &wanted)?;
    if found.designs.len() < wanted.count {
        wanted.categories = others;
        wanted.count -= found.designs.len();
        let more = select(library, &wanted)?;
        found.designs.extend(more.designs);
        for (reason, count) in more.rejected {
            *found.rejected.entry(reason).or_default() += count;
        }
        found.nearest = if found.designs.is_empty() { more.nearest } else { None };
    }
    Ok(found)
}

/// Designs an endoscope.
///
/// Objectives are lenses of the catalogue made as small as needed: endoscope objectives and wide
/// camera lenses. For a chip at the tip, endoscope objectives come first and the others fill up the list.
/// When none fits, the relay is designed all the same and
/// [`Selection::nearest`] says what is missing.
///
/// # Errors
/// [`Error::InvalidParameter`] for impossible sizes, and the errors of [`relays`] and [`eyepieces`].
pub fn endoscope(library: &DesignLibrary, spec: &EndoscopeSpec) -> Result<EndoscopeDesign> {
    let image_radius = match spec.kind {
        EndoscopeKind::ChipOnTip { image_radius_mm } => image_radius_mm,
        // Room at the rim of the rods for the light cones of the outermost points.
        EndoscopeKind::Rigid { .. } => 0.3 * spec.diameter_mm,
    };
    let mut wanted = Requirements::new(
        image_radius / spec.half_field_deg.to_radians(),
        spec.f_number,
        spec.half_field_deg,
    );
    wanted.mapping = Mapping::Equidistant;
    wanted.categories = ["endoscope", "camera", "machine-vision"].map(str::to_string).to_vec();
    wanted.max_diameter_mm = Some(spec.diameter_mm);
    wanted.patents = spec.patents;
    wanted.count = spec.count;
    // Straight lines bend in an endoscope, but not as in a lens that was made to keep them straight.
    wanted.max_distortion_percent = Some(20.0);
    let EndoscopeKind::Rigid {
        working_length_mm,
        ocular_half_field_deg,
    } = spec.kind
    else {
        return Ok(EndoscopeDesign {
            objectives: tips_for_a_chip(library, wanted)?,
            relay: None,
            relay_count: 0,
            train: None,
            eyepieces: Vec::new(),
        });
    };
    // The relays take light within a narrow cone only, so the objective has to be telecentric.
    // Few are, so a field lens in front of the image straightens the others.
    wanted.count = 12;
    let mut objectives = select(library, &wanted)?;
    let tips = std::mem::take(&mut objectives.designs);
    let bent = tips.len();
    objectives.designs = tips
        .into_par_iter()
        .filter_map(|tip| {
            if tip.performance.chief_angle_deg() <= MOST_CHIEF_DEG && tip.back_focus_mm() > 0.0 {
                return Some(tip);
            }
            with_field_lens(library, &tip, spec, image_radius)
        })
        .collect();
    if bent > objectives.designs.len() {
        objectives.rejected.insert(
            "no field lens makes it telecentric".to_string(),
            bent - objectives.designs.len(),
        );
    }
    objectives
        .designs
        .sort_by(|a, b| a.performance.mean_spot_mm().total_cmp(&b.performance.mean_spot_mm()));
    objectives.designs.truncate(spec.count);

    // The beam in the stop grows with the length of a relay; it has to fit into the rods.
    let longest = 2.2 * spec.f_number * spec.diameter_mm;
    let mut relay_count = (working_length_mm / longest).ceil().max(1.0) as usize;
    if relay_count.is_multiple_of(2) {
        relay_count += 1;
    }
    let relay = relays(
        library,
        &RelaySpec {
            length_mm: working_length_mm / relay_count as f64,
            diameter_mm: spec.diameter_mm,
            image_radius_mm: image_radius,
            f_number: spec.f_number,
            vendors: spec.vendors.clone(),
            count: 1,
        },
    )?
    .into_iter()
    .next();

    let mut train = None;
    if let (Some(tip), Some(relay)) = (objectives.designs.first(), &relay) {
        let mut system = tip.system.clone();
        let mut behind = tip.back_focus_mm();
        for _ in 0..relay_count {
            system = join(&system, &relay.design.system, behind + relay.object_gap_mm);
            behind = relay.design.back_focus_mm();
        }
        let probe = Probe::visible(spec.half_field_deg).mapping(Mapping::Equidistant);
        let name = format!("{}, {relay_count} relays", tip.name);
        train = Some(Design::measure(name, &system, &probe)?);
    }
    let eyepieces = match ocular_half_field_deg {
        Some(half_field_deg) => {
            let focal = image_radius / half_field_deg.to_radians().tan();
            eyepieces(
                library,
                &EyepieceSpec::new(focal, half_field_deg, focal / spec.f_number),
            )?
        }
        None => Vec::new(),
    };
    Ok(EndoscopeDesign {
        objectives,
        relay,
        relay_count,
        train,
        eyepieces,
    })
}
