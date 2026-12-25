//! Projection lenses and anamorphic lenses.

use std::collections::BTreeMap;
use std::sync::Arc;

use rayon::prelude::*;
use taffeta_core::material::lines;
use taffeta_seq::{Field, SequentialSystem};

use super::camera::Format;
use super::design::{Design, ObjectAt, Reason, Requirements, Selection, adapt_scaled, join, select};
use super::library::{DesignLibrary, Glass, PatentAge};
use super::makers::{PREFERRED_MAKERS, use_preferred};
use super::objective::{Group, distinct, pairs, solve, thin_bends};
use super::performance::{Probe, evaluate};
use super::solve::{Stack, minimise};
use crate::error::{Error, Result};

/// A projection lens to design.
///
/// The lens is traced from the screen to the panel, the way its makers print it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ProjectionSpec {
    /// Panel or film frame.
    pub panel: Format,
    /// Distance to the screen over the width of the picture.
    pub throw_ratio: f64,
    /// Width of the picture in mm.
    pub screen_width_mm: f64,
    /// F-number.
    pub f_number: f64,
    /// How far the picture is moved up, as a fraction of its height: 0.5 puts its lower edge level
    /// with the lens.
    pub shift: f64,
    /// Length of the light's path through the glass of a colour or TIR prism, in mm; 0 for none.
    pub prism_mm: f64,
    /// Largest angle of the chief ray at the panel, in degrees; `None` for no limit.
    pub max_chief_angle_deg: Option<f64>,
    /// Whether lenses with patents that may still be in force are allowed.
    pub recent_patents: bool,
    /// Most designs to return.
    pub count: usize,
}

impl ProjectionSpec {
    /// The requirements this lens has to meet, for a call of [`select`].
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] for a throw ratio or a picture that is not positive.
    pub fn requirements(&self) -> Result<Requirements> {
        let positive = |value: f64| value.is_finite() && value > 0.0;
        if !(positive(self.throw_ratio) && positive(self.screen_width_mm) && self.shift >= 0.0 && self.prism_mm >= 0.0)
        {
            return Err(Error::InvalidParameter(format!(
                "a projection lens needs a positive throw ratio and picture and no negative shift or prism, got \
                 {}, {} mm, {}, {} mm",
                self.throw_ratio, self.screen_width_mm, self.shift, self.prism_mm
            )));
        }
        let [width, height] = self.panel.size_mm();
        let magnification = width / self.screen_width_mm;
        // The screen is f·(1 + 1/m) in front of the lens.
        let focal = self.throw_ratio * self.screen_width_mm * magnification / (1.0 + magnification);
        let corner = (0.5 * width).hypot((0.5 + self.shift) * height);
        let mut wanted = Requirements::new(focal, self.f_number, (corner / focal).atan().to_degrees());
        wanted.object = ObjectAt::Magnification(magnification);
        wanted.categories.push("projection".to_string());
        wanted.max_distortion_percent = Some(2.0);
        wanted.max_chief_angle_deg = self.max_chief_angle_deg;
        wanted.recent_patents = self.recent_patents;
        wanted.count = self.count;
        // Glass shortens the way to the image; an index of 1.52 is typical of prisms.
        wanted.min_back_focus_mm = (self.prism_mm > 0.0).then_some(self.prism_mm / 1.52 + 1.0);
        Ok(wanted)
    }
}

/// Designs projection lenses, smallest blur on the panel first.
///
/// # Errors
/// The errors of [`ProjectionSpec::requirements`] and [`select`].
pub fn projection_lenses(library: &DesignLibrary, spec: &ProjectionSpec) -> Result<Selection> {
    let mut found = select(library, &spec.requirements()?)?;
    if spec.prism_mm > 0.0 {
        for design in &mut found.designs {
            design
                .notes
                .push("there is room for the prism, but its own aberrations are not in the trace".to_string());
        }
    }
    Ok(found)
}

/// An anamorphic lens to design: it takes in a wider field across than its height suggests.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AnamorphicSpec {
    /// Focal length for the height of the picture, in mm.
    pub focal_length_mm: f64,
    /// How much narrower the picture is recorded: 2 for classic widescreen, 1.33 for 16:9 sensors.
    pub squeeze: f64,
    /// F-number of the height.
    pub f_number: f64,
    /// Sensor or film frame.
    pub format: Format,
    /// Whether lenses with patents that may still be in force are allowed.
    pub recent_patents: bool,
    /// Most designs to return, of each kind.
    pub count: usize,
}

impl AnamorphicSpec {
    /// The axis, the ends of the horizontal and the vertical, and the corner.
    fn fields(&self) -> Vec<Field> {
        let [width, height] = self.format.size_mm();
        let across = (0.5 * width * self.squeeze / self.focal_length_mm).atan().to_degrees();
        let up = (0.5 * height / self.focal_length_mm).atan().to_degrees();
        [(0.0, 0.0), (0.7, 0.0), (1.0, 0.0), (0.0, 1.0), (0.7, 0.7), (1.0, 1.0)]
            .map(|(x, y)| Field::angle(x * across, y * up))
            .to_vec()
    }
}

/// Generated anamorphic lenses.
#[derive(Debug, Clone)]
pub struct AnamorphicDesigns {
    /// Scaled anamorphic lenses of the catalogue with the wanted squeeze.
    pub integrated: Vec<Design>,
    /// Camera lenses behind a calculated cylinder attachment.
    pub attached: Vec<Design>,
    /// How many anamorphic lenses of the catalogue failed, by reason.
    pub rejected: BTreeMap<String, usize>,
    /// How many camera lenses were tried behind an attachment.
    pub primes: usize,
}

/// Designs anamorphic lenses in both ways, smallest blur first.
///
/// # Errors
/// [`Error::InvalidParameter`] for a squeeze at or below 1 or impossible numbers.
pub fn anamorphic_lenses(library: &DesignLibrary, spec: &AnamorphicSpec) -> Result<AnamorphicDesigns> {
    if !(spec.squeeze.is_finite() && spec.squeeze > 1.0) {
        return Err(Error::InvalidParameter(format!(
            "an anamorphic lens needs a squeeze above 1, got {}",
            spec.squeeze
        )));
    }
    let half_field = (spec.format.half_diagonal_mm() / spec.focal_length_mm)
        .atan()
        .to_degrees();
    let mut wanted = Requirements::new(spec.focal_length_mm, spec.f_number, half_field);
    wanted.recent_patents = spec.recent_patents;
    wanted.max_distortion_percent = Some(5.0);
    wanted.count = 3;
    let primes = select(library, &wanted)?;
    let fields = spec.fields();

    let results: Vec<std::result::Result<Design, Reason>> = library
        .lenses
        .entries()
        .par_iter()
        .filter(|entry| entry.category == "anamorphic")
        .map(|entry| {
            if !spec.recent_patents && entry.patent_age() == PatentAge::Recent {
                return Err("patent may still be in force");
            }
            let [across, up] = entry.efl_xy_mm.ok_or("no focal lengths")?;
            // Rounded values such as 1.33 stand for 4/3.
            if ((up / across).abs() / spec.squeeze - 1.0).abs() > 0.03 {
                return Err("another squeeze");
            }
            if entry.f_number.is_none_or(|f| f > 1.02 * spec.f_number) {
                return Err("too slow");
            }
            let design = adapt_scaled(library, entry, &wanted, spec.focal_length_mm / up, Some(&fields))?;
            if design.performance.transmitted() < wanted.min_transmitted {
                return Err("too dark in the corner");
            }
            let mut group = vec![design];
            // The distortion limit of the camera lenses is not one for a squeezed picture.
            let limits = Requirements {
                max_distortion_percent: None,
                ..wanted.clone()
            };
            use_preferred(library, &mut group, &[limits]);
            group.pop().ok_or("cannot be traced")
        })
        .collect();
    let (mut integrated, mut rejected) = (Vec::new(), BTreeMap::new());
    for result in results {
        match result {
            Ok(design) => integrated.push(design),
            Err(reason) => *rejected.entry(reason.to_string()).or_default() += 1,
        }
    }
    let mut attached: Vec<Design> = primes
        .designs
        .iter()
        .filter_map(|prime| attach(library, spec, prime, &fields))
        .collect();
    for designs in [&mut integrated, &mut attached] {
        designs.sort_by(|a, b| a.performance.mean_spot_mm().total_cmp(&b.performance.mean_spot_mm()));
        designs.truncate(spec.count);
    }
    Ok(AnamorphicDesigns {
        integrated,
        attached,
        rejected,
        primes: primes.designs.len(),
    })
}

/// A diverging and a converging cylinder group in front of a camera lens, each a cemented achromat.
///
/// Together they take parallel light to parallel light and widen the beam across by the squeeze, so
/// the lens behind them sees the horizontal field narrowed.
fn attach(library: &DesignLibrary, spec: &AnamorphicSpec, prime: &Design, fields: &[Field]) -> Option<Design> {
    let makers = PREFERRED_MAKERS.map(str::to_string);
    let glasses = distinct(library, &makers, false, 1.0);
    let mut choices = pairs(&glasses);
    choices.sort_by(|a, b| strength(a).total_cmp(&strength(b)));
    choices.truncate(8);
    let probe = Probe::new(fields.to_vec()).rings(2);
    let front_radius = 0.5 * prime.diameter_mm;
    let attempts: Vec<(Vec<&Glass>, f64)> = choices
        .iter()
        .flat_map(|pair| [4.0, 6.0, 9.0].map(|length| (pair.clone(), length)))
        .collect();
    let (_, pair, system) = attempts
        .par_iter()
        .filter_map(|(pair, length)| {
            let bends = thin_bends(pair)?;
            let build = |free: &[f64]| -> Option<SequentialSystem> {
                let cylinders = attachment(spec, pair, &bends, length * front_radius, front_radius, free)?;
                // The groups get in each other's way less when they sit close to the lens.
                let gap = 0.1 * front_radius;
                let mut joined = join(&cylinders.system(true).ok()?, &prime.system, gap);
                joined.object = Arc::clone(&prime.system.object);
                Some(joined)
            };
            let cost = |free: &[f64]| {
                build(free)
                    .and_then(|system| evaluate(&system, &probe).ok())
                    .filter(|performance| performance.transmitted() > 0.3)
                    .map_or(f64::INFINITY, |performance| performance.mean_spot_mm())
            };
            let (free, blur) = minimise(&[0.0, 1.5], 0.8, 30, cost);
            blur.is_finite().then_some(())?;
            Some((blur, pair.clone(), build(&free)?))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))?;
    let name = format!(
        "{}x cylinder attachment, {} + {}, on {}",
        spec.squeeze,
        pair[0].label(),
        pair[1].label(),
        prime.name
    );
    let mut design = Design::measure(name, &system, &probe.rings(4)).ok()?;
    design.origin.clone_from(&prime.origin);
    design.notes.clone_from(&prime.notes);
    Some(design)
}

/// How strong the elements of an achromat from these glasses are.
fn strength(pair: &[&Glass]) -> f64 {
    thin_bends(pair).map_or(f64::INFINITY, |bends| bends.iter().map(|bend| bend.abs()).sum())
}

/// The two cylinder groups, the gap set so that parallel light stays parallel.
fn attachment(
    spec: &AnamorphicSpec,
    pair: &[&Glass],
    bends: &[f64],
    converging_mm: f64,
    rear_radius: f64,
    free: &[f64],
) -> Option<Stack> {
    let diverging_mm = -converging_mm / spec.squeeze;
    let length = converging_mm + diverging_mm;
    // The front group is larger by what the field adds over the length.
    let slope = 0.5 * spec.format.size_mm()[0] * spec.squeeze / spec.focal_length_mm;
    let group = |focal_mm: f64, semi_mm: f64| Group {
        focal_mm,
        semi_mm,
        cemented: true,
    };
    let mut front = solve(
        group(diverging_mm, rear_radius + length * slope),
        pair,
        bends,
        &free[..1],
    )?;
    let rear = solve(group(converging_mm, 1.1 * rear_radius), pair, bends, &free[1..])?;
    // The focus of the front group has to fall on the front focus of the rear group.
    let (_, behind) = front.power_and_focus(lines::D);
    let (_, ahead) = rear.reversed().power_and_focus(lines::D);
    let gap = behind + ahead;
    if gap <= 0.02 * rear_radius {
        return None;
    }
    *front.gaps_mm.last_mut()? = gap;
    for index in 0..rear.curvatures.len() {
        front.push(
            rear.curvatures[index],
            rear.gaps_mm[index],
            &rear.media[index],
            rear.semi_mm[index],
        );
    }
    Some(front)
}
