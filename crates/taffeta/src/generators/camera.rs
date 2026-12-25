//! Camera lenses: primes for a sensor and a purpose, and zooms.

use std::collections::BTreeMap;

use rayon::prelude::*;

use super::design::{
    Design, ObjectAt, Reason, Requirements, Selection, adapt_scaled, select, stated_f_number, suits, within_limits,
};
use super::library::DesignLibrary;
use super::makers::use_preferred;
use super::patents::Patents;
use super::performance::Mapping;
use crate::error::{Error, Result};

/// A picture format.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Format {
    /// 36 × 24 mm.
    FullFrame,
    /// 23.5 × 15.6 mm.
    ApsC,
    /// 17.3 × 13 mm.
    MicroFourThirds,
    /// 24.89 × 18.66 mm, the camera aperture of 35 mm cine film.
    Super35,
    /// 43.8 × 32.9 mm.
    MediumFormat,
    /// 56 × 56 mm, 6 × 6 roll film.
    SixBySix,
    /// 13.2 × 8.8 mm, the 1″ type.
    OneInch,
    /// 8.8 × 6.6 mm, the 2/3″ type.
    TwoThirds,
    /// 6.17 × 4.55 mm, the 1/2.3″ type.
    Compact,
    /// Another size, in mm.
    Size {
        /// Width.
        width_mm: f64,
        /// Height.
        height_mm: f64,
    },
}

impl Format {
    /// Width and height in mm.
    #[must_use]
    pub fn size_mm(self) -> [f64; 2] {
        match self {
            Self::FullFrame => [36.0, 24.0],
            Self::ApsC => [23.5, 15.6],
            Self::MicroFourThirds => [17.3, 13.0],
            Self::Super35 => [24.89, 18.66],
            Self::MediumFormat => [43.8, 32.9],
            Self::SixBySix => [56.0, 56.0],
            Self::OneInch => [13.2, 8.8],
            Self::TwoThirds => [8.8, 6.6],
            Self::Compact => [6.17, 4.55],
            Self::Size { width_mm, height_mm } => [width_mm, height_mm],
        }
    }

    /// Half of the diagonal in mm.
    #[must_use]
    pub fn half_diagonal_mm(self) -> f64 {
        let [width, height] = self.size_mm();
        0.5 * width.hypot(height)
    }
}

/// What the lens is for. Each purpose sets the limits that usually go with it; change them on the
/// [`Requirements`] that [`CameraSpec::requirements`] returns.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Purpose {
    /// No limit but 5 % distortion.
    General,
    /// Room for a mirrorless camera's mount: 12 mm behind the last surface.
    Mirrorless,
    /// Room for the mirror of a reflex camera: 38 mm behind the last surface.
    Reflex,
    /// Shorter than its focal length.
    Telephoto,
    /// Equal angles make equal heights; straight lines bend.
    Fisheye,
    /// Close-up work at this image size over object size.
    Macro {
        /// Image size over object size, 1 for life size.
        magnification: f64,
    },
    /// Not longer than the picture diagonal, as in a phone.
    Phone,
    /// Chief rays within 7° of the axis at the sensor, and 1 % distortion.
    MachineVision,
    /// 70 % of the light in the corner, and 2 % distortion.
    Cine,
    /// At most four elements, all spherical.
    Simple,
}

/// A camera lens of fixed focal length.
///
/// The focal length and f-number are the ones printed on a lens. Where a lens needs it to cover the
/// format, the real ones are up to 5 % larger, as makers do it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CameraSpec {
    /// Focal length in mm.
    pub focal_length_mm: f64,
    /// F-number.
    pub f_number: f64,
    /// Picture format.
    pub format: Format,
    /// What it is for.
    pub purpose: Purpose,
    /// Which lenses are taken, by the age of their patents.
    pub patents: Patents,
}

/// How far makers round the focal length and f-number they print on a camera lens.
const MARKING_TOLERANCE: f64 = 0.05;

impl CameraSpec {
    /// The requirements this lens has to meet, for a call of [`select`].
    #[must_use]
    pub fn requirements(&self) -> Requirements {
        let half_diagonal = self.format.half_diagonal_mm();
        let slope = half_diagonal / self.focal_length_mm;
        let field_deg = match self.purpose {
            Purpose::Fisheye => slope.to_degrees(),
            _ => slope.atan().to_degrees(),
        };
        let mut wanted = Requirements::new(self.focal_length_mm, self.f_number, field_deg);
        wanted.marking_tolerance = MARKING_TOLERANCE;
        wanted.patents = self.patents;
        wanted.max_distortion_percent = Some(5.0);
        match self.purpose {
            Purpose::General => {}
            Purpose::Mirrorless => wanted.min_back_focus_mm = Some(12.0),
            Purpose::Reflex => wanted.min_back_focus_mm = Some(38.0),
            Purpose::Telephoto => wanted.max_length_mm = Some(self.focal_length_mm),
            Purpose::Fisheye => {
                wanted.mapping = Mapping::Equidistant;
                wanted.max_distortion_percent = None;
            }
            Purpose::Macro { magnification } => wanted.object = ObjectAt::Magnification(magnification),
            Purpose::Phone => wanted.max_length_mm = Some(2.0 * half_diagonal),
            Purpose::MachineVision => {
                wanted.categories.push("machine-vision".to_string());
                wanted.max_chief_angle_deg = Some(7.0);
                wanted.max_distortion_percent = Some(1.0);
            }
            Purpose::Cine => {
                wanted.min_transmitted = 0.7;
                wanted.max_distortion_percent = Some(2.0);
            }
            Purpose::Simple => {
                wanted.max_elements = Some(4);
                wanted.aspheres = false;
            }
        }
        wanted
    }
}

/// Designs camera lenses of fixed focal length, smallest blur first.
///
/// # Errors
/// The errors of [`select`].
pub fn camera_lenses(library: &DesignLibrary, spec: &CameraSpec) -> Result<Selection> {
    select(library, &spec.requirements())
}

/// A zoom lens.
///
/// The range and f-numbers are the ones printed on a lens. Where a zoom needs it, the real range starts
/// up to 5 % later and ends up to 5 % earlier, and the f-numbers are up to 5 % larger, as makers do it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ZoomSpec {
    /// Shortest focal length in mm.
    pub short_mm: f64,
    /// Longest focal length in mm.
    pub long_mm: f64,
    /// F-number at the shortest and the longest focal length.
    pub f_numbers: [f64; 2],
    /// Picture format.
    pub format: Format,
    /// Which lenses are taken, by the age of their patents.
    pub patents: Patents,
    /// Greatest length from the first surface to the image at any position, in mm.
    pub max_length_mm: Option<f64>,
    /// Whether glasses are exchanged for close ones of Schott and Hoya where the blur allows it.
    pub preferred_glasses: bool,
    /// Most designs to return.
    pub count: usize,
}

/// A generated zoom: one design for each position the patent prints.
///
/// The positions share all lens elements and differ only in the gaps. Between them the gaps have to
/// be interpolated and refocused. Where the clear diameters were calculated, each position has those
/// it needs itself; the finished lens needs the largest of them.
#[derive(Debug, Clone)]
pub struct ZoomDesign {
    /// The positions from short to long.
    pub positions: Vec<Design>,
}

impl ZoomDesign {
    /// The RMS blur radius over all positions and fields, in mm.
    #[must_use]
    pub fn mean_spot_mm(&self) -> f64 {
        let sum: f64 = self
            .positions
            .iter()
            .map(|design| design.performance.mean_spot_mm().powi(2))
            .sum();
        (sum / self.positions.len().max(1) as f64).sqrt()
    }
}

/// The zooms a search found, best first, and what became of the others.
#[derive(Debug, Clone, Default)]
pub struct ZoomSelection {
    /// Zooms that cover the wanted range, smallest blur first; see also [`Patents::Modern`].
    pub designs: Vec<ZoomDesign>,
    /// How many zooms of the catalogue failed, by reason.
    pub rejected: BTreeMap<String, usize>,
}

/// Rank by patent age, family, zoom, and the requirements of each position.
type Found = (u8, Option<String>, ZoomDesign, Vec<Requirements>);

/// Designs zooms that cover the wanted range.
///
/// A zoom qualifies only if every position it needs reaches the aperture and the field.
///
/// # Errors
/// [`Error::InvalidParameter`] for a range or aperture that makes no sense.
pub fn zoom_lenses(library: &DesignLibrary, spec: &ZoomSpec) -> Result<ZoomSelection> {
    let sensible = spec.short_mm > 0.0 && spec.long_mm > spec.short_mm && spec.long_mm.is_finite();
    if !sensible || spec.f_numbers.iter().any(|n| !(n.is_finite() && *n > 0.0)) {
        return Err(Error::InvalidParameter(format!(
            "a zoom needs a range from short to long and positive f-numbers, got {} to {} mm, f/{} to f/{}",
            spec.short_mm, spec.long_mm, spec.f_numbers[0], spec.f_numbers[1]
        )));
    }
    let results: Vec<std::result::Result<Found, Reason>> = library
        .lenses
        .zooms()
        .par_iter()
        .map(|members| {
            let entries: Vec<_> = members
                .iter()
                .map(|&member| &library.lenses.entries()[member])
                .collect();
            const NO_FOCAL: Reason = "no positive focal length";
            let short = entries.first().and_then(|entry| entry.efl_mm).ok_or(NO_FOCAL)?;
            let long = entries.last().and_then(|entry| entry.efl_mm).ok_or(NO_FOCAL)?;
            // The short end is met exactly unless the long end or the picture needs a longer lens.
            let exact = spec.short_mm / short;
            let most = exact * (1.0 + MARKING_TOLERANCE);
            let mut scale = exact;
            if scale * long < 0.98 * spec.long_mm {
                scale = scale.max((1.0 - MARKING_TOLERANCE) * spec.long_mm / long);
            }
            if scale > most {
                return Err("zoom range too small");
            }
            let half_field = |focal: f64| (spec.format.half_diagonal_mm() / focal).atan().to_degrees();
            for entry in &entries {
                let focal = exact * entry.efl_mm.ok_or(NO_FOCAL)?;
                let mut wanted = Requirements::new(focal, spec.f_numbers[0], half_field(focal));
                wanted.marking_tolerance = MARKING_TOLERANCE;
                let field = entry.half_field_deg.ok_or("source states no field")?;
                let real = wanted.focal_for(field).ok_or("field too small")?;
                scale = scale.max(exact * real / focal);
            }
            let (positions, wanted) = entries
                .iter()
                .map(|entry| {
                    let focal = scale * entry.efl_mm.ok_or(NO_FOCAL)?;
                    let along = ((focal - spec.short_mm) / (spec.long_mm - spec.short_mm)).clamp(0.0, 1.0);
                    let f_number = spec.f_numbers[0] + along * (spec.f_numbers[1] - spec.f_numbers[0]);
                    // A hair less than the field the scale was chosen for, against rounding.
                    let mut wanted = Requirements::new(focal, f_number, half_field(focal) * (1.0 - 1e-9));
                    wanted.marking_tolerance = MARKING_TOLERANCE;
                    let stated = stated_f_number(entry).ok_or("source states no f-number")?;
                    wanted.f_number = wanted.f_number_for(stated).ok_or("too slow")?;
                    wanted.marking_tolerance = 0.0;
                    wanted.patents = spec.patents;
                    wanted.zoom_positions = true;
                    wanted.max_length_mm = spec.max_length_mm;
                    suits(entry, &wanted)?;
                    let design = adapt_scaled(library, entry, &wanted, scale, None)?;
                    within_limits(&design, &wanted)?;
                    Ok((design, wanted))
                })
                .collect::<std::result::Result<Vec<_>, Reason>>()?
                .into_iter()
                .unzip();
            let rank = spec.patents.rank(&entries[0].patents);
            Ok((rank, entries[0].family.clone(), ZoomDesign { positions }, wanted))
        })
        .collect();
    let mut selection = ZoomSelection::default();
    let mut found = Vec::new();
    for result in results {
        match result {
            Ok(zoom) => found.push(zoom),
            Err(reason) => *selection.rejected.entry(reason.to_string()).or_default() += 1,
        }
    }
    let order = |a: &(u8, f64), b: &(u8, f64)| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1));
    found.sort_by(|a, b| order(&(a.0, a.2.mean_spot_mm()), &(b.0, b.2.mean_spot_mm())));
    let mut families = std::collections::BTreeSet::new();
    found.retain(|(_, family, ..)| families.insert(family.clone()));
    found.truncate(spec.count);
    let mut designs: Vec<(u8, ZoomDesign)> = found
        .into_par_iter()
        .map(|(rank, _, mut zoom, wanted)| {
            if spec.preferred_glasses {
                use_preferred(library, &mut zoom.positions, &wanted);
            }
            (rank, zoom)
        })
        .collect();
    designs.sort_by(|a, b| order(&(a.0, a.1.mean_spot_mm()), &(b.0, b.1.mean_spot_mm())));
    selection.designs = designs.into_iter().map(|(_, zoom)| zoom).collect();
    Ok(selection)
}
