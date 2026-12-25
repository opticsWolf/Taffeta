//! Achromats and apochromats: glasses chosen from the catalogues, shapes solved for them.
//!
//! The powers of the elements follow from the glasses: two bring the C and F lines to one focus,
//! three add the g line. That holds for the finished thick lens, not just for thin ones. What is left
//! free, one bending for a cemented lens and one per element for an air-spaced one, goes to the
//! smallest traced blur.

use std::collections::BTreeMap;
use std::sync::Arc;

use rayon::prelude::*;
use taffeta_core::material::{Material, Vacuum, lines};
use taffeta_seq::{Field, SequentialSystem};

use super::design::Design;
use super::library::{DesignLibrary, Glass};
use super::makers::{diffraction_mm, preferred_first};
use super::performance::{Probe, evaluate};
use super::solve::{Stack, minimise, newton, sag, thickness};
use crate::error::{Error, Result};

/// The construction of an objective.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ObjectiveKind {
    /// Two cemented elements, two colours in one focus.
    CementedAchromat,
    /// Two elements with an air gap: corrects spherical aberration and coma for more glass pairs.
    AirSpacedAchromat,
    /// Three cemented elements, three colours in one focus.
    CementedApochromat,
    /// Three elements with air gaps, three colours in one focus.
    AirSpacedApochromat,
}

impl ObjectiveKind {
    fn elements(self) -> usize {
        match self {
            Self::CementedAchromat | Self::AirSpacedAchromat => 2,
            Self::CementedApochromat | Self::AirSpacedApochromat => 3,
        }
    }

    fn cemented(self) -> bool {
        matches!(self, Self::CementedAchromat | Self::CementedApochromat)
    }

    fn name(self) -> &'static str {
        match self {
            Self::CementedAchromat => "cemented achromat",
            Self::AirSpacedAchromat => "air-spaced achromat",
            Self::CementedApochromat => "cemented apochromat",
            Self::AirSpacedApochromat => "air-spaced apochromat",
        }
    }

    /// The colours the blur is measured with.
    fn wavelengths(self) -> Vec<f64> {
        let mut wavelengths = vec![lines::D, lines::F, lines::C];
        if self.elements() == 3 {
            wavelengths.push(lines::G);
        }
        wavelengths
    }
}

/// An objective to design.
#[derive(Debug, Clone, PartialEq)]
pub struct ObjectiveSpec {
    /// Focal length at the d line, in mm.
    pub focal_length_mm: f64,
    /// F-number.
    pub f_number: f64,
    /// Half field in degrees; the default is 0.5°.
    pub half_field_deg: f64,
    /// Construction.
    pub kind: ObjectiveKind,
    /// Makers to take glass from. Empty for Schott and Hoya, and others if those are not good enough.
    pub vendors: Vec<String>,
    /// Exact glasses as `(maker, name)`, in order from the front. Empty to search the catalogues.
    pub glasses: Vec<(String, String)>,
    /// Whether the search may take calcium fluoride and other crystals, which cost far more than glass.
    pub crystals: bool,
    /// Most designs to return.
    pub count: usize,
}

impl ObjectiveSpec {
    /// An objective with glasses of any maker.
    #[must_use]
    pub fn new(focal_length_mm: f64, f_number: f64, kind: ObjectiveKind) -> Self {
        Self {
            focal_length_mm,
            f_number,
            half_field_deg: 0.5,
            kind,
            vendors: Vec::new(),
            glasses: Vec::new(),
            crystals: false,
            count: 5,
        }
    }
}

/// Designs objectives, smallest blur first.
///
/// # Errors
/// [`Error::InvalidParameter`] for impossible numbers or when no glass combination works,
/// [`Error::UnknownGlass`] for a glass its maker does not list.
pub fn objectives(library: &DesignLibrary, spec: &ObjectiveSpec) -> Result<Vec<Design>> {
    let valid = |value: f64| value.is_finite() && value > 0.0;
    if !(valid(spec.focal_length_mm) && valid(spec.f_number) && valid(spec.half_field_deg)) {
        return Err(Error::InvalidParameter(format!(
            "an objective needs a positive focal length, f-number and field, got {} mm, f/{}, ±{}°",
            spec.focal_length_mm, spec.f_number, spec.half_field_deg
        )));
    }
    if !spec.glasses.is_empty() {
        return search(library, spec, &[]);
    }
    preferred_first(
        &spec.vendors,
        diffraction_mm(spec.f_number),
        |design: &Design| design.performance.mean_spot_mm(),
        |vendors| search(library, spec, vendors),
    )
}

/// The objectives with glasses of `vendors`, or of all makers if there are none.
fn search(library: &DesignLibrary, spec: &ObjectiveSpec, vendors: &[String]) -> Result<Vec<Design>> {
    let sets = if spec.glasses.is_empty() {
        let offered = distinct(
            library,
            vendors,
            spec.crystals,
            if spec.kind.elements() == 3 { 5.0 } else { 1.0 },
        );
        if spec.kind.elements() == 3 {
            triples(&offered)
        } else {
            pairs(&offered)
        }
    } else {
        if spec.glasses.len() != spec.kind.elements() {
            return Err(Error::InvalidParameter(format!(
                "a {} needs {} glasses, got {}",
                spec.kind.name(),
                spec.kind.elements(),
                spec.glasses.len()
            )));
        }
        let glasses = spec.glasses.iter().map(|(vendor, name)| library.glass(vendor, name));
        vec![glasses.collect::<Result<Vec<_>>>()?]
    };
    let probe = Probe::new(
        [0.0, 0.7, 1.0]
            .map(|h| Field::angle_y(h * spec.half_field_deg))
            .to_vec(),
    )
    .wavelengths(&spec.kind.wavelengths())
    .rings(3);
    let mut shaped: Vec<(f64, Vec<&Glass>, SequentialSystem)> = sets
        .par_iter()
        .filter_map(|glasses| {
            let (blur, system) = shape(spec, glasses, &probe)?;
            Some((blur, glasses.clone(), system))
        })
        .collect();
    shaped.sort_by(|a, b| a.0.total_cmp(&b.0));
    if shaped.is_empty() {
        return Err(Error::InvalidParameter(format!(
            "no glasses make a {} of f/{} without surfaces too steep to polish",
            spec.kind.name(),
            spec.f_number
        )));
    }
    let finer = probe.rings(6);
    shaped
        .iter()
        .take(spec.count)
        .map(|(_, glasses, system)| {
            let labels: Vec<String> = glasses.iter().map(|glass| glass.label()).collect();
            let name = format!(
                "{} {} mm f/{}, {}",
                spec.kind.name(),
                spec.focal_length_mm,
                spec.f_number,
                labels.join(" + ")
            );
            let mut design = Design::measure(name, system, &finer)?;
            for glass in glasses {
                let others = similar(library, glass, vendors);
                if !others.is_empty() {
                    design.notes.push(format!(
                        "glasses close to {}, but not the same: {}",
                        glass.label(),
                        others.join(", ")
                    ));
                }
            }
            Ok(design)
        })
        .collect()
}

/// How far apart two glasses are, 1 at the edge of what a small change of the radii makes up for.
fn distance(a: &Glass, b: &Glass) -> f64 {
    let parts = [
        (a.nd - b.nd) / 0.002,
        (a.vd - b.vd) / 0.5,
        (a.partial_gf - b.partial_gf) / 0.002,
    ];
    parts.iter().fold(0.0, |worst, part| f64::max(worst, part.abs()))
}

/// Other makers' glasses that nearly match.
fn similar(library: &DesignLibrary, glass: &Glass, vendors: &[String]) -> Vec<String> {
    let mut kept: Vec<&Glass> = Vec::new();
    for other in offered(library, vendors) {
        // Makers list one glass several times, by quality or by the way it is pressed.
        let listed = |known: &&Glass| known.vendor == other.vendor && distance(known, other) < 0.05;
        if other.vendor != glass.vendor && distance(glass, other) < 0.5 && !kept.iter().any(listed) {
            kept.push(other);
        }
    }
    kept.into_iter().take(6).map(Glass::label).collect()
}

fn offered<'a>(library: &'a DesignLibrary, vendors: &'a [String]) -> impl Iterator<Item = &'a Glass> {
    library.glasses.iter().filter(move |glass| {
        vendors.is_empty() || vendors.iter().any(|vendor| vendor.eq_ignore_ascii_case(&glass.vendor))
    })
}

/// One glass for each kind on offer; glasses nearer than `spacing` count as one.
pub(super) fn distinct<'a>(
    library: &'a DesignLibrary,
    vendors: &'a [String],
    crystals: bool,
    spacing: f64,
) -> Vec<&'a Glass> {
    let mut kept: Vec<&Glass> = Vec::new();
    let mut offered: Vec<&Glass> = offered(library, vendors)
        .filter(|glass| crystals || !glass.crystal)
        .collect();
    offered.sort_by_key(|glass| glass.is_special_grade());
    for glass in offered {
        if kept.iter().all(|other| distance(glass, other) > spacing) {
            kept.push(glass);
        }
    }
    kept
}

/// Sorts `candidates` into bins and keeps the lowest few of each.
fn best_of_bins<'a>(candidates: Vec<(i64, f64, Vec<&'a Glass>)>, keep: usize) -> Vec<Vec<&'a Glass>> {
    let mut bins: BTreeMap<i64, Vec<(f64, Vec<&'a Glass>)>> = BTreeMap::new();
    for (bin, score, glasses) in candidates {
        bins.entry(bin).or_default().push((score, glasses));
    }
    bins.into_values()
        .flat_map(|mut bin| {
            bin.sort_by(|a, b| a.0.total_cmp(&b.0));
            bin.truncate(keep);
            bin.into_iter().map(|(_, glasses)| glasses)
        })
        .collect()
}

/// Glass pairs worth shaping, in both orders.
///
/// Whether a cemented pair can cancel spherical aberration and coma depends on the step in index, so
/// the pairs with the weakest elements and the least secondary colour are taken for each step.
pub(super) fn pairs<'a>(glasses: &[&'a Glass]) -> Vec<Vec<&'a Glass>> {
    let mut candidates = Vec::new();
    for crown in glasses {
        for flint in glasses {
            let spread = crown.vd - flint.vd;
            if spread < 12.0 {
                continue;
            }
            let strength = (crown.vd + flint.vd) / spread;
            let secondary = (crown.partial_gf - flint.partial_gf).abs() / spread;
            let score = (strength / 3.0).powi(2) + secondary / 5e-4;
            let bin = ((flint.nd - crown.nd) / 0.02).round() as i64;
            candidates.push((bin, score, vec![*crown, *flint]));
        }
    }
    let mut chosen = best_of_bins(candidates, 6);
    let turned: Vec<_> = chosen.iter().map(|pair| vec![pair[1], pair[0]]).collect();
    chosen.extend(turned);
    chosen
}

/// Glass triples worth shaping: for each glass of low dispersion the ones with the weakest elements.
fn triples<'a>(glasses: &[&'a Glass]) -> Vec<Vec<&'a Glass>> {
    const MOST_STRENGTH: f64 = 8.0;
    let mut sorted = glasses.to_vec();
    sorted.sort_by(|a, b| b.vd.total_cmp(&a.vd));
    let candidates: Vec<_> = (0..sorted.len())
        .into_par_iter()
        .filter(|&first| sorted[first].vd > 60.0)
        .flat_map_iter(|first| {
            let mut found = Vec::new();
            for second in first + 1..sorted.len() {
                for third in second + 1..sorted.len() {
                    let set = [sorted[first], sorted[second], sorted[third]];
                    let Some(powers) = powers(&set) else { continue };
                    let strength: f64 = powers.iter().map(|power| power.abs()).sum();
                    if strength < MOST_STRENGTH {
                        found.push((first as i64, strength, alternate(&set, &powers)));
                    }
                }
            }
            found.sort_by(|a: &(i64, f64, Vec<&Glass>), b| a.1.total_cmp(&b.1));
            found.truncate(16);
            found
        })
        .collect();
    let mut chosen = best_of_bins(candidates, 16);
    let turned: Vec<_> = chosen
        .iter()
        .map(|set| set.iter().rev().copied().collect::<Vec<_>>())
        .collect();
    chosen.extend(turned);
    chosen
}

/// Puts the element whose power has the odd sign in the middle, where its aberrations balance.
fn alternate<'a>(set: &[&'a Glass], powers: &[f64]) -> Vec<&'a Glass> {
    let negative = powers.iter().filter(|power| **power < 0.0).count();
    let odd = powers
        .iter()
        .position(|power| (*power < 0.0) == (negative == 1))
        .unwrap_or(1);
    let mut order = set.to_vec();
    order.swap(1, odd);
    order
}

/// Element powers of a thin lens of power 1 that brings two or three colours to one focus.
fn powers(glasses: &[&Glass]) -> Option<Vec<f64>> {
    use taffeta_core::nalgebra::{DMatrix, DVector};
    let count = glasses.len();
    let matrix = DMatrix::from_fn(count, count, |row, column| {
        let glass = glasses[column];
        match row {
            0 => 1.0,
            1 => 1.0 / glass.vd,
            _ => glass.partial_gf / glass.vd,
        }
    });
    let mut target = DVector::zeros(count);
    target[0] = 1.0;
    let solution = matrix.lu().solve(&target)?;
    solution
        .iter()
        .all(|power| power.is_finite())
        .then(|| solution.iter().copied().collect())
}

/// The size of a colour-corrected group.
#[derive(Clone, Copy)]
pub(super) struct Group {
    /// Focal length in mm; negative diverges.
    pub focal_mm: f64,
    /// Clear semi-diameter in mm.
    pub semi_mm: f64,
    /// Whether the elements are cemented.
    pub cemented: bool,
}

/// The elements with total curvatures `bends` and front shapes `fronts`, all in units of the focal
/// length.
fn assemble(group: Group, glasses: &[&Glass], bends: &[f64], fronts: &[f64]) -> Option<Stack> {
    let (focal, semi) = (group.focal_mm, group.semi_mm);
    let air: Arc<dyn Material> = Arc::new(Vacuum);
    let mut stack = Stack::default();
    if group.cemented {
        let mut front = fronts[0] / focal;
        for (glass, bend) in glasses.iter().zip(bends) {
            let back = front - bend / focal;
            stack.push(front, thickness(front, back, semi)?, &glass.material, semi);
            front = back;
        }
        sag(front, semi)?;
        stack.push(front, 0.0, &air, semi);
        return Some(stack);
    }
    // Neighbours stay this far apart where they come closest, at the middle or at the edge.
    let clearance = 0.02 * semi;
    for (index, glass) in glasses.iter().enumerate() {
        let front = fronts[index] / focal;
        let back = front - bends[index] / focal;
        let gap = match fronts.get(index + 1) {
            Some(next) => clearance + (sag(back, semi)? - sag(next / focal, semi)?).max(0.0),
            None => 0.0,
        };
        stack.push(front, thickness(front, back, semi)?, &glass.material, semi);
        stack.push(back, gap, &air, semi);
    }
    Some(stack)
}

/// The elements for given front shapes, with the total curvatures that meet the focal length and the
/// colour conditions of the thick lens.
pub(super) fn solve(group: Group, glasses: &[&Glass], start: &[f64], fronts: &[f64]) -> Option<Stack> {
    let focal = group.focal_mm;
    let bends = newton(start.to_vec(), |bends| {
        let stack = assemble(group, glasses, bends, fronts)?;
        let (power, _) = stack.power_and_focus(lines::D);
        let focus = |line: f64| stack.power_and_focus(line).1 / focal;
        let (blue, red) = (focus(lines::F), focus(lines::C));
        let mut miss = vec![power * focal - 1.0, blue - red];
        if glasses.len() == 3 {
            miss.push(focus(lines::G) - 0.5 * (blue + red));
        }
        miss.iter().all(|value| value.is_finite()).then_some(miss)
    })?;
    assemble(group, glasses, &bends, fronts)
}

/// Total curvatures of thin elements that meet the colour conditions, times the focal length.
pub(super) fn thin_bends(glasses: &[&Glass]) -> Option<Vec<f64>> {
    let powers = powers(glasses)?;
    Some(
        powers
            .iter()
            .zip(glasses)
            .map(|(power, glass)| power / (glass.nd - 1.0))
            .collect(),
    )
}

/// The best shape for one set of glasses, and its blur.
fn shape(spec: &ObjectiveSpec, glasses: &[&Glass], probe: &Probe) -> Option<(f64, SequentialSystem)> {
    let bends = thin_bends(glasses)?;
    let group = Group {
        focal_mm: spec.focal_length_mm,
        semi_mm: 0.5 * spec.focal_length_mm / spec.f_number,
        cemented: spec.kind.cemented(),
    };
    let build = |fronts: &[f64]| -> Option<SequentialSystem> {
        solve(group, glasses, &bends, fronts)?
            .system(false)
            .ok()?
            .with_stop(0)
            .ok()
    };
    let cost = |fronts: &[f64]| {
        build(fronts)
            .and_then(|system| evaluate(&system, probe).ok())
            .filter(|performance| performance.transmitted() > 0.8)
            .map_or(f64::INFINITY, |performance| performance.mean_spot_mm())
    };
    // Elements that touch, bent more or less towards the light, are the starting points.
    let start = (-4..=6)
        .map(|step| {
            let mut fronts = vec![f64::from(step)];
            if !spec.kind.cemented() {
                for bend in &bends[..bends.len() - 1] {
                    fronts.push(fronts[fronts.len() - 1] - bend);
                }
            }
            (cost(&fronts), fronts)
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .filter(|(blur, _)| blur.is_finite())?
        .1;
    let rounds = if spec.kind.cemented() { 25 } else { 80 };
    let (fronts, blur) = minimise(&start, 0.4, rounds, cost);
    blur.is_finite().then_some(())?;
    Some((blur, build(&fronts)?))
}
