// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Ghosts of systems with mirrors and gratings against the non-sequential engine.
//!
//! The waveguide tracer gets the same parts as free surfaces, each once, and a
//! detector. It knows no prescription: it looks for the nearest surface and splits
//! every ray. Here every branch that reaches the detector is sorted by the
//! surfaces it met, and each such family must be a route of the analysis with the
//! same power and the same place, and the other way round. Families with more
//! unintended reflections than the analysis follows, and light that jumps to a
//! surface it has no gap to, are counted and reported.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use taffeta_core::coating::IdealCoating;
use taffeta_core::interaction::{Absorbing, BranchKind, Diffractive, InteractionKind, Refractive, TableEfficiency};
use taffeta_core::irradiance::TubeMesh;
use taffeta_core::material::{Constant, Material, MaterialLibrary, Vacuum};
use taffeta_core::phase::LinearGrating;
use taffeta_core::snell::Side;
use taffeta_core::{Aperture, Conic, Ray, Surface, Vec2, Vec3};
use taffeta_seq::aiming::Launcher;
use taffeta_seq::analysis::{GhostOptions, GhostRoute, PupilPattern, RouteAnalysis, RouteEvent, route_system};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::Field;
use taffeta_seq::system::SequentialSystem;
use taffeta_seq::trace;
use taffeta_waveguide::{Scene, SceneSurface, TraceConfig, Tracer};

const NM: f64 = 587.5618;
/// Branches below this are not followed.
const CUTOFF: f64 = 1e-10;

/// A surface met and what came of it: `T`, `R` or the order taken.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Met {
    Through(usize),
    Back(usize),
    Order(usize, i32),
}

impl Met {
    fn part(self) -> usize {
        match self {
            Self::Through(k) | Self::Back(k) | Self::Order(k, _) => k,
        }
    }
}

/// One physical part: the row it is taken from, and the glass on its two sides.
struct Part {
    row: usize,
    front: f64,
    back: f64,
}

/// A prescription and the parts it is made of.
struct Case {
    system: SequentialSystem,
    parts: Vec<Part>,
    /// The part each row stands for.
    part_of: Vec<Option<usize>>,
    /// Things that only block.
    blocks: Vec<Surface>,
    options: GhostOptions,
    /// Largest number of branches one ray may leave on the detector.
    branches: usize,
}

/// What the comparison found.
#[derive(Debug, Default)]
struct Outcome {
    routes: usize,
    listed: f64,
    /// Families and power with more reflections than were asked for.
    higher: (usize, f64),
    /// Families and power that jump over a surface.
    jumps: (usize, f64),
    /// Families and power that go to and fro between mirrors more often than was
    /// asked for.
    rounds: (usize, f64),
    worst_power: f64,
    worst_place: f64,
}

fn medium(n: f64) -> Arc<dyn Material> {
    if n == 1.0 {
        Arc::new(Vacuum)
    } else {
        Arc::new(Constant::real("glass", n))
    }
}

fn compare(name: &str, case: &Case) -> Outcome {
    let resolved = case.system.resolve().unwrap();
    let rows = resolved.surfaces();
    let mut scene = Scene::new();
    for part in &case.parts {
        let mut surface = rows[part.row].surface.clone();
        if surface.interaction.kind() == InteractionKind::Refract {
            surface.interaction = Arc::new(Refractive { branching: true });
        }
        scene.push(SceneSurface::new(surface, medium(part.front), medium(part.back)));
    }
    for block in &case.blocks {
        scene.push(SceneSurface::new(block.clone(), medium(1.0), medium(1.0)));
    }
    let image = rows.last().unwrap();
    let mut detector = image.surface.clone();
    detector.interaction = Arc::new(Absorbing);
    let detector = scene.push(SceneSurface::new(detector, medium(1.0), medium(1.0)).detector());

    // The rays and their shares are the ones the analysis uses.
    let analysis = RouteAnalysis::compute(&case.system, NM, &case.options).unwrap();
    let radius = analysis.pupil_radius_mm;
    let launcher = Launcher::new(&resolved, NM).unwrap().with_pupil_radius(radius);
    let points = PupilPattern::hexapolar(case.options.rings).points();
    let sources: Vec<Vec2> = points.iter().map(|p| p.to_vec2() * radius).collect();
    let areas = TubeMesh::hexapolar(case.options.rings).source_areas(&sources);
    let whole: f64 = areas.iter().sum();

    let is_refracting = |part: usize| rows[case.parts[part].row].kind() == InteractionKind::Refract;
    let unintended = |way: &[Met]| {
        let back = |m: &&Met| matches!(m, Met::Back(k) if is_refracting(*k));
        way.iter().filter(back).count()
    };

    // family -> power, power times place, and the single rays.
    type Family = (f64, Vec3, Vec<(usize, f64, Vec3)>);
    let mut families: BTreeMap<Vec<Met>, Family> = BTreeMap::new();
    let config = TraceConfig::deterministic()
        .recording(case.branches)
        .with_max_depth(40)
        .with_energy_cutoff(CUTOFF);
    let tracer = Tracer::new(&scene, &config);
    let field = case.options.field.unwrap_or(Field::on_axis());
    // From well before the first surface, whose rim may stand out.
    let rays: Vec<_> = points
        .iter()
        .map(|&p| launcher.launch(field, p).unwrap())
        .map(|ray| Ray::new(ray.at(-10.0), ray.direction, NM, 1.0).unwrap())
        .collect();
    for (index, ray) in rays.iter().enumerate() {
        let free = tracer.trace_one(ray, 1).unwrap();
        assert!(
            free.paths.len() < case.branches,
            "{name}: {} branches",
            free.paths.len()
        );
        assert_eq!(
            free.paths.len(),
            free.detector_hits.len(),
            "{name}: a path for each arrival"
        );
        for (path, hit) in free.paths.iter().zip(&free.detector_hits) {
            assert_eq!(hit.surface, detector);
            let way = path
                .steps
                .iter()
                .filter(|s| s.surface != detector)
                .map(|s| match s.kind {
                    BranchKind::Refracted | BranchKind::Transmitted => Met::Through(s.surface),
                    BranchKind::Reflected | BranchKind::TotalInternalReflection => Met::Back(s.surface),
                    BranchKind::Diffracted { order, .. } => Met::Order(s.surface, order),
                })
                .collect();
            let power = hit.energy * areas[index] / whole;
            let family = families.entry(way).or_insert((0.0, Vec3::zeros(), Vec::new()));
            family.0 += power;
            family.1 += hit.point * power;
            family.2.push((index, hit.energy, hit.point));
        }
    }

    let way_of = |route: &GhostRoute| -> Vec<Met> {
        let met = route.steps().iter().filter_map(|step| {
            let part = case.part_of.get(step.surface).copied().flatten()?;
            match step.event {
                RouteEvent::Transmit => Some(Met::Through(part)),
                RouteEvent::Mirror | RouteEvent::Reflect => Some(Met::Back(part)),
                RouteEvent::Diffract { order, .. } => Some(Met::Order(part, order)),
                RouteEvent::Pass | RouteEvent::Arrive => None,
            }
        });
        met.collect()
    };
    let mut outcome = Outcome::default();
    assert_eq!(analysis.traced.len(), analysis.screened.len(), "all of them");
    let mut named = BTreeSet::new();
    for ghost in &analysis.traced {
        let way = way_of(&ghost.route);
        assert!(named.insert(way.clone()), "{name}: {way:?} is listed twice");
        let Some(light) = ghost.image else {
            assert!(!families.contains_key(&way), "{name}: {way:?} has light");
            continue;
        };
        let (power, place, single) = families
            .remove(&way)
            .unwrap_or_else(|| panic!("{name}: {way:?} is not found, with {light:?} {:?}", ghost.spot));
        outcome.routes += 1;
        outcome.listed += power;
        outcome.worst_power = outcome.worst_power.max((light.power / power - 1.0).abs());
        let spot = ghost.spot.unwrap();
        assert_eq!(spot.rays, single.len(), "{name}: rays along {way:?}");
        let centroid = image.surface.frame.to_local_point(place / power);
        let off = (Vec2::new(centroid.x, centroid.y) - spot.centroid_mm).norm();
        outcome.worst_place = outcome.worst_place.max(off);
        // Ray by ray through the unfolded system, too.
        let unfolded = route_system(&case.system, NM, &ghost.route).unwrap().resolve().unwrap();
        for (index, energy, point) in single {
            let traced = trace::trace_through(&unfolded, &rays[index]).unwrap();
            let hit = traced.record_at_image(&unfolded).unwrap();
            outcome.worst_place = outcome.worst_place.max((hit.point - point).norm());
            outcome.worst_power = outcome.worst_power.max((traced.throughput / energy - 1.0).abs());
        }
    }

    // Which parts have a gap between them.
    let order: Vec<usize> = case.part_of.iter().flatten().copied().collect();
    let next_to: BTreeSet<(usize, usize)> = order.windows(2).flat_map(|w| [(w[0], w[1]), (w[1], w[0])]).collect();
    let design = |part: usize| {
        let grating = rows[case.parts[part].row].surface.interaction.diffractive();
        grating.unwrap().design_order
    };
    let turns_too_often = |way: &[Met]| {
        let count = |pairs: &[(usize, usize)], gap| pairs.iter().filter(|&&p| p == gap).count();
        let main: Vec<(usize, usize)> = order.windows(2).map(|w| (w[0], w[1])).collect();
        let mut since = Vec::new();
        way.windows(2).any(|w| {
            if matches!(w[0], Met::Back(k) if is_refracting(k)) {
                since.clear();
            }
            let gap = (w[0].part(), w[1].part());
            since.push(gap);
            count(&since, gap) > count(&main, gap).max(1) + case.options.extra_mirror_passes as usize
        })
    };
    for (way, (power, ..)) in families {
        let parts: Vec<usize> = way.iter().map(|m| m.part()).collect();
        let wrong = way
            .iter()
            .any(|m| matches!(m, Met::Order(k, order) if *order != design(*k)));
        if parts == order && unintended(&way) == 0 && !wrong {
            continue; // the image itself
        }
        let jumps = parts.first() != order.first()
            || parts.last() != order.last()
            || parts.windows(2).any(|w| !next_to.contains(&(w[0], w[1])));
        if jumps {
            outcome.jumps.0 += 1;
            outcome.jumps.1 += power;
        } else if unintended(&way) <= 2 && turns_too_often(&way) {
            outcome.rounds.0 += 1;
            outcome.rounds.1 += power;
        } else {
            assert!(unintended(&way) > 2, "{name}: {way:?} is not listed, power {power}");
            outcome.higher.0 += 1;
            outcome.higher.1 += power;
        }
    }
    println!("{name}: {outcome:?}");
    outcome
}

fn build(rows: impl IntoIterator<Item = Row>) -> SequentialSystem {
    let builder = rows.into_iter().fold(SystemBuilder::new(), SystemBuilder::row);
    builder.build(&MaterialLibrary::new()).expect("builds")
}

fn silver(system: &mut SequentialSystem, rows: &[usize], reflectance: f64) {
    for &row in rows {
        system.surfaces[row].surface.coating = Some(Arc::new(IdealCoating {
            reflectance,
            transmittance: 0.0,
        }));
    }
}

fn options(pupil_radius_mm: f64, field: Field) -> GhostOptions {
    GhostOptions {
        top_k: usize::MAX,
        rings: 8,
        pupil_radius_mm: Some(pupil_radius_mm),
        field: Some(field),
        ..GhostOptions::default()
    }
}

/// Every row is a part of its own.
fn one_part_each(rows: usize) -> Vec<Option<usize>> {
    (0..rows).map(Some).chain([None]).collect()
}

fn check(outcome: &Outcome, routes: usize) {
    assert_eq!(outcome.routes, routes, "{outcome:?}");
    assert!(outcome.worst_power < 1e-10, "{outcome:?}");
    assert!(outcome.worst_place < 1e-8, "{outcome:?}");
}

#[test]
fn a_folded_lens() {
    let shape = [
        (30.0189, 4.0, 1.62041),
        (-63.0945, 4.21698, 1.0),
        (-18.2466, 4.0, 1.62004),
        (31.338, 9.0, 1.0),
        (0.0, 11.0, 1.0),
        (623.507, 4.0, 1.62041),
        (-16.4225, 30.0, 1.0),
    ];
    let mut rows: Vec<Row> = shape
        .iter()
        .enumerate()
        .map(|(k, &(radius, gap, n))| match k {
            4 => Row::new(radius, gap)
                .mirror()
                .semi_diameter(16.0)
                .tilt_deg(Vec3::new(45.0, 0.0, 20.0)),
            3 => Row::new(radius, gap).index(n).semi_diameter(5.0).stop(),
            _ => Row::new(radius, gap).index(n).semi_diameter(8.0),
        })
        .collect();
    rows.push(Row::new(0.0, 0.0).image().semi_diameter(12.0));
    let mut system = build(rows);
    silver(&mut system, &[4], 0.9);
    let glass = [1.0, 1.62041, 1.0, 1.62004, 1.0, 1.0, 1.62041, 1.0];
    let part = |row: usize| Part {
        row,
        front: glass[row],
        back: glass[row + 1],
    };
    let case = Case {
        system,
        parts: (0..7).map(part).collect(),
        part_of: one_part_each(7),
        blocks: Vec::new(),
        options: options(3.5, Field::angle(2.0, 3.0)),
        branches: 20_000,
    };
    let outcome = compare("folded lens", &case);
    check(&outcome, 15);
}

#[test]
fn a_catadioptric_telescope() {
    // A weak corrector, a primary with a hole, a secondary that casts a shadow and
    // a window in front of the image.
    let mut system = build([
        Row::new(0.0, 5.0).index(1.5168).semi_diameter(32.0).stop(),
        Row::new(-4000.0, 9.0).semi_diameter(32.0),
        Row::new(0.0, 86.0).dummy(),
        Row::new(-240.0, -85.0).mirror(),
        Row::new(-105.0, 85.0).mirror().semi_diameter(10.0),
        Row::new(-240.0, 5.0).dummy().semi_diameter(8.0),
        Row::new(0.0, 3.0).index(1.5168).semi_diameter(12.0),
        Row::new(0.0, 12.0).semi_diameter(12.0),
        Row::new(0.0, 0.0).image().semi_diameter(15.0),
    ]);
    system.surfaces[2].surface.aperture = Some(Aperture::annular(12.0, 60.0));
    system.surfaces[3].surface.aperture = Some(Aperture::annular(8.0, 40.0));
    silver(&mut system, &[3, 4], 0.88);
    let resolved = system.resolve().unwrap();
    let disc = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_aperture(Aperture::circular(12.0))
        .with_frame(resolved.surfaces()[2].surface.frame);
    let part = |row, front, back| Part { row, front, back };
    let mut case = Case {
        parts: vec![
            part(0, 1.0, 1.5168),
            part(1, 1.5168, 1.0),
            part(3, 1.0, 1.0),
            part(4, 1.0, 1.0),
            part(6, 1.0, 1.5168),
            part(7, 1.5168, 1.0),
        ],
        part_of: vec![Some(0), Some(1), None, Some(2), Some(3), None, Some(4), Some(5), None],
        blocks: vec![disc],
        options: options(30.0, Field::angle_y(0.4)),
        branches: 20_000,
        system,
    };
    let outcome = compare("catadioptric", &case);
    check(&outcome, 8);
    // A little light runs to the primary and back twice before it finds the hole.
    assert_eq!(outcome.rounds.0, 2);
    assert!(outcome.rounds.1 < 0.01 * outcome.listed);
    case.options.extra_mirror_passes = 1;
    let further = compare("catadioptric, one more pass", &case);
    check(&further, 10);
    assert_eq!(further.rounds.0, 0);
}

#[test]
fn a_mangin_mirror() {
    let image = 118.0;
    let mut system = build([
        Row::new(-150.0, 8.0).index(1.5168).semi_diameter(26.0).stop(),
        Row::new(-220.0, -8.0).mirror().semi_diameter(26.0),
        Row::new(-150.0, -image).semi_diameter(26.0),
        Row::new(0.0, 0.0).image().semi_diameter(6.0),
    ]);
    silver(&mut system, &[1], 0.93);
    let part = |row, front, back| Part { row, front, back };
    let case = Case {
        system,
        parts: vec![part(0, 1.0, 1.5168), part(1, 1.5168, 1.0)],
        part_of: vec![Some(0), Some(1), Some(0), None],
        blocks: Vec::new(),
        options: options(24.0, Field::angle_y(0.5)),
        branches: 20_000,
    };
    let outcome = compare("Mangin mirror", &case);
    check(&outcome, 3);
    assert_eq!(outcome.rounds.0, 0);
}

fn grating(side: Side, design_order: i32, shares: &[(i32, f64)], period_mm: f64) -> Diffractive {
    Diffractive {
        phase: Arc::new(LinearGrating::along_x(period_mm)),
        side,
        design_order,
        orders: shares.iter().map(|s| s.0).collect(),
        efficiency: Some(Arc::new(TableEfficiency {
            orders: shares.to_vec(),
        })),
        guided_order0: false,
    }
}

#[test]
fn a_lens_with_a_transmission_grating() {
    let mut system = build([
        Row::new(80.0, 5.0).index(1.5168).semi_diameter(10.0).stop(),
        Row::new(-120.0, 6.0).semi_diameter(10.0),
        Row::new(0.0, 4.0).semi_diameter(14.0),
        Row::new(0.0, 3.0).index(1.6).semi_diameter(14.0),
        Row::new(-300.0, 70.0).semi_diameter(14.0),
        Row::new(0.0, 0.0).image().semi_diameter(40.0),
    ]);
    let shares = [(-1, 0.1), (0, 0.15), (1, 0.6), (2, 0.05)];
    system.surfaces[2].surface.interaction = Arc::new(grating(Side::Transmit, 1, &shares, 5.0e-3));
    let part = |row, front, back| Part { row, front, back };
    let case = Case {
        system,
        parts: vec![
            part(0, 1.0, 1.5168),
            part(1, 1.5168, 1.0),
            part(2, 1.0, 1.0),
            part(3, 1.0, 1.6),
            part(4, 1.6, 1.0),
        ],
        part_of: one_part_each(5),
        blocks: Vec::new(),
        options: GhostOptions {
            wrong_order_reflections: true,
            ..options(8.0, Field::angle_y(1.0))
        },
        branches: 200_000,
    };
    let outcome = compare("transmission grating", &case);
    check(&outcome, 247);
    assert_eq!(outcome.rounds.0, 0);
}

#[test]
fn a_reflection_grating_between_two_lenses() {
    // A small spectrograph: the grating turns the light by about 40 degrees.
    let mut system = build([
        Row::new(150.0, 5.0).index(1.5168).semi_diameter(9.0).stop(),
        Row::new(-150.0, 40.0).semi_diameter(9.0),
        Row::new(0.0, 45.0)
            .mirror()
            .semi_diameter(20.0)
            .tilt_deg(Vec3::new(0.0, 20.0, 0.0)),
        Row::new(90.0, 5.0).index(1.6).semi_diameter(14.0),
        Row::new(-90.0, 40.0).semi_diameter(14.0),
        Row::new(0.0, 0.0).image().semi_diameter(30.0),
    ]);
    let shares = [(-1, 0.08), (0, 0.7), (1, 0.1)];
    system.surfaces[2].surface.interaction = Arc::new(grating(Side::Reflect, 0, &shares, 4.0e-3));
    let part = |row, front, back| Part { row, front, back };
    let case = Case {
        system,
        parts: vec![
            part(0, 1.0, 1.5168),
            part(1, 1.5168, 1.0),
            part(2, 1.0, 1.0),
            part(3, 1.0, 1.6),
            part(4, 1.6, 1.0),
        ],
        part_of: one_part_each(5),
        blocks: Vec::new(),
        options: GhostOptions {
            wrong_order_reflections: true,
            ..options(7.0, Field::angle_y(1.0))
        },
        branches: 200_000,
    };
    let outcome = compare("reflection grating", &case);
    check(&outcome, 77);
    assert_eq!(outcome.rounds.0, 0);
}
