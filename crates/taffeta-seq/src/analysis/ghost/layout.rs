//! Which ways light can take through a system with mirrors and gratings.
//!
//! In a straight lens every surface has one neighbour on each side. With a
//! mirror the light may pass the same surface twice, so one side of a surface can
//! face two others: the front of a Mangin mirror faces both the object and the
//! image. [`Layout`] finds the rows that are one physical surface, joins their
//! sides by the gaps the main path runs through, and lists every walk over those
//! gaps from the object to the image.

use std::sync::Arc;

use taffeta_core::Frame;
use taffeta_core::fresnel::{self, Index, Power};
use taffeta_core::interaction::{Context, Diffractive, InteractionKind};
use taffeta_core::material::Material;
use taffeta_core::snell::Side;
use taffeta_core::types::{Hit, Vec3};

use super::route::{GhostRoute, RouteEvent, RouteStep};
use crate::error::{Result, SeqError};
use crate::system::{ResolvedSurface, ResolvedSystem};

/// Distance in mm within which two rows are at the same place.
const SAME_PLACE_MM: f64 = 1e-7;

/// Relative difference of index or reflectance below which two are equal.
const SAME_VALUE: f64 = 1e-9;

/// Half-width in mm over which two unbounded rows are compared.
const UNBOUNDED_MM: f64 = 5.0;

/// Rounding, in mm, in a sum of gaps.
const SLIGHT_MM: f64 = 1e-9;

/// Routes after which the search gives up.
const MAX_ROUTES: usize = 200_000;

/// Surfaces visited after which the search gives up.
const MAX_VISITS: usize = 20_000_000;

/// What a row does to the light, as far as routes care.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Act {
    /// Refracts, and reflects a part that nobody asked for.
    Refract,
    /// Reflects on purpose.
    Mirror,
    /// Diffracts, to the side the grating works on.
    Grating(Side),
    /// An ideal thin lens, which reflects nothing.
    ThinLens,
    /// Lets the light through unchanged.
    Pass,
}

impl Act {
    fn turns_back(self) -> bool {
        matches!(self, Self::Mirror | Self::Grating(Side::Reflect))
    }
}

/// What a gap ends at.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum End {
    Object,
    Image,
    /// A side of a physical surface: 0 is where its first row's `z` is negative.
    Side {
        body: usize,
        side: u8,
    },
}

/// The way between two acting surfaces, with the planes the light passes.
#[derive(Debug, Clone)]
struct Span {
    from: End,
    to: End,
    /// Row at the start; `None` at the object.
    start: Option<usize>,
    /// Row at the end; the image row at the image.
    stop: usize,
    /// Rows passed on the way, in the order the light meets them.
    passes: Vec<usize>,
}

/// The medium in one gap of the prescription.
#[derive(Debug, Clone)]
pub(super) struct Gap {
    pub(super) medium: Arc<dyn Material>,
    /// Its index, at the vertex for a gradient.
    pub(super) index: Index,
    /// The extinction coefficient it loses light with.
    pub(super) extinction: f64,
    /// The frame a gradient is measured in.
    pub(super) frame: Frame,
}

/// How far the search goes.
#[derive(Debug, Clone, Copy)]
pub(super) struct Reach {
    /// Most unintended reflections.
    pub(super) reflections: usize,
    /// Also look at orders up to this one that a grating does not list.
    pub(super) unlisted_orders: u32,
    /// Also combine wrong orders with reflections.
    pub(super) mixed: bool,
    /// Passes over one gap beyond those of the main path.
    pub(super) extra_passes: usize,
}

/// The surfaces of a system and how light gets from one to the next.
pub(super) struct Layout<'a> {
    system: &'a ResolvedSystem,
    wavelength_nm: f64,
    pub(super) image: usize,
    acts: Vec<Act>,
    /// Physical surface of each acting row.
    bodies: Vec<usize>,
    /// Side on which the main path arrives at each row, and the one it leaves on.
    sides: Vec<(u8, u8)>,
    /// `gaps[k]` is in front of row `k` on the main path; `gaps[0]` is the
    /// object's.
    pub(super) gaps: Vec<Gap>,
    /// Rows the light meets on the straight continuation of its ray only,
    /// because the prescription puts them outside the gap they are in.
    pub(super) outside: Vec<bool>,
    spans: Vec<Span>,
}

impl<'a> Layout<'a> {
    pub(super) fn new(system: &'a ResolvedSystem, wavelength_nm: f64) -> Result<Self> {
        let rows = system.surfaces();
        let image = system.image_index().ok_or(SeqError::NoSurfaces)?;
        if !rows[image].role.is_image() && rows[image].kind() != InteractionKind::PassThrough {
            return Err(SeqError::surface(
                image,
                "a ghost analysis needs an image surface after the last optical surface",
            ));
        }
        let mut gaps = vec![Gap {
            medium: Arc::clone(system.object()),
            index: system.object().nk(wavelength_nm),
            extinction: system.host_extinction(system.object(), wavelength_nm),
            frame: *system.object_frame(),
        }];
        let mut acts = Vec::with_capacity(image);
        for (k, row) in rows.iter().enumerate().take(image) {
            // The light stays in the medium it came from, whatever the row says,
            // unless that is a gradient, whose profile starts again at the mirror.
            let stays = row.is_reflective() && row.medium_after.gradient().is_none();
            let medium = if stays { &gaps[k].medium } else { &row.medium_after };
            let gap = Gap {
                medium: Arc::clone(medium),
                index: medium.nk(wavelength_nm),
                extinction: system.host_extinction(medium, wavelength_nm),
                frame: *row.frame(),
            };
            crate::polarized::check_indices(gaps[k].index, gap.index)?;
            acts.push(act(k, row, &gaps[k], &gap)?);
            gaps.push(gap);
        }
        let mut layout = Self {
            system,
            wavelength_nm,
            image,
            acts,
            bodies: Vec::new(),
            sides: Vec::new(),
            gaps,
            outside: vec![false; image],
            spans: Vec::new(),
        };
        layout.find_bodies()?;
        layout.find_spans()?;
        Ok(layout)
    }

    pub(super) fn system(&self) -> &'a ResolvedSystem {
        self.system
    }

    pub(super) fn wavelength_nm(&self) -> f64 {
        self.wavelength_nm
    }

    /// Rows after which the light runs through a gradient medium.
    pub(super) fn gradient_gaps(&self) -> Vec<usize> {
        (0..self.image)
            .filter(|&k| self.gaps[k + 1].medium.gradient().is_some())
            .collect()
    }

    /// The gap a step arrives through, as an index into [`Self::gaps`].
    pub(super) fn arrival_gap(step: &RouteStep) -> usize {
        step.surface + usize::from(step.backward)
    }

    /// The gap on the other side of a step's surface.
    pub(super) fn far_gap(step: &RouteStep) -> usize {
        step.surface + usize::from(!step.backward)
    }

    fn grating(&self, k: usize) -> Option<&Diffractive> {
        self.system.surfaces()[k].surface.interaction.diffractive()
    }

    /// Finds the rows that are the same physical surface, and the sides the main
    /// path uses.
    fn find_bodies(&mut self) -> Result<()> {
        let rows = self.system.surfaces();
        for k in 0..self.image {
            let mut body = k;
            // Light needs a mirror to come back to a surface it has left.
            let mut turned = false;
            // A row at the same place that does something else to the light.
            let mut other = None;
            for earlier in (0..k).rev() {
                let acting = self.acts[earlier] != Act::Pass && self.acts[k] != Act::Pass;
                if acting && turned && same_place(&rows[earlier], &rows[k]) {
                    if self.acts[earlier] != self.acts[k] {
                        other = other.or(Some(earlier));
                    } else if self.is_same_surface(earlier, k)? {
                        body = self.bodies[earlier];
                        break;
                    }
                }
                turned |= self.acts[earlier].turns_back();
            }
            if let Some(other) = other.filter(|_| body == k) {
                return Err(SeqError::surface(
                    k,
                    format!(
                        "this row and row {other} are one surface that lets the light through on one pass and turns \
                         it on another; which of the two is intended is not known, so its ghosts are not supported"
                    ),
                ));
            }
            self.bodies.push(body);
            // The light runs along the row's own +z unless the row is reversed.
            let along = rows[k].direction_sign() * alignment(&rows[body], &rows[k]);
            let arrives = u8::from(along < 0.0);
            let leaves = if self.acts[k].turns_back() {
                arrives
            } else {
                1 - arrives
            };
            self.sides.push((arrives, leaves));
        }
        Ok(())
    }

    /// Whether two rows at the same place are one surface.
    ///
    /// Two rows with other media are two surfaces that touch.
    fn is_same_surface(&self, a: usize, b: usize) -> Result<bool> {
        let rows = self.system.surfaces();
        let flipped = alignment(&rows[a], &rows[b]) < 0.0;
        // Media in front of and behind the row, seen along its own z.
        let media = |k: usize| {
            let (front, back) = (self.gaps[k].index, self.gaps[k + 1].index);
            if rows[k].reversed { (back, front) } else { (front, back) }
        };
        let (a_media, mut b_media) = (media(a), media(b));
        if flipped {
            b_media = (b_media.1, b_media.0);
        }
        let same = |x: Index, y: Index| (x - y).norm() <= SAME_VALUE;
        if !(same(a_media.0, b_media.0) && same(a_media.1, b_media.1)) {
            return Ok(false);
        }
        let refuse = |what: &str| {
            Err(SeqError::surface(
                b,
                format!("this row and row {a} are one physical surface, but {what}"),
            ))
        };
        if let (Some(one), Some(two)) = (self.grating(a), self.grating(b)) {
            if !same_lines(&rows[a], one, &rows[b], two, self.wavelength_nm) {
                return refuse("their grating lines differ");
            }
            return Ok(true);
        }
        if self.acts[a] == Act::ThinLens {
            return Ok(true);
        }
        for from_behind in [false, true] {
            let (n1, n2) = if from_behind { (a_media.1, a_media.0) } else { a_media };
            // A mirror is only ever met from the side it is used on.
            let used = if rows[a].reversed { from_behind } else { !from_behind };
            if self.acts[a] == Act::Mirror && !used {
                continue;
            }
            for cos_i in [1.0, 0.9, 0.7] {
                let one = self.response(a, cos_i, n1, n2, !from_behind)?;
                let two = self.response(b, cos_i, n1, n2, from_behind == flipped)?;
                let near = |x: f64, y: f64| (x - y).abs() <= SAME_VALUE;
                if !(near(one.rs, two.rs) && near(one.rp, two.rp) && near(one.ts, two.ts) && near(one.tp, two.tp)) {
                    return refuse("their coatings differ; a surface has one coating on every pass");
                }
            }
        }
        Ok(true)
    }

    /// Powers of a row's coating, or of the bare surface.
    fn response(&self, k: usize, cos_i: f64, n1: Index, n2: Index, front_face: bool) -> Result<Power> {
        let surface = &self.system.surfaces()[k].surface;
        match surface.interaction.coating().or(surface.coating.as_deref()) {
            Some(coating) => coating
                .try_response(cos_i, self.wavelength_nm, n1, n2, front_face)
                .map_err(|error| SeqError::surface(k, format!("ghost coating response failed: {error}"))),
            None => Ok(fresnel::power(n1.re, n2, cos_i)),
        }
    }

    /// Cuts the main path at the acting surfaces.
    fn find_spans(&mut self) -> Result<()> {
        let rows = self.system.surfaces();
        let mut start: Option<usize> = None;
        let mut pending: Vec<usize> = Vec::new();
        for k in 0..=self.image {
            if k < self.image && self.acts[k] == Act::Pass {
                pending.push(k);
                continue;
            }
            // Where each passed row lies along the light, from the end backwards.
            let mut to_end = 0.0;
            let mut placed = Vec::with_capacity(pending.len());
            for &row in pending.iter().rev() {
                to_end += rows[row].light_distance_mm;
                placed.push((to_end, row));
            }
            let length = start.map_or(f64::INFINITY, |row| to_end + rows[row].light_distance_mm);
            if length < -SLIGHT_MM {
                return Err(SeqError::surface(
                    k,
                    "this surface lies in front of the one before it along the light, so the order in which a ghost \
                     meets the two is not known; only stops and reference planes may have a negative gap",
                ));
            }
            for &(to_end, row) in &placed {
                self.outside[row] = to_end < -SLIGHT_MM || to_end > length + SLIGHT_MM;
            }
            // By falling distance to the end; rows at one place keep their order.
            placed.reverse();
            placed.sort_by(|a, b| b.0.total_cmp(&a.0));
            let from = start.map_or(End::Object, |row| End::Side {
                body: self.bodies[row],
                side: self.sides[row].1,
            });
            let to = if k == self.image {
                End::Image
            } else {
                End::Side {
                    body: self.bodies[k],
                    side: self.sides[k].0,
                }
            };
            self.spans.push(Span {
                from,
                to,
                start,
                stop: k,
                passes: placed.into_iter().map(|(_, row)| row).collect(),
            });
            pending.clear();
            start = Some(k);
        }
        Ok(())
    }

    /// The main path, as a route.
    pub(super) fn main_steps(&self) -> Vec<RouteStep> {
        let step = |surface, event| RouteStep {
            surface,
            event,
            backward: false,
        };
        let mut steps = Vec::new();
        for span in &self.spans {
            steps.extend(span.passes.iter().map(|&row| step(row, RouteEvent::Pass)));
            let event = match self.acts.get(span.stop) {
                None => RouteEvent::Arrive,
                Some(Act::Mirror) => RouteEvent::Mirror,
                Some(Act::Grating(_)) => RouteEvent::Diffract {
                    order: self.grating(span.stop).map_or(0, |g| g.design_order),
                    wrong: false,
                    known: true,
                },
                Some(_) => RouteEvent::Transmit,
            };
            steps.push(step(span.stop, event));
        }
        steps
    }

    /// Whether `step` is something its row can do.
    pub(super) fn allows(&self, step: &RouteStep) -> bool {
        match self.acts.get(step.surface) {
            None => step.surface == self.image && step.event == RouteEvent::Arrive,
            Some(Act::Pass) => step.event == RouteEvent::Pass,
            Some(Act::Refract) => matches!(step.event, RouteEvent::Transmit | RouteEvent::Reflect),
            Some(Act::ThinLens) => step.event == RouteEvent::Transmit,
            Some(Act::Mirror) => step.event == RouteEvent::Mirror,
            Some(Act::Grating(_)) => matches!(step.event, RouteEvent::Diffract { .. }),
        }
    }

    /// Every route to the image other than the main path.
    pub(super) fn routes(&self, reach: Reach) -> Result<Vec<GhostRoute>> {
        let mut search = Search {
            layout: self,
            reach,
            steps: Vec::new(),
            used: Vec::new(),
            visits: 0,
            found: Vec::new(),
        };
        search.travel(0, true, Walk::default())?;
        Ok(search.found)
    }

    /// How often the main path runs from one end to the other.
    fn main_passes(&self, from: End, to: End) -> usize {
        self.spans.iter().filter(|s| s.from == from && s.to == to).count()
    }

    /// The orders to follow at grating `k`: the order, whether it is wrong, and
    /// whether the grating knows its efficiency.
    fn orders(&self, k: usize, reach: Reach) -> Vec<(i32, bool, bool)> {
        let Some(grating) = self.grating(k) else {
            return Vec::new();
        };
        let design = grating.design_order;
        let modelled = grating.efficiency.is_some();
        let mut orders = vec![(design, false, true)];
        for &order in &grating.orders {
            if orders.iter().all(|o| o.0 != order) {
                orders.push((order, true, modelled));
            }
        }
        let limit = i32::try_from(reach.unlisted_orders).unwrap_or(i32::MAX);
        // Without a limit not even order 0 is added.
        for order in (-limit..=limit).filter(|_| limit > 0) {
            if orders.iter().all(|o| o.0 != order) {
                orders.push((order, true, self.has_efficiency(k, grating, order)));
            }
        }
        orders
    }

    /// Whether the grating's model gives an order it does not list any light at
    /// normal incidence.
    fn has_efficiency(&self, k: usize, grating: &Diffractive, order: i32) -> bool {
        let hit = Hit {
            t: 0.0,
            point: Vec3::zeros(),
            normal: -Vec3::z(),
            front_face: true,
        };
        let context = Context::new(
            Vec3::z(),
            &hit,
            self.gaps[k].index,
            self.gaps[k + 1].index,
            self.wavelength_nm,
            None,
        );
        grating
            .efficiency
            .as_ref()
            .is_some_and(|model| model.efficiency(order, grating.side, &context) > 0.0)
    }
}

/// What a walk has done so far.
#[derive(Debug, Clone, Copy)]
struct Walk {
    reflections: usize,
    wrong_orders: usize,
    is_main: bool,
    /// Where in [`Search::used`] the light last left the way of the mirrors.
    since: usize,
}

impl Default for Walk {
    fn default() -> Self {
        Self {
            reflections: 0,
            wrong_orders: 0,
            is_main: true,
            since: 0,
        }
    }
}

/// The depth-first search over the gaps.
struct Search<'l, 'a> {
    layout: &'l Layout<'a>,
    reach: Reach,
    steps: Vec<RouteStep>,
    used: Vec<(End, End)>,
    visits: usize,
    found: Vec<GhostRoute>,
}

impl Search<'_, '_> {
    /// Runs along span `at`, and on from its end.
    fn travel(&mut self, at: usize, forward: bool, walk: Walk) -> Result<()> {
        let layout = self.layout;
        let span = &layout.spans[at];
        let (from, to) = if forward {
            (span.from, span.to)
        } else {
            (span.to, span.from)
        };
        self.visits += 1;
        if self.visits > MAX_VISITS || self.found.len() > MAX_ROUTES {
            return Err(SeqError::Analysis(format!(
                "the system has more than {MAX_ROUTES} ghost paths, or too many to search; ask for no fourth order, \
                 fewer grating orders or no reflections combined with wrong orders"
            )));
        }
        // Two mirrors that face each other could keep the light forever. Between
        // two unintended reflections it takes no way more often than the main
        // path does, or as much more as was asked for.
        let taken = self.used[walk.since..].iter().filter(|&&u| u == (from, to)).count();
        if to == End::Object || taken >= layout.main_passes(from, to).max(1) + self.reach.extra_passes {
            return Ok(());
        }
        let before = self.steps.len();
        self.used.push((from, to));
        let mut pass = |row: usize| {
            // A row outside its gap only stands for the pupil on the way it was
            // written for.
            if forward || !layout.outside[row] {
                self.steps.push(RouteStep {
                    surface: row,
                    event: RouteEvent::Pass,
                    backward: !forward,
                });
            }
        };
        if forward {
            span.passes.iter().copied().for_each(&mut pass);
        } else {
            span.passes.iter().rev().copied().for_each(&mut pass);
        }
        let outcome = self.arrive(at, forward, walk);
        self.steps.truncate(before);
        self.used.pop();
        outcome
    }

    /// Lets the light act on the surface at the end of span `at`.
    fn arrive(&mut self, at: usize, forward: bool, walk: Walk) -> Result<()> {
        let layout = self.layout;
        let span = &layout.spans[at];
        if forward && span.to == End::Image {
            if !walk.is_main {
                let mut steps = self.steps.clone();
                steps.push(RouteStep {
                    surface: span.stop,
                    event: RouteEvent::Arrive,
                    backward: false,
                });
                self.found.push(GhostRoute::new(steps));
            }
            return Ok(());
        }
        let (row, side) = match (forward, span.start) {
            (true, _) => (span.stop, layout.sides[span.stop].0),
            (false, Some(row)) => (row, layout.sides[row].1),
            (false, None) => return Ok(()),
        };
        // Straight on along the prescription, in the sense the light has.
        let onward = if forward {
            (at + 1, true)
        } else {
            (at.wrapping_sub(1), false)
        };
        match layout.acts[row] {
            Act::Pass => Ok(()),
            Act::Refract => {
                self.leave(row, 1 - side, onward, RouteEvent::Transmit, forward, walk)?;
                let allowed = walk.reflections < self.reach.reflections && (self.reach.mixed || walk.wrong_orders == 0);
                if !allowed {
                    return Ok(());
                }
                let walk = Walk {
                    reflections: walk.reflections + 1,
                    is_main: false,
                    since: self.used.len(),
                    ..walk
                };
                self.leave(row, side, (at, !forward), RouteEvent::Reflect, forward, walk)
            }
            Act::ThinLens => self.leave(row, 1 - side, onward, RouteEvent::Transmit, forward, walk),
            Act::Mirror => self.leave(row, side, onward, RouteEvent::Mirror, forward, walk),
            Act::Grating(kind) => {
                let exit = if kind == Side::Reflect { side } else { 1 - side };
                for (order, wrong, known) in layout.orders(row, self.reach) {
                    if wrong && walk.reflections > 0 && !self.reach.mixed {
                        continue;
                    }
                    let event = RouteEvent::Diffract { order, wrong, known };
                    let walk = Walk {
                        wrong_orders: walk.wrong_orders + usize::from(wrong),
                        is_main: walk.is_main && !wrong,
                        ..walk
                    };
                    self.leave(row, exit, onward, event, forward, walk)?;
                }
                Ok(())
            }
        }
    }

    /// Leaves `row` on side `exit` toward everything that side faces.
    fn leave(
        &mut self,
        row: usize,
        exit: u8,
        onward: (usize, bool),
        event: RouteEvent,
        forward: bool,
        walk: Walk,
    ) -> Result<()> {
        let layout = self.layout;
        let from = End::Side {
            body: layout.bodies[row],
            side: exit,
        };
        let end_of = |(at, ahead): (usize, bool)| {
            if ahead {
                layout.spans[at].to
            } else {
                layout.spans[at].from
            }
        };
        let mut ways = vec![onward];
        for at in 0..layout.spans.len() {
            let span = &layout.spans[at];
            for (starts, ahead) in [(span.from, true), (span.to, false)] {
                if starts != from {
                    continue;
                }
                let way = (at, ahead);
                // The same gap written twice: straight on first, then whichever
                // names more of the planes in it.
                match ways.iter().position(|&w| end_of(w) == end_of(way)) {
                    None => ways.push(way),
                    Some(0) => {}
                    Some(known) => {
                        if span.passes.len() > layout.spans[ways[known].0].passes.len() {
                            ways[known] = way;
                        }
                    }
                }
            }
        }
        self.steps.push(RouteStep {
            surface: row,
            event,
            backward: !forward,
        });
        let mut outcome = Ok(());
        for way in ways {
            let walk = Walk {
                is_main: walk.is_main && way == onward,
                ..walk
            };
            outcome = self.travel(way.0, way.1, walk);
            if outcome.is_err() {
                break;
            }
        }
        self.steps.pop();
        outcome
    }
}

/// What row `k` does, or why its ghosts cannot be followed.
fn act(k: usize, row: &ResolvedSurface, before: &Gap, after: &Gap) -> Result<Act> {
    let surface = &row.surface;
    let coated = surface.interaction.coating().is_some() || surface.coating.is_some();
    match row.kind() {
        InteractionKind::PassThrough => Ok(Act::Pass),
        // A stop written as a surface between two equal media reflects nothing.
        InteractionKind::Refract
            if !coated
                && before.index == after.index
                && before.medium.gradient().is_none()
                && after.medium.gradient().is_none() =>
        {
            Ok(Act::Pass)
        }
        InteractionKind::Refract => Ok(Act::Refract),
        InteractionKind::Reflect => Ok(Act::Mirror),
        InteractionKind::ThinLens => Ok(Act::ThinLens),
        InteractionKind::Diffract => match surface.interaction.diffractive() {
            Some(grating) if grating.guided_order0 => Err(SeqError::surface(
                k,
                "ghosts at a grating with a guided order 0 are not supported",
            )),
            Some(grating) => Ok(Act::Grating(grating.side)),
            None => Err(SeqError::surface(
                k,
                "ghosts at a diffractive surface without a prescription are not supported",
            )),
        },
        kind @ (InteractionKind::Absorb | InteractionKind::Composite) => Err(SeqError::surface(
            k,
            format!("ghosts at a surface of kind {kind:?} are not supported"),
        )),
    }
}

/// `+1` when two rows' axes point the same way, `−1` when they oppose.
fn alignment(a: &ResolvedSurface, b: &ResolvedSurface) -> f64 {
    if a.frame().axis().dot(&b.frame().axis()) < 0.0 {
        -1.0
    } else {
        1.0
    }
}

/// Points spread over the part of the plane both rows cover.
fn probes(a: &ResolvedSurface, b: &ResolvedSurface) -> impl Iterator<Item = (f64, f64)> {
    let reach = [a, b]
        .iter()
        .filter_map(|row| row.semi_diameter_mm())
        .fold(f64::INFINITY, f64::min);
    let reach = if reach.is_finite() { reach } else { UNBOUNDED_MM };
    std::iter::once((0.0, 0.0)).chain([0.5, 1.0].into_iter().flat_map(move |part| {
        (0..6).map(move |i| {
            let (sin, cos) = (f64::from(i) * 1.1 + 0.2).sin_cos();
            (part * reach * cos, part * reach * sin)
        })
    }))
}

/// Whether two rows are the same shape at the same place.
fn same_place(a: &ResolvedSurface, b: &ResolvedSurface) -> bool {
    if (a.vertex() - b.vertex()).norm() > SAME_PLACE_MM {
        return false;
    }
    probes(a, b).all(|(x, y)| {
        let Some(z) = a.surface.geometry.sag(x, y) else {
            return true;
        };
        let point = b.frame().to_local_point(a.frame().to_global_point(Vec3::new(x, y, z)));
        let sag = b.surface.geometry.sag(point.x, point.y);
        sag.is_none_or(|sag| (sag - point.z).abs() <= SAME_PLACE_MM)
    })
}

/// Whether two rows at the same place carry the same grating lines.
fn same_lines(
    a: &ResolvedSurface,
    one: &Diffractive,
    b: &ResolvedSurface,
    two: &Diffractive,
    wavelength_nm: f64,
) -> bool {
    probes(a, b).all(|(x, y)| {
        let at = b
            .frame()
            .to_local_point(a.frame().to_global_point(Vec3::new(x, y, 0.0)));
        let first = a
            .frame()
            .to_global_direction(one.phase.phase_gradient(x, y, wavelength_nm));
        let second = b
            .frame()
            .to_global_direction(two.phase.phase_gradient(at.x, at.y, wavelength_nm));
        // Counting the orders the other way round is the same grating.
        let slight = SAME_VALUE.max(1e-6 * first.norm());
        (first - second).norm() <= slight || (first + second).norm() <= slight
    })
}
