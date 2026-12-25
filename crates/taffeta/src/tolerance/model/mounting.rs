//! Mounting errors: parts, cells and joints that sit wrongly as a whole.
//!
//! Every callout about mounting belongs to a [`Body`]: the rows that move
//! together and the datum the motion is measured from. A motion is, in the
//! axes of the datum,
//!
//! ```text
//! E = slide along the axis · decenter · tilt about the moved datum · roll
//! ```
//!
//! with the roll applied first. A row that belongs to several bodies gets the
//! product of their motions, the outermost body last: a cell over the cell or
//! part inside it, a part over the part cemented to it. So the error of a part
//! is measured inside its cell, and the error of the cell carries it along.

use std::collections::{BTreeMap, BTreeSet};

use taffeta_core::InteractionKind;
use taffeta_core::aperture::ApertureShape;
use taffeta_core::frame::{CoordinateBreak, Frame};
use taffeta_core::types::Vec3;
use taffeta_io::document::{
    AssemblyDocument, Centering, Datum, FrameSpec, InstanceTolerances, InterfaceKind, InterfaceSpec,
    InterfaceTolerances, PlusMinus, RelationKind, SurfaceAddress, validate_assembly,
};
use taffeta_seq::SequentialSystem;

use super::{
    Draw, Effect, Reader, ToleranceFinding, ToleranceFindingKind, ToleranceKind, ToleranceModel, axis_tilt_deg,
};
use crate::{Error, Result, spec};

/// How far a surface may lie from where its part puts it before the parts and
/// the traced rows are taken to disagree, in mm.
const AGREEMENT_MM: f64 = 1e-6;
/// Below this an axis counts as being at right angles to the root z axis.
const SIDEWAYS: f64 = 1e-9;

/// Which motion of a body a tolerance drives.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum MountError {
    /// Lean of the axis about the datum, in arcminutes along x and y.
    Tilt,
    /// Shift across the axis, in mm along x and y.
    Decenter,
    /// Slide along the axis in mm.
    Axial,
    /// Turn about the axis in arcminutes.
    Roll,
}

/// Rows that move as one rigid body.
#[derive(Debug, Clone, PartialEq)]
struct Body {
    /// The datum point and axes, in the system's global frame.
    datum: Frame,
    /// The row the datum belongs to. It follows that row when a thickness in
    /// front changes; a datum without one stays.
    anchor: Option<usize>,
    /// The direction of a positive slide.
    along: Vec3,
    /// Rows that take every motion.
    rows: Vec<usize>,
    /// Rows that only slide along, because they are placed on this body.
    followers: Vec<usize>,
}

/// The errors of one body in one build.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(super) struct BodyErrors {
    tilt_arcmin: [f64; 2],
    decenter_mm: [f64; 2],
    slide_mm: f64,
    roll_arcmin: f64,
}

impl BodyErrors {
    pub(super) fn add(&mut self, error: MountError, own: &[f64]) {
        match error {
            MountError::Tilt => (0..2).for_each(|axis| self.tilt_arcmin[axis] += own[axis]),
            MountError::Decenter => (0..2).for_each(|axis| self.decenter_mm[axis] += own[axis]),
            MountError::Axial => self.slide_mm += own[0],
            MountError::Roll => self.roll_arcmin += own[0],
        }
    }
}

/// The bodies of an assembly, the outermost first.
#[derive(Debug, Clone, Default, PartialEq)]
pub(super) struct Mounting {
    bodies: Vec<Body>,
    /// The direction the gap after each row runs in.
    gap_axes: Vec<Vec3>,
}

impl Mounting {
    pub(super) fn bodies(&self) -> usize {
        self.bodies.len()
    }

    /// The rigid motion of every row that moves, for the errors of each body.
    /// `gaps_mm` are the changes of the gaps in the same build.
    pub(super) fn motions(&self, errors: &[BodyErrors], gaps_mm: &[f64]) -> Result<BTreeMap<usize, Frame>> {
        let mut motions: BTreeMap<usize, Frame> = BTreeMap::new();
        // Innermost first, so that every further body is applied on top.
        for (body, errors) in self.bodies.iter().zip(errors).rev() {
            if *errors == BodyErrors::default() {
                continue;
            }
            let slide = Frame::translation(body.along * errors.slide_mm)?;
            let turns = BodyErrors {
                slide_mm: 0.0,
                ..*errors
            } != BodyErrors::default();
            let motion = if turns {
                let travel: Vec3 = body.anchor.map_or_else(Vec3::zeros, |anchor| {
                    self.gap_axes[..anchor]
                        .iter()
                        .zip(gaps_mm)
                        .map(|(axis, gap)| axis * *gap)
                        .sum()
                });
                let datum = Frame::translation(travel)?.then(&body.datum);
                let [x, y] = errors.decenter_mm;
                let step = CoordinateBreak::new(Vec3::new(x, y, 0.0), axis_tilt_deg(errors.tilt_arcmin)).to_frame()?;
                let roll = Frame::from_tilts_deg(Vec3::zeros(), 0.0, 0.0, errors.roll_arcmin / 60.0)?;
                slide.then(&datum).then(&step).then(&roll).then(&datum.inverse())
            } else {
                slide
            };
            for (rows, motion) in [(&body.rows, motion), (&body.followers, slide)] {
                for &row in rows {
                    let inner = motions.get(&row).copied();
                    motions.insert(row, inner.map_or(motion, |inner| motion.then(&inner)));
                }
            }
        }
        Ok(motions)
    }
}

/// The assembly a [`Reader`] works on and where its parts are.
pub(super) struct Site<'a> {
    pub(super) assembly: &'a AssemblyDocument,
    pub(super) placements: BTreeMap<String, FrameSpec>,
}

/// Where a body stands in the order of motions. Smaller is further out.
type Level = (u8, isize, u8);

/// The bodies found so far. A tolerance refers to one by its place here until
/// they are sorted.
#[derive(Default)]
struct Found {
    bodies: Vec<(Level, Body)>,
}

impl Found {
    fn add(&mut self, level: Level, body: Body) -> usize {
        self.bodies.push((level, body));
        self.bodies.len() - 1
    }
}

/// A joint that makes two parts one solid.
struct Joint {
    index: usize,
    parts: [usize; 2],
    faces: [usize; 2],
}

/// The side of a joint that is measured against the other.
struct Carried {
    /// The part and face on the far side of the joint.
    part: usize,
    face: usize,
    /// The part and face it is joined to.
    to: (usize, usize),
    /// Every part that hangs on the joint.
    beyond: BTreeSet<usize>,
}

/// The parts of an assembly, how they are placed and how they hang together.
struct Layout {
    /// The assembly's root origin in the system's global frame.
    root: Vec3,
    /// The frame of each part in the system's global frame.
    frames: Vec<Frame>,
    /// The part each part is placed on by contact, if any.
    rests_on: Vec<Option<usize>>,
    joints: Vec<Joint>,
    /// The solid each part belongs to, named by its carrier: the member whose
    /// mounting moves the whole solid.
    carrier: Vec<usize>,
}

impl Layout {
    fn solid(&self, part: usize) -> BTreeSet<usize> {
        (0..self.carrier.len())
            .filter(|&other| self.carrier[other] == self.carrier[part])
            .collect()
    }

    /// The parts that a slide of `moved` takes along: those placed on it by
    /// contact, what is cemented to them, and so on.
    fn followers(&self, moved: &BTreeSet<usize>) -> BTreeSet<usize> {
        let own: BTreeSet<usize> = moved.iter().map(|&part| self.carrier[part]).collect();
        let mut followers = BTreeSet::new();
        loop {
            let more: BTreeSet<usize> = (0..self.frames.len())
                .filter(|part| !moved.contains(part) && !followers.contains(part))
                .filter(|&part| !own.contains(&self.carrier[part]))
                .filter(|&part| self.rests_on[part].is_some_and(|on| moved.contains(&on) || followers.contains(&on)))
                .flat_map(|part| self.solid(part))
                .collect();
            if more.is_empty() {
                return followers;
            }
            followers.extend(more);
        }
    }

    /// How many contacts lie between a part's solid and one that is placed by
    /// its own frame.
    fn contacts(&self, part: usize) -> isize {
        let mut depth = 0;
        let mut at = self.carrier[part];
        while let Some(on) = self.rests_on[at] {
            at = self.carrier[on];
            depth += 1;
            if depth > self.frames.len() as isize {
                break;
            }
        }
        depth
    }

    /// The parts still connected to `from` when one joint is left out.
    fn reach(&self, from: usize, without: usize) -> BTreeSet<usize> {
        let mut reached = BTreeSet::from([from]);
        let mut open = vec![from];
        while let Some(part) = open.pop() {
            for joint in self.joints.iter().filter(|joint| joint.index != without) {
                for [here, there] in [joint.parts, [joint.parts[1], joint.parts[0]]] {
                    if here == part && reached.insert(there) {
                        open.push(there);
                    }
                }
            }
        }
        reached
    }

    /// What hangs on a joint, or `None` when the parts stay connected without it.
    fn carried(&self, joint: &Joint) -> Option<Carried> {
        let inside = self.reach(self.carrier[joint.parts[0]], joint.index);
        let far = joint.parts.iter().position(|part| !inside.contains(part))?;
        let part = joint.parts[far];
        Some(Carried {
            part,
            face: joint.faces[far],
            to: (joint.parts[1 - far], joint.faces[1 - far]),
            beyond: self.solid(part).difference(&inside).copied().collect(),
        })
    }

    /// The joint that holds a part which is not the carrier of its solid.
    fn held_by(&self, part: usize) -> Option<(usize, Carried)> {
        self.joints.iter().find_map(|joint| {
            let carried = self.carried(joint)?;
            (carried.part == part).then_some((joint.index, carried))
        })
    }
}

/// The axis of a frame, turned towards the root's z.
fn forward(frame: &Frame) -> Vec3 {
    let axis = frame.axis();
    if axis.z < -SIDEWAYS { -axis } else { axis }
}

/// Whether anything in the document needs the parts of the assembly as bodies.
fn states_mounting(assembly: &AssemblyDocument) -> bool {
    let stated = |tolerances: &Option<InstanceTolerances>| {
        tolerances
            .as_ref()
            .is_some_and(|t| t.centering.is_some() || t.axial_mm.is_some() || t.roll_arcmin.is_some())
    };
    assembly.instances.iter().any(|instance| stated(&instance.tolerances))
        || assembly.groups.iter().any(|group| stated(&group.tolerances))
        || assembly.interfaces.iter().any(|interface| {
            interface
                .tolerances
                .as_ref()
                .is_some_and(|t| t.cement_wedge_arcmin.is_some() || t.bond_thickness_mm.is_some())
        })
}

/// Refuses an assembly whose groups do not hold together.
pub(super) fn check_groups(assembly: &AssemblyDocument) -> Result<()> {
    if assembly.groups.is_empty() {
        return Ok(());
    }
    match validate_assembly(assembly)
        .into_iter()
        .find(|found| ["E048", "E049", "E050"].contains(&found.code))
    {
        Some(found) => Err(Error::InvalidParameter(format!(
            "{} at {}: {}",
            found.code, found.path, found.message
        ))),
        None => Ok(()),
    }
}

impl Reader<'_> {
    /// Reports the mounting callouts instead of sampling them.
    pub(super) fn report_mounting(&mut self, assembly: &AssemblyDocument) {
        const MOUNT: &str = "how a part sits in its mount is not sampled, only how the part is made";
        const JOINT: &str = "how two parts are joined is not sampled, only how each is made";
        let mut stated: Vec<(String, &str)> = Vec::new();
        let instances = assembly
            .instances
            .iter()
            .map(|instance| (format!("instances[{}]", instance.id), &instance.tolerances));
        let groups = assembly
            .groups
            .iter()
            .map(|group| (format!("groups[{}]", group.id), &group.tolerances));
        let mut list = |path: String, tolerances: &Option<InstanceTolerances>| {
            let Some(InstanceTolerances {
                centering,
                axial_mm,
                roll_arcmin,
                pivot_mm: _,
            }) = tolerances
            else {
                return;
            };
            for (is_stated, name) in [
                (centering.is_some(), "centering"),
                (axial_mm.is_some(), "axial_mm"),
                (roll_arcmin.is_some(), "roll_arcmin"),
            ] {
                if is_stated {
                    stated.push((format!("{path}.tolerances.{name}"), MOUNT));
                }
            }
        };
        instances.for_each(|(path, tolerances)| list(path, tolerances));
        groups.for_each(|(path, tolerances)| list(path, tolerances));
        for (index, interface) in assembly.interfaces.iter().enumerate() {
            let Some(InterfaceTolerances {
                cement_wedge_arcmin,
                bond_thickness_mm,
            }) = &interface.tolerances
            else {
                continue;
            };
            for (is_stated, name) in [
                (cement_wedge_arcmin.is_some(), "cement_wedge_arcmin"),
                (bond_thickness_mm.is_some(), "bond_thickness_mm"),
            ] {
                if is_stated {
                    stated.push((format!("interfaces[{index}].tolerances.{name}"), JOINT));
                }
            }
        }
        for (path, detail) in stated {
            self.find(ToleranceFindingKind::NotMapped, path, detail);
        }
    }

    /// Reads the mounting callouts of an assembly. They come after every
    /// tolerance of the parts, so they never change what those are drawn from.
    pub(super) fn mounting(&mut self, site: &Site<'_>) -> Result<Mounting> {
        let assembly = site.assembly;
        if !states_mounting(assembly) {
            return Ok(Mounting::default());
        }
        let layout = self.layout(site)?;
        let mut found = Found::default();
        for part in 0..assembly.instances.len() {
            self.instance(assembly, &layout, part, &mut found)?;
        }
        for (index, interface) in assembly.interfaces.iter().enumerate() {
            self.joint(&layout, index, interface, &mut found)?;
        }
        for group in 0..assembly.groups.len() {
            self.group(assembly, &layout, group, &mut found)?;
        }

        // Outermost first; the tolerances follow their body to its new place.
        let mut order: Vec<usize> = (0..found.bodies.len()).collect();
        order.sort_by_key(|&body| found.bodies[body].0);
        let mut place = vec![0; order.len()];
        for (new, &old) in order.iter().enumerate() {
            place[old] = new;
        }
        for tolerance in &mut self.tolerances {
            if let Effect::Mount { body, .. } = &mut tolerance.effect {
                *body = place[*body];
            }
        }
        Ok(Mounting {
            bodies: order.iter().map(|&body| found.bodies[body].1.clone()).collect(),
            gap_axes: gap_axes(&self.nominal)?,
        })
    }

    /// Finds where the parts are in the traced system, and which hang together.
    fn layout(&self, site: &Site<'_>) -> Result<Layout> {
        let assembly = site.assembly;
        let part_of = |id: &str| assembly.instances.iter().position(|instance| instance.id == id);
        let mut frames = Vec::with_capacity(assembly.instances.len());
        for instance in &assembly.instances {
            let placed = site.placements.get(&instance.id).ok_or_else(|| {
                Error::InvalidParameter(format!("instance `{}` has no place in the assembly", instance.id))
            })?;
            frames.push(spec::frame_of(placed)?);
        }

        // The system starts at the first vertex the light meets, not at the
        // assembly's root, so the two differ by a shift along z.
        let rows = self.nominal.frames()?;
        let mut offset = None;
        for (row, face) in self.faces.iter().enumerate() {
            let &Some((part, face)) = face else { continue };
            let expected = frames[part].then(&self.face_frame(part, face)?).origin();
            let shift = *offset.get_or_insert_with(|| Vec3::new(0.0, 0.0, rows[row].origin().z - expected.z));
            let off = (expected + shift - rows[row].origin()).norm();
            if off > AGREEMENT_MM {
                return Err(Error::InvalidParameter(format!(
                    "surface {face} of `{}` is traced {off:.3e} mm away from where the assembly places it, so its \
                     mounting errors have no datum",
                    assembly.instances[part].id
                )));
            }
        }
        let root = offset.unwrap_or_else(Vec3::zeros);
        let shift = Frame::translation(root)?;
        let frames: Vec<Frame> = frames.iter().map(|frame| shift.then(frame)).collect();

        let rests_on: Vec<Option<usize>> = assembly
            .instances
            .iter()
            .map(|instance| {
                // The last relation decides the place, as in the placement itself.
                let relation = instance.relations.last()?;
                if relation.kind != RelationKind::FaceContact {
                    return None;
                }
                part_of(&SurfaceAddress::parse(&relation.to)?.instance)
            })
            .collect();

        let mut joints = Vec::new();
        for (index, interface) in assembly.interfaces.iter().enumerate() {
            if interface.kind == InterfaceKind::AirGap {
                continue;
            }
            let end = |text: &str| {
                let address = SurfaceAddress::parse(text)?;
                let part = part_of(&address.instance)?;
                let surfaces = &self.parts[part].component.surfaces;
                let face = match (&address.index, &address.id) {
                    (Some(index), _) => (*index < surfaces.len()).then_some(*index)?,
                    (None, Some(id)) => surfaces.iter().position(|s| s.id.as_deref() == Some(id.as_str()))?,
                    (None, None) => return None,
                };
                Some((part, face))
            };
            if let [Some(a), Some(b)] = interface.between.each_ref().map(|text| end(text)) {
                joints.push(Joint {
                    index,
                    parts: [a.0, b.0],
                    faces: [a.1, b.1],
                });
            }
        }

        let mut layout = Layout {
            root,
            carrier: (0..frames.len()).collect(),
            frames,
            rests_on,
            joints,
        };
        for part in 0..layout.frames.len() {
            let solid = layout.reach(part, usize::MAX);
            let stands_alone = |&&member: &&usize| layout.rests_on[member].is_none_or(|on| !solid.contains(&on));
            let carrier = solid.iter().find(stands_alone).or(solid.first());
            layout.carrier[part] = carrier.copied().unwrap_or(part);
        }
        Ok(layout)
    }

    /// The frame of one surface inside its part.
    fn face_frame(&self, part: usize, face: usize) -> Result<Frame> {
        let surfaces = &self.parts[part].component.surfaces;
        let station: f64 = surfaces[..face].iter().map(|s| s.to_next_mm.unwrap_or(0.0)).sum();
        let station = Frame::translation(Vec3::new(0.0, 0.0, station))?;
        Ok(match &surfaces[face].frame {
            Some(own) => station.then(&spec::frame_of(own)?),
            None => station,
        })
    }

    /// The rows of a set of parts, in the order the light meets them.
    fn rows_of_parts(&self, parts: &BTreeSet<usize>) -> Vec<usize> {
        (0..self.faces.len())
            .filter(|&row| self.faces[row].is_some_and(|(part, _)| parts.contains(&part)))
            .collect()
    }

    /// The row that says where a part is: that of its first surface, whose
    /// vertex is the origin of the part's frame, or else the first it has.
    fn anchor(&self, part: usize) -> Option<usize> {
        let first = self.rows_of(part, 0).first().copied();
        first.or_else(|| self.rows_of_parts(&BTreeSet::from([part])).first().copied())
    }

    fn body(
        &self,
        layout: &Layout,
        (datum, anchor): (Frame, Option<usize>),
        along: Vec3,
        moved: &BTreeSet<usize>,
    ) -> Body {
        Body {
            datum,
            anchor,
            along,
            rows: self.rows_of_parts(moved),
            followers: self.rows_of_parts(&layout.followers(moved)),
        }
    }

    /// The mounting callouts of one part.
    fn instance(&mut self, assembly: &AssemblyDocument, layout: &Layout, part: usize, found: &mut Found) -> Result<()> {
        use ToleranceFindingKind::{Approximated, DoubleCounted, NoEffect, NotMapped};
        let instance = &assembly.instances[part];
        let Some(stated) = &instance.tolerances else {
            return Ok(());
        };
        let path = format!("instances[{}].tolerances", instance.id);
        if self.rows_of_parts(&layout.solid(part)).is_empty() {
            self.find(NoEffect, path, "the light path does not meet this part");
            return Ok(());
        }
        let pivot = Frame::translation(Vec3::new(0.0, 0.0, stated.pivot_mm.unwrap_or(0.0)))?;
        let datum = (layout.frames[part].then(&pivot), self.anchor(part));
        if layout.carrier[part] == part {
            // A gap grows along the axis of the part the contact is made with.
            let along = match layout.rests_on[part] {
                Some(on) => layout.frames[on].axis(),
                None => forward(&layout.frames[part]),
            };
            let body = self.body(layout, datum, along, &layout.solid(part));
            let body = found.add((1, layout.contacts(part), 0), body);
            return self.motions_of(assembly, &path, stated, body, found, [true, true]);
        }

        // The part is cemented to another, whose mounting already moves both.
        let carrier = &assembly.instances[layout.carrier[part]].id;
        let Some((joint, carried)) = layout.held_by(part) else {
            self.find(
                NotMapped,
                path,
                format!(
                    "this part is joined to `{carrier}` by more than one way round, so no single joint can take up \
                     its error"
                ),
            );
            return Ok(());
        };
        let joint_tolerances = assembly.interfaces[joint].tolerances.as_ref();
        let wedge = joint_tolerances.is_some_and(|t| t.cement_wedge_arcmin.is_some());
        let bond = joint_tolerances.is_some_and(|t| t.bond_thickness_mm.is_some());
        if let Some(centering) = &stated.centering {
            if wedge && centering.tilt_arcmin.is_some() {
                self.find(
                    DoubleCounted,
                    format!("{path}.centering.tilt_arcmin"),
                    format!(
                        "the part is cemented to `{carrier}`, and `interfaces[{joint}]` states the same lean as a \
                         cement wedge, which is the one sampled"
                    ),
                );
            }
            if centering.decenter_mm.is_some() || (!wedge && centering.tilt_arcmin.is_some()) {
                self.find(
                    Approximated,
                    format!("{path}.centering"),
                    format!(
                        "the part is cemented to `{carrier}`, whose own mounting error moves both; this one is \
                         measured against `{carrier}` and not against the datum `{}`",
                        centering.datum_ref
                    ),
                );
            }
        }
        if stated.axial_mm.is_some() {
            let (kind, detail) = if bond {
                (DoubleCounted, "which is the one sampled")
            } else {
                (NotMapped, "state a tolerance there")
            };
            self.find(
                kind,
                format!("{path}.axial_mm"),
                format!(
                    "the part is cemented, so only the bond thickness of `interfaces[{joint}]` sets its place along \
                     the axis; {detail}"
                ),
            );
        }
        let along = forward(&layout.frames[part]);
        let level = (2, -(carried.beyond.len() as isize), 1);
        let body = self.body(layout, datum, along, &carried.beyond);
        let body = found.add(level, body);
        self.motions_of(assembly, &path, stated, body, found, [!wedge, false])
    }

    /// The callouts of one cell.
    fn group(&mut self, assembly: &AssemblyDocument, layout: &Layout, group: usize, found: &mut Found) -> Result<()> {
        let stated = &assembly.groups[group];
        let Some(tolerances) = &stated.tolerances else {
            return Ok(());
        };
        let path = format!("groups[{}].tolerances", stated.id);
        let part_of = |id: &str| assembly.instances.iter().position(|instance| instance.id == id);
        let mut members = BTreeSet::new();
        let mut open: Vec<&str> = stated.members.iter().map(String::as_str).collect();
        while let Some(id) = open.pop() {
            match (part_of(id), assembly.group(id)) {
                (Some(part), _) => {
                    members.insert(part);
                }
                (None, Some(inner)) => open.extend(inner.members.iter().map(String::as_str)),
                (None, None) => {}
            }
        }
        if self.rows_of_parts(&members).is_empty() {
            self.find(
                ToleranceFindingKind::NoEffect,
                path,
                "the light path does not meet any part of this group",
            );
            return Ok(());
        }

        // The cell's own frame, or that of its first member, and so on inwards.
        let mut cell = stated;
        let (frame, anchor) = loop {
            if let Some(frame) = &cell.frame {
                break (Frame::translation(layout.root)?.then(&spec::frame_of(frame)?), None);
            }
            let first = cell.members.first().map_or("", String::as_str);
            match (part_of(first), assembly.group(first)) {
                (Some(part), _) => break (layout.frames[part], self.anchor(part)),
                (None, Some(inner)) => cell = inner,
                (None, None) => {
                    return Err(Error::InvalidParameter(format!(
                        "{path}: the group has no member to take its frame from"
                    )));
                }
            }
        };
        let pivot = Frame::translation(Vec3::new(0.0, 0.0, tolerances.pivot_mm.unwrap_or(0.0)))?;
        let body = self.body(layout, (frame.then(&pivot), anchor), forward(&frame), &members);
        // A group can only hold earlier ones, so a later one is further out.
        let body = found.add((0, -(group as isize), 0), body);
        self.motions_of(assembly, &path, tolerances, body, found, [true, true])
    }

    /// The tolerances of one placement block. `sampled` says whether its tilt
    /// and its axial position are; the caller has reported them if not.
    fn motions_of(
        &mut self,
        assembly: &AssemblyDocument,
        path: &str,
        stated: &InstanceTolerances,
        body: usize,
        found: &Found,
        [tilt, axial]: [bool; 2],
    ) -> Result<()> {
        use ToleranceFindingKind::{NoEffect, NotMapped};
        let InstanceTolerances {
            centering,
            axial_mm,
            roll_arcmin,
            pivot_mm: _,
        } = stated;
        let (rows, all) = {
            let body = &found.bodies[body].1;
            let mut all = [body.rows.as_slice(), &body.followers].concat();
            all.sort_unstable();
            (body.rows.clone(), all)
        };
        if let Some(centering) = centering {
            let path = format!("{path}.centering");
            let Centering {
                tilt_arcmin,
                decenter_mm,
                datum_ref,
            } = centering;
            match assembly.datums.get(datum_ref) {
                None => self.find(
                    NotMapped,
                    path,
                    format!("the datum `{datum_ref}` is not defined in the assembly, so the error has no axis"),
                ),
                Some(Datum::SurfaceAxis { .. }) => self.find(
                    NotMapped,
                    path,
                    format!("the datum `{datum_ref}` is the axis of a surface, and an assembly has none of its own"),
                ),
                Some(Datum::OuterCylinder | Datum::MechanicalAxis | Datum::MountFlange) => {
                    if let Some(limit) = *tilt_arcmin
                        && tilt
                    {
                        let path = format!("{path}.tilt_arcmin");
                        self.lean(ToleranceKind::MountTilt, &path, limit, body, &rows)?;
                    }
                    if let Some(limit) = *decenter_mm {
                        let path = format!("{path}.decenter_mm");
                        at_least_zero(&path, limit)?;
                        self.push(
                            ToleranceKind::MountDecenter,
                            &path,
                            rows.clone(),
                            [-limit, limit],
                            "mm",
                            self.centering_draw(),
                            Effect::Mount {
                                body,
                                error: MountError::Decenter,
                            },
                        )?;
                    }
                }
            }
        }
        if let Some(band) = axial_mm
            && axial
        {
            let path = format!("{path}.axial_mm");
            self.slide(ToleranceKind::AxialPosition, &path, band, body, &all)?;
        }
        if let Some(limit) = *roll_arcmin {
            let path = format!("{path}.roll_arcmin");
            at_least_zero(&path, limit)?;
            if self.is_round(&found.bodies[body].1)? {
                self.find(
                    NoEffect,
                    path,
                    "every surface is rotationally symmetric about this axis, so a turn about it changes nothing",
                );
            } else {
                self.push(
                    ToleranceKind::Roll,
                    &path,
                    rows,
                    [-limit, limit],
                    "arcmin",
                    Draw::Scalar(self.options.roll),
                    Effect::Mount {
                        body,
                        error: MountError::Roll,
                    },
                )?;
            }
        }
        Ok(())
    }

    fn lean(&mut self, kind: ToleranceKind, path: &str, limit: f64, body: usize, rows: &[usize]) -> Result<()> {
        at_least_zero(path, limit)?;
        self.push(
            kind,
            path,
            rows.to_vec(),
            [-limit, limit],
            "arcmin",
            self.centering_draw(),
            Effect::Mount {
                body,
                error: MountError::Tilt,
            },
        )?;
        Ok(())
    }

    fn slide(&mut self, kind: ToleranceKind, path: &str, band: &PlusMinus, body: usize, rows: &[usize]) -> Result<()> {
        self.push(
            kind,
            path,
            rows.to_vec(),
            [band.minus_or_symmetric(), band.plus],
            "mm",
            Draw::Scalar(self.options.thickness),
            Effect::Mount {
                body,
                error: MountError::Axial,
            },
        )?;
        Ok(())
    }

    /// The wedge and the thickness of one bond line.
    fn joint(&mut self, layout: &Layout, index: usize, interface: &InterfaceSpec, found: &mut Found) -> Result<()> {
        use ToleranceFindingKind::{Check, NoEffect, NotMapped};
        let Some(InterfaceTolerances {
            cement_wedge_arcmin,
            bond_thickness_mm,
        }) = &interface.tolerances
        else {
            return Ok(());
        };
        if cement_wedge_arcmin.is_none() && bond_thickness_mm.is_none() {
            return Ok(());
        }
        let path = format!("interfaces[{index}].tolerances");
        if interface.kind != InterfaceKind::Cemented {
            self.find(
                NotMapped,
                path,
                "only a cemented joint has a layer that can be wedged or too thick; state the error of an air gap on \
                 the part behind it",
            );
            return Ok(());
        }
        let Some(joint) = layout.joints.iter().find(|joint| joint.index == index) else {
            self.find(NotMapped, path, "the joint does not name two surfaces of the assembly");
            return Ok(());
        };
        let Some(carried) = layout.carried(joint) else {
            self.find(
                NotMapped,
                path,
                "the parts stay joined without this interface, so its error cannot move one against the other",
            );
            return Ok(());
        };
        if self.rows_of_parts(&layout.solid(carried.part)).is_empty() {
            self.find(NoEffect, path, "the light path does not meet these parts");
            return Ok(());
        }

        let vertex = |(part, face): (usize, usize)| -> Result<Vec3> {
            Ok(layout.frames[part].then(&self.face_frame(part, face)?).origin())
        };
        let own = vertex((carried.part, carried.face))?;
        let gap = own - vertex(carried.to)?;
        // The bond grows away from the part that stays. A bond without a
        // thickness has no direction of its own, so the mating face gives it.
        let along = if gap.norm() > SIDEWAYS {
            gap.normalize()
        } else {
            let axis = layout.frames[carried.to.0].axis();
            if carried.to.1 == 0 && self.parts[carried.to.0].component.surfaces.len() > 1 {
                -axis
            } else {
                axis
            }
        };
        let axes = layout.frames[carried.part];
        let datum = Frame::translation(own - axes.origin())?.then(&axes);
        let anchor = self.rows_of(carried.part, carried.face).first().copied();
        let anchor = anchor.or_else(|| self.anchor(carried.part));
        let body = self.body(layout, (datum, anchor), along, &carried.beyond);
        let rows = body.rows.clone();
        let mut all = [body.rows.as_slice(), &body.followers].concat();
        all.sort_unstable();
        let body = found.add((2, -(carried.beyond.len() as isize), 0), body);

        if let Some(limit) = *cement_wedge_arcmin {
            let path = format!("{path}.cement_wedge_arcmin");
            self.lean(ToleranceKind::CementWedge, &path, limit, body, &rows)?;
            let tilted = [(carried.part, carried.face), carried.to]
                .into_iter()
                .find(|&(part, face)| {
                    let surface = &self.parts[part].component.surfaces[face];
                    surface.tolerances.as_ref().is_some_and(|t| t.centering.is_some())
                });
            if let Some((part, face)) = tilted {
                let prefix = &self.parts[part].prefix;
                let detail = format!(
                    "the wedge leans everything behind the joint, while the centering of `{prefix}surfaces[{face}]` \
                     leans that surface alone; they are different errors and both are sampled"
                );
                self.find(Check, path, detail);
            }
        }
        if let Some(band) = bond_thickness_mm {
            let path = format!("{path}.bond_thickness_mm");
            let low = band.minus_or_symmetric();
            let thickness = gap.norm();
            if thickness + low < -1e-12 {
                return Err(Error::InvalidParameter(format!(
                    "{path}: a change of {low} mm takes the {thickness} mm bond below zero"
                )));
            }
            self.slide(ToleranceKind::BondThickness, &path, band, body, &all)?;
        }
        Ok(())
    }

    /// Whether a turn about the datum axis maps every surface onto itself.
    /// What cannot be shown to be round counts as not round.
    fn is_round(&self, body: &Body) -> Result<bool> {
        let frames = self.nominal.frames()?;
        let to_datum = body.datum.inverse();
        Ok(body.rows.iter().all(|&row| {
            let surface = &self.nominal.surfaces[row];
            let place = to_datum.then(&frames[row]);
            let (origin, axis) = (place.origin(), place.axis());
            let on_axis = origin.x.hypot(origin.y) < 1e-9 && axis.x.hypot(axis.y) < 1e-12;
            let round_edge = surface.surface.aperture.as_ref().is_none_or(|aperture| {
                matches!(
                    aperture.shape,
                    ApertureShape::Circular { .. } | ApertureShape::Annular { .. }
                ) && aperture.decenter_x_mm == 0.0
                    && aperture.decenter_y_mm == 0.0
            });
            let round_medium = surface
                .medium_after
                .gradient()
                .is_none_or(|profile| profile.x.iter().chain(&profile.y).all(|&a| a == 0.0));
            let round_action = !matches!(
                surface.surface.interaction.kind(),
                InteractionKind::Diffract | InteractionKind::Composite
            );
            on_axis
                && round_edge
                && round_medium
                && round_action
                && surface.surface.geometry.is_rotationally_symmetric()
        }))
    }
}

fn at_least_zero(path: &str, limit: f64) -> Result<()> {
    if limit.is_finite() && limit >= 0.0 {
        Ok(())
    } else {
        Err(Error::InvalidParameter(format!(
            "{path}: a mounting limit is zero or more, got {limit}"
        )))
    }
}

/// The direction the gap after each row runs in.
fn gap_axes(system: &SequentialSystem) -> Result<Vec<Vec3>> {
    let folds = system.folds_at_mirrors();
    let mut along = Vec3::z();
    Ok(system
        .frames()?
        .iter()
        .zip(&system.surfaces)
        .map(|(frame, surface)| {
            along = if folds && surface.surface.interaction.is_reflective() {
                taffeta_core::snell::reflect(&along, &-frame.axis())
            } else {
                frame.axis()
            };
            along
        })
        .collect())
}

impl ToleranceModel {
    /// Tries every mounting error alone at both limits. One that cannot be
    /// built is taken out again with the reason, and one that pushes a part
    /// into its neighbour is reported.
    pub(super) fn try_mounting(&mut self) {
        let gaps = |system: &SequentialSystem| -> Result<Vec<f64>> {
            Ok(system
                .resolve()?
                .surfaces()
                .iter()
                .map(|s| s.light_distance_mm)
                .collect())
        };
        let Ok(nominal) = gaps(&self.nominal) else {
            return;
        };
        let mut refused = Vec::new();
        let mut first = 0;
        for (index, tolerance) in self.tolerances.iter().enumerate() {
            let own = first..first + tolerance.components();
            first = own.end;
            if !tolerance.kind.is_mounting() {
                continue;
            }
            let mut crossed = false;
            for component in own {
                for limit in [tolerance.minus, tolerance.plus] {
                    let mut errors = vec![0.0; self.components()];
                    errors[component] = limit;
                    match self.system(&errors).and_then(|system| gaps(&system)) {
                        Ok(gaps) => {
                            let last = gaps.len() - 1;
                            crossed |= gaps[..last]
                                .iter()
                                .zip(&nominal)
                                .any(|(gap, nominal)| *gap < -1e-9 && *nominal >= -1e-9);
                        }
                        Err(error) => {
                            if refused.last().is_none_or(|(last, _)| *last != index) {
                                refused.push((index, error.to_string()));
                            }
                        }
                    }
                }
            }
            if crossed && refused.last().is_none_or(|(last, _)| *last != index) {
                self.findings.push(ToleranceFinding {
                    kind: ToleranceFindingKind::Check,
                    path: tolerance.path.clone(),
                    detail: "at a limit a vertex passes the one in front of it, so the parts may touch before that"
                        .into(),
                });
            }
        }
        for (index, reason) in refused.into_iter().rev() {
            let tolerance = self.tolerances.remove(index);
            self.findings.push(ToleranceFinding {
                kind: ToleranceFindingKind::NotMapped,
                path: tolerance.path,
                detail: format!("the system cannot be built at a limit, so none of it is sampled: {reason}"),
            });
        }
    }
}
