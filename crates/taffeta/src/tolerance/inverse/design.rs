//! The document a budget is written into, and the callouts it can hold.

use taffeta_core::material::MaterialLibrary;
use taffeta_io::document::{
    AssemblyDocument, BulkTolerances, Centering, ComponentDocument, ComponentRef, Datum, Datums, Diagnostic,
    FormTolerances, InstanceTolerances, InterfaceKind, MediumRef, PlusMinus, SurfaceTolerances, TolerancingStandard,
    validate_assembly_with, validate_component,
};

use crate::document::component_of;
use crate::tolerance::{MeltCorrelation, ToleranceKind, ToleranceModel, ToleranceOptions};
use crate::{Error, Result};

/// A Format 1 document with every component it needs.
#[derive(Debug, Clone, PartialEq)]
pub enum Design {
    /// One part.
    Component(Box<ComponentDocument>),
    /// Placed parts.
    Assembly {
        /// The assembly. Components embedded in it stay embedded.
        assembly: Box<AssemblyDocument>,
        /// The components it names, each once, under the name it uses.
        parts: Vec<(ComponentRef, ComponentDocument)>,
    },
}

/// One component document of a design.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Slot {
    Whole,
    /// Embedded in this instance.
    Inline(usize),
    /// This entry of the named parts.
    Part(usize),
    /// The assembly itself, not a component.
    Assembly,
}

/// Where in a component, or in the assembly, a callout is written.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Place {
    /// The tolerances of a surface.
    Surface(usize),
    /// The glass behind a surface.
    Gap(usize),
    /// The glass of the whole part.
    Bulk,
    /// The centre thickness of a singlet.
    CentreThickness,
    /// The place of this instance.
    Instance(usize),
    /// The place of this group.
    Group(usize),
    /// The joint of this interface.
    Joint(usize),
}

/// One callout a budget can set. It is one number on the drawings, and may be
/// more than one error in the model when a part is used twice.
#[derive(Debug, Clone)]
pub(super) struct Callout {
    pub(super) kind: ToleranceKind,
    /// The paths under which the model reports it.
    pub(super) paths: Vec<String>,
    /// The half band the document states so far, in the unit of the ladder.
    pub(super) stated: Option<f64>,
    /// The radius of the surface in mm, for a radius tolerance.
    pub(super) radius_mm: Option<f64>,
    places: Vec<(Slot, Place)>,
}

impl Design {
    /// An assembly with the components that `load` supplies.
    ///
    /// # Errors
    /// When `load` does not supply a component the assembly names.
    pub fn from_assembly(
        assembly: AssemblyDocument,
        load: &dyn Fn(&ComponentRef) -> Option<ComponentDocument>,
    ) -> Result<Self> {
        let mut parts: Vec<(ComponentRef, ComponentDocument)> = Vec::new();
        for instance in &assembly.instances {
            let reference = &instance.component;
            if matches!(reference, ComponentRef::Inline { .. }) || parts.iter().any(|(known, _)| known == reference) {
                continue;
            }
            let component = component_of(instance, load).ok_or_else(|| {
                Error::InvalidParameter(format!(
                    "instance `{}` names a component the loader did not supply",
                    instance.id
                ))
            })?;
            parts.push((reference.clone(), component));
        }
        Ok(Self::Assembly {
            assembly: Box::new(assembly),
            parts,
        })
    }

    /// The component behind a reference of the assembly, as a loader gives it.
    #[must_use]
    pub fn component(&self, reference: &ComponentRef) -> Option<ComponentDocument> {
        let Self::Assembly { parts, .. } = self else {
            return None;
        };
        parts
            .iter()
            .find(|(known, _)| known == reference)
            .map(|(_, component)| component.clone())
    }

    /// The tolerance model of the design.
    ///
    /// # Errors
    /// Those of [`ToleranceModel::from_component`] and
    /// [`ToleranceModel::from_assembly`].
    pub fn model(&self, catalogue: &MaterialLibrary, options: &ToleranceOptions) -> Result<ToleranceModel> {
        match self {
            Self::Component(component) => ToleranceModel::from_component(component, catalogue, options),
            Self::Assembly { assembly, .. } => {
                ToleranceModel::from_assembly(assembly, &|reference| self.component(reference), catalogue, options)
            }
        }
    }

    /// What the Format 1 checks say about the document and every component in it.
    #[must_use]
    pub fn validate(&self) -> Vec<Diagnostic> {
        let mut found = match self {
            Self::Component(_) => Vec::new(),
            Self::Assembly { assembly, .. } => validate_assembly_with(assembly, &|reference| match reference {
                ComponentRef::Inline { inline } => Some((**inline).clone()),
                other => self.component(other),
            }),
        };
        for (slot, prefixes) in self.slots() {
            let prefix = prefixes.first().map_or("", String::as_str);
            for mut diagnostic in self.at(slot).map(validate_component).unwrap_or_default() {
                // The assembly's own checks hold the errors of its parts.
                if slot != Slot::Whole && diagnostic.is_error() {
                    continue;
                }
                diagnostic.path = format!("{prefix}{}", diagnostic.path);
                found.push(diagnostic);
            }
        }
        found
    }

    /// Every component document, with the path prefix of each of its uses.
    fn slots(&self) -> Vec<(Slot, Vec<String>)> {
        match self {
            Self::Component(_) => vec![(Slot::Whole, vec![String::new()])],
            Self::Assembly { assembly, parts } => {
                let mut slots: Vec<(Slot, Vec<String>)> = Vec::new();
                for (index, instance) in assembly.instances.iter().enumerate() {
                    let slot = match parts.iter().position(|(known, _)| *known == instance.component) {
                        Some(part) => Slot::Part(part),
                        None => Slot::Inline(index),
                    };
                    let prefix = format!("instances[{}].", instance.id);
                    match slots.iter_mut().find(|(known, _)| *known == slot) {
                        Some((_, prefixes)) => prefixes.push(prefix),
                        None => slots.push((slot, vec![prefix])),
                    }
                }
                slots
            }
        }
    }

    fn at(&self, slot: Slot) -> Option<&ComponentDocument> {
        match (self, slot) {
            (Self::Component(component), Slot::Whole) => Some(component),
            (Self::Assembly { assembly, .. }, Slot::Inline(instance)) => {
                match &assembly.instances[instance].component {
                    ComponentRef::Inline { inline } => Some(inline),
                    _ => None,
                }
            }
            (Self::Assembly { parts, .. }, Slot::Part(part)) => Some(&parts[part].1),
            _ => None,
        }
    }

    fn at_mut(&mut self, slot: Slot) -> Option<&mut ComponentDocument> {
        match (self, slot) {
            (Self::Component(component), Slot::Whole) => Some(component),
            (Self::Assembly { assembly, .. }, Slot::Inline(instance)) => {
                match &mut assembly.instances[instance].component {
                    ComponentRef::Inline { inline } => Some(inline),
                    _ => None,
                }
            }
            (Self::Assembly { parts, .. }, Slot::Part(part)) => Some(&mut parts[part].1),
            _ => None,
        }
    }

    /// Every callout the document has room for, whether it states it or not.
    pub(super) fn callouts(&self, melt: MeltCorrelation) -> Vec<Callout> {
        let mut found: Vec<Callout> = Vec::new();
        let mut melts: Vec<(ToleranceKind, String, usize)> = Vec::new();
        for (slot, prefixes) in self.slots() {
            let Some(component) = self.at(slot) else {
                continue;
            };
            for (kind, place) in places(component) {
                let field = field_path(kind, place);
                let paths = prefixes.iter().map(|prefix| format!("{prefix}{field}"));
                // One melt is one draw, so its parts must share one limit.
                let glass = match place {
                    Place::Gap(gap) => component.surfaces[gap].medium_after.as_ref().map(MediumRef::name),
                    Place::Bulk => Some(component.medium.name()),
                    _ => None,
                };
                if let Some(glass) = glass.filter(|_| melt == MeltCorrelation::PerGlass) {
                    let known = melts
                        .iter()
                        .find(|(of, name, _)| *of == kind && name == glass)
                        .map(|&(_, _, index)| index);
                    if let Some(index) = known {
                        found[index].paths.extend(paths);
                        found[index].places.push((slot, place));
                        continue;
                    }
                    melts.push((kind, glass.to_owned(), found.len()));
                }
                found.push(Callout {
                    kind,
                    paths: paths.collect(),
                    stated: stated(component, kind, place),
                    radius_mm: match (kind, place) {
                        (ToleranceKind::Radius, Place::Surface(face)) => radius_mm(component, face),
                        _ => None,
                    },
                    places: vec![(slot, place)],
                });
            }
        }
        if let Self::Assembly { assembly, .. } = self {
            found.extend(
                mounting_places(assembly)
                    .into_iter()
                    .map(|(prefix, kind, place)| Callout {
                        kind,
                        paths: vec![format!("{prefix}{}", field_path(kind, place))],
                        stated: stated_mounting(assembly, kind, place),
                        radius_mm: None,
                        places: vec![(Slot::Assembly, place)],
                    }),
            );
        }
        found
    }

    /// Writes one callout as a symmetric limit in the unit of its ladder.
    /// Returns the name of a datum it had to add.
    pub(super) fn write(&mut self, callout: &Callout, value: f64) -> Option<String> {
        let mut added = None;
        for &(slot, place) in &callout.places {
            if let (Self::Assembly { assembly, .. }, Slot::Assembly) = (&mut *self, slot) {
                added = write_mounting(assembly, callout.kind, place, value).or(added);
            } else if let Some(component) = self.at_mut(slot) {
                added = write(component, callout.kind, place, value).or(added);
            }
        }
        added
    }
}

/// The radius a surface states, for shapes that write one.
fn radius_mm(component: &ComponentDocument, face: usize) -> Option<f64> {
    let geometry = serde_json::to_value(&component.surfaces[face].geometry).ok()?;
    geometry.get("radius_mm")?.as_f64().filter(|radius| radius.is_finite())
}

/// The callouts one component has room for.
fn places(component: &ComponentDocument) -> Vec<(ToleranceKind, Place)> {
    let mut found = Vec::new();
    let count = component.surfaces.len();
    for (face, surface) in component.surfaces.iter().enumerate() {
        for kind in [
            ToleranceKind::Radius,
            ToleranceKind::Power,
            ToleranceKind::Irregularity,
            ToleranceKind::RotationalIrregularity,
            ToleranceKind::Tilt,
            ToleranceKind::Decenter,
        ] {
            found.push((kind, Place::Surface(face)));
        }
        if face + 1 < count && surface.to_next_mm.is_some() {
            let own = surface.tolerances.as_ref().is_some_and(|t| t.to_next_mm.is_some());
            let whole = component
                .tolerances
                .as_ref()
                .is_some_and(|t| t.center_thickness_mm.is_some());
            let place = if count == 2 && whole && !own {
                Place::CentreThickness
            } else {
                Place::Surface(face)
            };
            found.push((ToleranceKind::Thickness, place));
        }
    }
    for (gap, surface) in component.surfaces.iter().enumerate() {
        let Some(medium) = &surface.medium_after else {
            continue;
        };
        for kind in [ToleranceKind::Index, ToleranceKind::AbbeNumber] {
            // A value stated once for the part is changed there.
            let shared = medium.name() == component.medium.name()
                && glass_value(medium, kind).is_none()
                && glass_value(&component.medium, kind).is_some();
            let place = if shared { Place::Bulk } else { Place::Gap(gap) };
            if !found.contains(&(kind, place)) {
                found.push((kind, place));
            }
        }
    }
    found
}

/// The path of a callout inside its component, as [`ToleranceModel`] writes it.
fn field_path(kind: ToleranceKind, place: Place) -> String {
    let field = match kind {
        ToleranceKind::Radius => "radius_mm",
        ToleranceKind::Power => "form.power_fringes",
        ToleranceKind::Irregularity => "form.irregularity_fringes",
        ToleranceKind::RotationalIrregularity => "form.rot_sym_fringes",
        ToleranceKind::Tilt | ToleranceKind::MountTilt => "centering.tilt_arcmin",
        ToleranceKind::Decenter | ToleranceKind::MountDecenter => "centering.decenter_mm",
        ToleranceKind::Thickness => "to_next_mm",
        ToleranceKind::Index => "delta_n",
        ToleranceKind::AbbeNumber => "delta_vd_pct",
        ToleranceKind::AxialPosition => "axial_mm",
        ToleranceKind::Roll => "roll_arcmin",
        ToleranceKind::CementWedge => "cement_wedge_arcmin",
        ToleranceKind::BondThickness => "bond_thickness_mm",
    };
    match place {
        Place::Surface(face) => format!("surfaces[{face}].tolerances.{field}"),
        Place::Gap(gap) => format!("surfaces[{gap}].medium_after.tolerances.{field}"),
        Place::Bulk => format!("medium.tolerances.{field}"),
        Place::CentreThickness => "tolerances.center_thickness_mm".into(),
        Place::Instance(_) | Place::Group(_) | Place::Joint(_) => format!("tolerances.{field}"),
    }
}

/// The mounting callouts an assembly has room for, with the path in front.
fn mounting_places(assembly: &AssemblyDocument) -> Vec<(String, ToleranceKind, Place)> {
    const PLACED: [ToleranceKind; 4] = [
        ToleranceKind::MountTilt,
        ToleranceKind::MountDecenter,
        ToleranceKind::AxialPosition,
        ToleranceKind::Roll,
    ];
    let instances = assembly.instances.iter().enumerate().flat_map(|(index, instance)| {
        PLACED.map(|kind| (format!("instances[{}].", instance.id), kind, Place::Instance(index)))
    });
    let joints = assembly
        .interfaces
        .iter()
        .enumerate()
        .filter(|(_, interface)| interface.kind == InterfaceKind::Cemented)
        .flat_map(|(index, _)| {
            [ToleranceKind::CementWedge, ToleranceKind::BondThickness]
                .map(|kind| (format!("interfaces[{index}]."), kind, Place::Joint(index)))
        });
    let groups =
        assembly.groups.iter().enumerate().flat_map(|(index, group)| {
            PLACED.map(|kind| (format!("groups[{}].", group.id), kind, Place::Group(index)))
        });
    instances.chain(joints).chain(groups).collect()
}

/// The half band an assembly states for one mounting callout.
fn stated_mounting(assembly: &AssemblyDocument, kind: ToleranceKind, place: Place) -> Option<f64> {
    let half = |band: &PlusMinus| 0.5 * (band.plus - band.minus_or_symmetric());
    let placed = match place {
        Place::Instance(index) => assembly.instances[index].tolerances.as_ref()?,
        Place::Group(index) => assembly.groups[index].tolerances.as_ref()?,
        Place::Joint(index) => {
            let joint = assembly.interfaces[index].tolerances.as_ref()?;
            return match kind {
                ToleranceKind::CementWedge => joint.cement_wedge_arcmin,
                _ => joint.bond_thickness_mm.as_ref().map(half),
            };
        }
        _ => return None,
    };
    match kind {
        ToleranceKind::MountTilt => placed.centering.as_ref()?.tilt_arcmin,
        ToleranceKind::MountDecenter => placed.centering.as_ref()?.decenter_mm,
        ToleranceKind::AxialPosition => placed.axial_mm.as_ref().map(half),
        ToleranceKind::Roll => placed.roll_arcmin,
        _ => None,
    }
}

/// Writes one mounting callout. Returns the name of a datum it had to add.
fn write_mounting(assembly: &mut AssemblyDocument, kind: ToleranceKind, place: Place, value: f64) -> Option<String> {
    let AssemblyDocument {
        instances,
        interfaces,
        groups,
        datums,
        ..
    } = assembly;
    let placed: &mut InstanceTolerances = match place {
        Place::Instance(index) => instances[index].tolerances.get_or_insert_default(),
        Place::Group(index) => groups[index].tolerances.get_or_insert_default(),
        Place::Joint(index) => {
            let joint = interfaces[index].tolerances.get_or_insert_default();
            match kind {
                ToleranceKind::CementWedge => joint.cement_wedge_arcmin = Some(value),
                _ => symmetric(&mut joint.bond_thickness_mm, value),
            }
            return None;
        }
        _ => return None,
    };
    let mut added = None;
    match kind {
        ToleranceKind::AxialPosition => symmetric(&mut placed.axial_mm, value),
        ToleranceKind::Roll => placed.roll_arcmin = Some(value),
        _ => {
            let centering = placed.centering.get_or_insert_with(|| {
                let (datum_ref, is_new) = datum_among(datums, [&Datum::MechanicalAxis, &Datum::OuterCylinder]);
                if is_new {
                    datums.insert(datum_ref.clone(), Datum::MechanicalAxis);
                    added = Some(datum_ref.clone());
                }
                Centering {
                    tilt_arcmin: None,
                    decenter_mm: None,
                    datum_ref,
                }
            });
            if kind == ToleranceKind::MountTilt {
                centering.tilt_arcmin = Some(value);
            } else {
                centering.decenter_mm = Some(value);
            }
        }
    }
    added
}

fn glass_value(medium: &MediumRef, kind: ToleranceKind) -> Option<f64> {
    let tolerances = medium.tolerances()?;
    match kind {
        ToleranceKind::Index => tolerances.delta_n,
        _ => tolerances.delta_vd_pct,
    }
    .map(f64::abs)
}

/// The half band a component states, in the unit of the ladder.
fn stated(component: &ComponentDocument, kind: ToleranceKind, place: Place) -> Option<f64> {
    let half = |band: &PlusMinus| 0.5 * (band.plus - band.minus_or_symmetric());
    let face = match place {
        Place::Gap(gap) => return glass_value(component.surfaces[gap].medium_after.as_ref()?, kind),
        Place::Bulk => return glass_value(&component.medium, kind),
        Place::CentreThickness => {
            return component.tolerances.as_ref()?.center_thickness_mm.as_ref().map(half);
        }
        Place::Surface(face) => face,
        Place::Instance(_) | Place::Group(_) | Place::Joint(_) => return None,
    };
    let tolerances = component.surfaces[face].tolerances.as_ref()?;
    let form = tolerances.form.as_ref();
    let fringes = |fringes: Option<f64>, nm: Option<f64>, own: Option<f64>| {
        nm.map(|nm| 2.0 * nm / component.conventions.test_wavelength_or(own))
            .or(fringes)
    };
    match kind {
        ToleranceKind::Radius => tolerances.radius_mm.as_ref().map(half),
        ToleranceKind::Thickness => tolerances.to_next_mm.as_ref().map(half),
        ToleranceKind::Power => form.and_then(|f| fringes(f.power_fringes, f.power_nm, f.test_wavelength_nm)),
        ToleranceKind::Irregularity => {
            form.and_then(|f| fringes(f.irregularity_fringes, f.irregularity_nm, f.test_wavelength_nm))
        }
        ToleranceKind::RotationalIrregularity => {
            form.and_then(|f| fringes(f.rot_sym_fringes, f.rot_sym_nm, f.test_wavelength_nm))
        }
        ToleranceKind::Tilt => tolerances.centering.as_ref()?.tilt_arcmin,
        ToleranceKind::Decenter => tolerances.centering.as_ref()?.decenter_mm,
        // A glass or the assembly states these.
        _ => None,
    }
}

fn symmetric(band: &mut Option<PlusMinus>, value: f64) {
    let comment = band.take().and_then(|band| band.comment);
    *band = Some(PlusMinus {
        plus: value,
        minus: None,
        comment,
    });
}

fn write(component: &mut ComponentDocument, kind: ToleranceKind, place: Place, value: f64) -> Option<String> {
    let glass = |medium: &mut MediumRef| {
        let (MediumRef::Ref { tolerances, .. }
        | MediumRef::ScopedRef { tolerances, .. }
        | MediumRef::Inline { tolerances, .. }) = medium;
        let tolerances = tolerances.get_or_insert_with(BulkTolerances::default);
        match kind {
            ToleranceKind::Index => tolerances.delta_n = Some(value),
            _ => tolerances.delta_vd_pct = Some(value),
        }
    };
    let face = match place {
        Place::Gap(gap) => {
            component.surfaces[gap].medium_after.as_mut().map(glass);
            return None;
        }
        Place::Bulk => {
            glass(&mut component.medium);
            return None;
        }
        Place::CentreThickness => {
            let tolerances = component.tolerances.get_or_insert_default();
            symmetric(&mut tolerances.center_thickness_mm, value);
            return None;
        }
        Place::Surface(face) => face,
        Place::Instance(_) | Place::Group(_) | Place::Joint(_) => return None,
    };
    let mut added = None;
    if matches!(kind, ToleranceKind::Tilt | ToleranceKind::Decenter)
        && component.surfaces[face]
            .tolerances
            .as_ref()
            .is_none_or(|tolerances| tolerances.centering.is_none())
    {
        let (datum_ref, is_new) = datum_among(&component.datums, [&Datum::OuterCylinder, &Datum::MechanicalAxis]);
        if is_new {
            component.datums.insert(datum_ref.clone(), Datum::OuterCylinder);
            added = Some(datum_ref.clone());
        }
        surface(component, face).centering = Some(Centering {
            tilt_arcmin: None,
            decenter_mm: None,
            datum_ref,
        });
    }
    let tolerances = surface(component, face);
    let mut form = |set: &dyn Fn(&mut FormTolerances)| set(tolerances.form.get_or_insert_default());
    match kind {
        ToleranceKind::Power => form(&|f| (f.power_fringes, f.power_nm) = (Some(value), None)),
        ToleranceKind::Irregularity => {
            form(&|f| (f.irregularity_fringes, f.irregularity_nm) = (Some(value), None));
        }
        ToleranceKind::RotationalIrregularity => form(&|f| (f.rot_sym_fringes, f.rot_sym_nm) = (Some(value), None)),
        ToleranceKind::Radius => {
            symmetric(&mut tolerances.radius_mm, value);
            // ISO 10110-5 forbids the same error twice.
            if let Some(form) = &mut tolerances.form {
                (form.power_fringes, form.power_nm) = (None, None);
                if *form == FormTolerances::default() {
                    tolerances.form = None;
                }
            }
        }
        ToleranceKind::Thickness => symmetric(&mut tolerances.to_next_mm, value),
        ToleranceKind::Tilt | ToleranceKind::Decenter => {
            if let Some(centering) = &mut tolerances.centering {
                if kind == ToleranceKind::Tilt {
                    centering.tilt_arcmin = Some(value);
                } else {
                    centering.decenter_mm = Some(value);
                }
            }
        }
        // A glass or the assembly holds these.
        _ => {}
    }
    added
}

/// The tolerance block of a surface, marked as ISO 10110.
fn surface(component: &mut ComponentDocument, face: usize) -> &mut SurfaceTolerances {
    let tolerances = component.surfaces[face].tolerances.get_or_insert_default();
    tolerances.standard.get_or_insert(TolerancingStandard::Iso10110);
    tolerances
}

/// The datum a new centering callout refers to, and whether it has to be added:
/// the first of `wanted` that a document names, or else a name that is free.
fn datum_among(datums: &Datums, wanted: [&Datum; 2]) -> (String, bool) {
    let named = |wanted: &Datum| {
        let mut datums = datums.iter();
        datums.find(|(_, datum)| *datum == wanted).map(|(name, _)| name.clone())
    };
    if let Some(name) = wanted.into_iter().find_map(named) {
        return (name, false);
    }
    let free = ('A'..='Z')
        .map(String::from)
        .chain((1..).map(|n| format!("D{n}")))
        .find(|name| !datums.contains_key(name));
    (free.unwrap_or_default(), true)
}
