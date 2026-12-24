//! What is exported: the elements of a system, the parts of its assembly, its
//! rays and its axis.

use std::collections::{BTreeMap, BTreeSet};

use taffeta::AssemblyBuild;
use taffeta_core::{Frame, Vec3};
use taffeta_seq::{AxisConvention, ResolvedSystem, SequentialSystem, SurfaceRole};
use taffeta_waveguide::Scene;

use crate::error::{Error, Result};
use crate::rays::RaySet;
use crate::scene::{Element, Role, ViewScene};

/// The thickest layer between two glasses, in mm, that counts as cement. Real
/// layers are 5 to 25 µm thick.
pub const CEMENT_MAX_MM: f64 = 0.1;

/// One instance of an assembly.
#[derive(Debug, Clone)]
pub struct Part {
    /// The instance id in the document.
    pub name: String,
    /// Its placement in the root frame of the document.
    pub frame: Frame,
}

/// One drawn element and where it belongs.
#[derive(Debug, Clone)]
pub struct Item {
    /// The element, with its analytic surfaces and a mesh.
    pub element: Element,
    /// The part it belongs to, as an index into [`Model::parts`].
    pub part: Option<usize>,
    /// Whether it is the filled gap between two parts, such as cement, and not a
    /// part itself.
    pub joint: bool,
    /// Whether it is a layer of cement that the document states as a medium of
    /// its own: at most [`CEMENT_MAX_MM`] thick, with a lens on either side.
    pub cement: bool,
}

/// A system ready to be written in any format.
#[derive(Debug, Clone)]
pub struct Model {
    /// The name of the system.
    pub name: String,
    /// The elements, in the order the light meets them.
    pub items: Vec<Item>,
    /// The instances, when the system comes from an assembly document.
    pub parts: Vec<Part>,
    /// The root frame of the document in the coordinates of the traced system.
    ///
    /// They differ when the parts of a plain stack do not start at `z = 0`: the
    /// traced system does.
    pub document_frame: Frame,
    /// Traced rays, empty unless [`Model::with_rays`] added some.
    pub rays: RaySet,
    /// The optical axis of a sequential system, as straight pieces from vertex
    /// to vertex.
    pub axis: Vec<[Vec3; 2]>,
}

impl Model {
    /// A sequential system.
    ///
    /// # Errors
    /// When the system does not resolve, a surface cannot be sampled over its
    /// aperture, or there is nothing to draw.
    pub fn from_system(name: impl Into<String>, system: &SequentialSystem) -> Result<Self> {
        let resolved = system.resolve()?;
        let mut model = Self::from_scene(name, ViewScene::from_resolved(&resolved)?)?;
        model.name_cement();
        model.axis = axis(&resolved);
        Ok(model)
    }

    /// The system of an assembly document, with one [`Part`] for each instance.
    ///
    /// # Errors
    /// As [`Model::from_system`].
    pub fn from_assembly(name: impl Into<String>, build: &AssemblyBuild) -> Result<Self> {
        let mut model = Self::from_system(name, &build.system)?;
        let mut index = BTreeMap::new();
        for (id, spec) in &build.placements {
            let [x, y, z] = spec.tilt_deg;
            index.insert(id.as_str(), model.parts.len());
            model.parts.push(Part {
                name: id.clone(),
                frame: Frame::from_tilts_deg(spec.decenter_mm.into(), x, y, z)?,
            });
        }
        if build.axis != AxisConvention::AsWritten {
            // A plain stack starts at its first vertex, wherever the document
            // puts that part.
            let first = build.faces.iter().flatten().next();
            if let Some(&part) = first.and_then(|face| index.get(face.instance.as_str())) {
                model.document_frame = model.parts[part].frame.inverse();
            }
        }
        let face_of = |row: usize| build.faces.get(row).and_then(Option::as_ref);
        let mut seen = BTreeSet::new();
        model.items.retain_mut(|item| {
            let faces: Vec<_> = item
                .element
                .surfaces
                .iter()
                .filter_map(|s| face_of(s.source_index))
                .collect();
            let parts: BTreeSet<usize> = faces
                .iter()
                .filter_map(|face| index.get(face.instance.as_str()).copied())
                .collect();
            item.joint = parts.len() > 1;
            item.part = parts.first().copied().filter(|_| !item.joint);
            // The light may meet a surface twice; the part is there once.
            let mut key: Vec<String> = faces.iter().map(ToString::to_string).collect();
            key.sort();
            key.is_empty() || seen.insert((item.element.role as u8, key))
        });
        let mut in_part = vec![0_usize; model.parts.len()];
        for item in &model.items {
            if let Some(part) = item.part {
                in_part[part] += 1;
            }
        }
        for item in &mut model.items {
            if let Some(part) = item.part {
                let id = &model.parts[part].name;
                item.element.name = if in_part[part] == 1 {
                    id.clone()
                } else {
                    format!("{id} {}", item.element.name)
                };
            } else if item.joint {
                let ids: Vec<&str> = item
                    .element
                    .surfaces
                    .iter()
                    .filter_map(|s| face_of(s.source_index))
                    .map(|face| face.instance.as_str())
                    .collect();
                item.element.name = format!("Joint {}", ids.join("-"));
            }
        }
        Ok(model)
    }

    /// A waveguide scene. The wavelength decides the colours of coated facets.
    ///
    /// # Errors
    /// When a surface cannot be sampled, or there is nothing to draw.
    pub fn from_waveguide(name: impl Into<String>, scene: &Scene, wavelength_nm: f64) -> Result<Self> {
        Self::from_scene(name, ViewScene::from_waveguide(scene, wavelength_nm)?)
    }

    /// Finds the layers of cement, and numbers the lenses without them.
    fn name_cement(&mut self) {
        // The rows of the two faces of each lens, and its thickness.
        let lenses: Vec<Option<(usize, usize, f64)>> = self
            .items
            .iter()
            .map(|item| match (item.element.role, item.element.surfaces.as_slice()) {
                (Role::Lens, [front, back, ..]) => {
                    let step = back.surface.frame.origin() - front.surface.frame.origin();
                    Some((front.source_index, back.source_index, step.norm()))
                }
                _ => None,
            })
            .collect();
        let mut count = 0;
        for (item, own) in self.items.iter_mut().zip(&lenses) {
            let Some((front, back, thickness)) = *own else {
                continue;
            };
            let before = lenses.iter().flatten().any(|&(_, end, _)| end == front);
            let after = lenses.iter().flatten().any(|&(start, ..)| start == back);
            item.cement = before && after && thickness <= CEMENT_MAX_MM;
            item.element.name = if item.cement {
                "Cement".into()
            } else {
                count += 1;
                format!("Lens {count}")
            };
        }
    }

    fn from_scene(name: impl Into<String>, scene: ViewScene) -> Result<Self> {
        if scene.elements.is_empty() {
            return Err(Error::Invalid("the system has no surface to draw".into()));
        }
        let items = scene.elements.into_iter().map(|element| Item {
            element,
            part: None,
            joint: false,
            cement: false,
        });
        Ok(Self {
            name: name.into(),
            items: items.collect(),
            parts: Vec::new(),
            document_frame: Frame::identity(),
            rays: RaySet::default(),
            axis: Vec::new(),
        })
    }

    /// The same model with these rays.
    #[must_use]
    pub fn with_rays(mut self, rays: RaySet) -> Self {
        self.rays = rays;
        self
    }

    /// The same model with every mesh within `tolerance_mm` of its surface.
    ///
    /// # Errors
    /// As [`ViewScene::within`].
    pub fn within(&self, tolerance_mm: f64) -> Result<Self> {
        let scene = ViewScene {
            elements: self.items.iter().map(|item| item.element.clone()).collect(),
        };
        let mut model = self.clone();
        for (item, element) in model.items.iter_mut().zip(scene.within(tolerance_mm)?.elements) {
            item.element = element;
        }
        Ok(model)
    }

    /// Whether an element is a part that can be made: a closed solid that is
    /// neither the filled gap between two parts nor cement.
    #[must_use]
    pub fn is_part(item: &Item) -> bool {
        item.element.is_solid() && !item.joint && !item.cement
    }
}

/// The axis from vertex to vertex.
///
/// A piece is kept only where the two vertices lie along the axis of one of
/// their surfaces. Between a decentred element and its neighbour there is no
/// axis to draw.
fn axis(system: &ResolvedSystem) -> Vec<[Vec3; 2]> {
    let mut pieces: Vec<[Vec3; 2]> = Vec::new();
    for pair in system.surfaces().windows(2) {
        let [from, to] = [pair[0].vertex(), pair[1].vertex()];
        let step = to - from;
        let length = step.norm();
        if !length.is_finite() || length < 1e-9 || pair[1].role == SurfaceRole::Dummy {
            continue;
        }
        let along = |axis: Vec3| (step / length).cross(&axis).norm() < 1e-9;
        if !along(pair[0].frame().axis()) && !along(pair[1].frame().axis()) {
            continue;
        }
        match pieces.last_mut() {
            Some([start, end])
                if (*end - from).norm() < 1e-9 && (*end - *start).normalize().dot(&(step / length)) > 1.0 - 1e-15 =>
            {
                *end = to;
            }
            _ => pieces.push([from, to]),
        }
    }
    pieces
}

/// The label of an element's role, for reports.
#[must_use]
pub fn role_name(role: Role) -> &'static str {
    match role {
        Role::Lens => "lens",
        Role::Mirror => "mirror",
        Role::Stop => "stop",
        Role::Image => "image",
        Role::Plate => "plate",
        Role::InCoupler => "in-coupler",
        Role::Fold => "fold grating",
        Role::OutCoupler => "out-coupler",
        Role::Facet => "facet",
        Role::Prism => "prism face",
        Role::Detector => "detector",
        Role::Interface => "interface",
    }
}
