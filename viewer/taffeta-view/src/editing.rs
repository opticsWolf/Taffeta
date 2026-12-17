//! Editable scene snapshots and validation against the optical models.

use std::collections::VecDeque;
use std::sync::Arc;

use taffeta::import::ImportedSystem;
use taffeta_core::aperture::ApertureShape;
use taffeta_core::coating::IdealCoating;
use taffeta_core::geometry::{Asphere, RadialProfile};
use taffeta_core::interaction::{InteractionKind, SimpleInteraction};
use taffeta_core::nalgebra::{Rotation3, UnitQuaternion};
use taffeta_core::{Aperture, Conic, Error, Frame, Ray, Surface, Vec3};
use taffeta_seq::{ClearAperture, Field, SequentialSystem};
use taffeta_waveguide::{Scene, SceneSurface, TraceConfig, WallBehaviour};

use crate::{RaySet, ViewScene, ViewSurface, presets::Prescription};

type EditResult<T> = Result<T, Box<dyn std::error::Error>>;

/// Persistent prescription with the original trace inputs.
#[derive(Clone)]
pub struct Model {
    prescription: ModelKind,
    wavelength_nm: f64,
}

#[derive(Clone)]
enum ModelKind {
    Sequential(SequentialSystem, Option<Fan>),
    Waveguide(WaveguideModel),
}

#[derive(Clone)]
struct Fan {
    fields: Vec<Field>,
    wavelengths: Vec<f64>,
    pupil_radius: Option<f64>,
}

/// Cloneable handle for an edited waveguide and its original launch bundle.
#[derive(Clone)]
pub struct WaveguideModel {
    /// Analytic scene.
    pub scene: Arc<Scene>,
    /// Launch bundle defining the viewer's reference illumination.
    pub rays: Arc<[Ray]>,
}

impl Model {
    /// Retain the engine prescription for a built-in viewer design.
    pub fn preset(prescription: Prescription) -> Self {
        let wavelength_nm = prescription.wavelength_nm();
        let prescription = match prescription {
            Prescription::Sequential(system) => ModelKind::Sequential(system, None),
            Prescription::Waveguide { scene, rays } => ModelKind::Waveguide(WaveguideModel {
                scene: Arc::new(scene),
                rays: rays.into(),
            }),
        };
        Self {
            prescription,
            wavelength_nm,
        }
    }

    /// Retain the imported prescription, fields, wavelengths and pupil.
    pub fn imported(imported: ImportedSystem) -> EditResult<Self> {
        let wavelength_nm = imported
            .primary_wavelength_nm()
            .ok_or("The prescription has no primary wavelength")?;
        let fan = Fan {
            fields: imported.fields.fields().to_vec(),
            wavelengths: imported.wavelengths_nm(),
            pupil_radius: imported
                .aperture
                .entrance_pupil_diameter_mm
                .map(|diameter| diameter * 0.5),
        };
        Ok(Self {
            prescription: ModelKind::Sequential(imported.system, Some(fan)),
            wavelength_nm,
        })
    }

    /// Reference wavelength in nm.
    pub fn wavelength_nm(&self) -> f64 {
        self.wavelength_nm
    }

    /// Clone a waveguide snapshot for background colour tracing.
    pub fn waveguide(&self) -> Option<WaveguideModel> {
        match &self.prescription {
            ModelKind::Waveguide(model) => Some(model.clone()),
            ModelKind::Sequential(..) => None,
        }
    }

    /// Extract refreshed geometry from the edited analytic prescription.
    pub fn view(&self) -> EditResult<ViewScene> {
        match &self.prescription {
            ModelKind::Sequential(system, _) => ViewScene::from_sequential(system),
            ModelKind::Waveguide(model) => {
                Ok(ViewScene::from_waveguide(&model.scene, self.wavelength_nm)?)
            }
        }
    }

    /// Trace display paths through this prescription.
    pub fn trace(&self) -> EditResult<RaySet> {
        match &self.prescription {
            ModelKind::Sequential(system, Some(fan)) => RaySet::fan(
                &system.resolve()?,
                &fan.fields,
                &fan.wavelengths,
                fan.pupil_radius,
            ),
            ModelKind::Sequential(system, None) => RaySet::for_sequential(system),
            ModelKind::Waveguide(model) => Ok(RaySet::for_waveguide(
                &model.scene,
                &model.rays,
                &TraceConfig {
                    max_interactions: 12_000,
                    ..TraceConfig::deterministic()
                        .recording(96)
                        .with_max_depth(160)
                        .with_energy_cutoff(1e-8)
                },
            )?),
        }
    }

    /// Describe actual mutable parameters at the selected surface.
    pub fn fields(&self, face: &ViewSurface) -> Vec<FieldValue> {
        let (surface, origin, tilt, materials, thickness, aperture, is_wall, sequential) =
            match &self.prescription {
                ModelKind::Sequential(system, _) => {
                    let Some(row) = system.surfaces.get(face.source_index) else {
                        return Vec::new();
                    };
                    let coord = row.break_before.unwrap_or_default();
                    (
                        &row.surface,
                        coord.decenter_mm,
                        coord.tilt_deg,
                        [row.medium_after.name(), ""],
                        Some(row.thickness_mm),
                        row.clear_aperture == ClearAperture::Fixed,
                        false,
                        true,
                    )
                }
                ModelKind::Waveguide(model) => {
                    let Some(row) = model.scene.surface(face.source_index) else {
                        return Vec::new();
                    };
                    let frame = row.surface.frame;
                    let (x, y, z) = UnitQuaternion::from_rotation_matrix(
                        &Rotation3::from_matrix_unchecked(frame.rotation_matrix()),
                    )
                    .euler_angles();
                    (
                        &row.surface,
                        frame.origin(),
                        Vec3::new(x.to_degrees(), y.to_degrees(), z.to_degrees()),
                        [row.front.name(), row.back.name()],
                        None,
                        true,
                        wall_face(row),
                        false,
                    )
                }
            };
        let mut fields = vec![
            FieldValue::new(
                Parameter::Position,
                vector_text(origin),
                if sequential {
                    "Local decenter X Y Z (mm). A coordinate break carries forward through the prescription."
                } else {
                    "World X Y Z position in millimetres. An entire part moves when its component is selected."
                },
            ),
            FieldValue::new(
                Parameter::Rotation,
                vector_text(tilt),
                if sequential {
                    "Local coordinate break tilts X Y Z in degrees. Applied in that order."
                } else {
                    "World X Y Z Euler tilts in degrees. Applied in that order."
                },
            ),
        ];
        let edit_radial = surface.geometry.radial_profile().is_some() && !is_wall;
        if let Some(conic) = surface.geometry.base_conic() {
            let radius = if conic.curvature == 0.0 {
                "Plane".into()
            } else {
                conic.curvature.recip().to_string()
            };
            fields.push(
                FieldValue::new(
                    Parameter::Radius,
                    radius,
                    "Signed radius in millimetres. Enter Plane for a flat surface.",
                )
                .disabled_if(
                    !edit_radial,
                    "This surface's geometry is fixed by its optical model.",
                ),
            );
            fields.push(
                FieldValue::new(
                    Parameter::Conic,
                    conic.conic_constant.to_string(),
                    "Conic constant k, unitless.",
                )
                .disabled_if(
                    !edit_radial,
                    "This surface's geometry is fixed by its optical model.",
                ),
            );
        }
        fields.push(
            FieldValue::new(
                Parameter::Aperture,
                aperture_text(surface.aperture.as_ref()),
                "Semi-size in mm. Rectangle and ellipse use X Y; an annulus uses inner outer.",
            )
            .disabled_if(
                !aperture
                    || matches!(
                        surface.aperture.as_ref().map(|a| &a.shape),
                        Some(ApertureShape::Polygonal { .. })
                    ),
                "This aperture comes from a solve or a fixed polygon.",
            ),
        );
        fields.push(FieldValue::new(
            Parameter::Material,
            materials[0].to_owned(),
            if sequential {
                "Catalogue material after this surface."
            } else {
                "Catalogue material on the local negative-Z side."
            },
        ));
        if !sequential {
            fields.push(FieldValue::new(
                Parameter::BackMaterial,
                materials[1].to_owned(),
                "Catalogue material on the local positive-Z side.",
            ));
        }
        if let Some(thickness) = thickness {
            fields.push(FieldValue::new(
                Parameter::Thickness,
                thickness.to_string(),
                "Signed axial gap to the next surface, in millimetres.",
            ));
        }
        let coating = surface.interaction.coating().or(surface.coating.as_deref());
        fields.push(
            FieldValue::new(
                Parameter::Coating,
                coating.map_or("Bare", |coating| coating.name()).to_owned(),
                "Enter Bare or an ideal reflectance fraction between 0 and 1.",
            )
            .disabled_if(
                !matches!(
                    surface.interaction.simple_interaction(),
                    Some((
                        SimpleInteraction::Refractive(_) | SimpleInteraction::Reflective(_),
                        _
                    ))
                ),
                "This interaction owns its coating or does not respond to a surface coating.",
            ),
        );
        if is_wall {
            let wall = match surface.interaction.kind() {
                InteractionKind::Absorb => "Absorbing",
                InteractionKind::Reflect => "Mirror",
                _ if coating.is_some() => "Coated",
                _ => "Polished",
            };
            fields.push(FieldValue::new(Parameter::Wall, wall.to_owned(), "Choose Absorbing, Polished, Mirror, or Coated. Coated keeps the current coating or installs an ideal 50% reflector."));
        }
        if face.region.is_some() {
            for field in &mut fields {
                field.disabled =
                    Some("This patch shares its shape and placement with the parent surface.");
            }
        }
        fields
    }

    /// Apply one field transactionally. The returned mesh has passed the same
    /// geometry validation as a newly loaded prescription.
    pub fn edit(
        &self,
        face: &ViewSurface,
        component: &[usize],
        field: Parameter,
        text: &str,
    ) -> EditResult<(Self, ViewScene)> {
        let data = self.fields(face);
        let variable = data
            .iter()
            .find(|value| value.parameter == field)
            .ok_or("This surface has no such parameter.")?;
        if let Some(reason) = variable.disabled {
            return Err(reason.into());
        }
        let mut candidate = self.clone();
        match &mut candidate.prescription {
            ModelKind::Sequential(system, _) => {
                let row = system
                    .surfaces
                    .get_mut(face.source_index)
                    .ok_or("No prescription surface")?;
                match field {
                    Parameter::Position | Parameter::Rotation => {
                        let mut coord = row.break_before.unwrap_or_default();
                        let values = vector(text)?;
                        if field == Parameter::Position {
                            coord.decenter_mm = values;
                        } else {
                            coord.tilt_deg = values;
                        }
                        coord.to_frame()?;
                        row.break_before = Some(coord);
                    }
                    Parameter::Material => row.medium_after = material(text)?,
                    Parameter::Thickness => row.thickness_mm = number(text)?,
                    _ => change_surface(&mut row.surface, field, text)?,
                }
            }
            ModelKind::Waveguide(model) => {
                let mut scene = Scene::new();
                let anchor = frame_of(&model.scene, face.source_index)?;
                let transform = if matches!(field, Parameter::Position | Parameter::Rotation) {
                    Some(new_frame(anchor, field, vector(text)?)?.then(&anchor.inverse()))
                } else {
                    None
                };
                for (id, row) in model.scene.surfaces().iter().enumerate() {
                    let mut replacement = row.clone();
                    if let Some(transform) = transform {
                        if id == face.source_index || component.contains(&id) {
                            replacement.surface.frame = transform.then(&replacement.surface.frame);
                        }
                    } else if id == face.source_index {
                        replacement = change_waveguide(row, field, text)?;
                    }
                    scene.push(replacement);
                }
                model.scene = Arc::new(scene);
            }
        }
        let view = candidate.view()?;
        Ok((candidate, view))
    }
}

fn frame_of(scene: &Scene, index: usize) -> EditResult<Frame> {
    scene
        .surface(index)
        .map(|row| row.surface.frame)
        .ok_or_else(|| "No waveguide surface".into())
}

fn new_frame(frame: Frame, field: Parameter, value: Vec3) -> EditResult<Frame> {
    if field == Parameter::Position {
        Ok(Frame::from_rotation(
            value,
            &Rotation3::from_matrix_unchecked(frame.rotation_matrix()),
        )?)
    } else {
        Ok(Frame::from_tilts_deg(
            frame.origin(),
            value.x,
            value.y,
            value.z,
        )?)
    }
}

fn wall_face(row: &SceneSurface) -> bool {
    row.name.as_deref().is_some_and(|name| {
        name.contains(".edge.")
            || (name.contains("prism") && (name.contains(".face.") || name.contains(".end.")))
    })
}

fn change_waveguide(row: &SceneSurface, field: Parameter, text: &str) -> EditResult<SceneSurface> {
    let mut surface = row.surface.clone();
    let mut front = row.front.clone();
    let mut back = row.back.clone();
    let mut role = row.role;
    match field {
        Parameter::Material => front = material(text)?,
        Parameter::BackMaterial => back = material(text)?,
        Parameter::Wall => {
            let behaviour = match text.trim().to_ascii_lowercase().as_str() {
                "absorbing" => WallBehaviour::Absorbing,
                "polished" => WallBehaviour::Polished,
                "mirror" => WallBehaviour::Mirror,
                "coated" => WallBehaviour::coated(
                    surface
                        .interaction
                        .coating_arc()
                        .or_else(|| surface.coating.clone())
                        .unwrap_or_else(|| Arc::new(IdealCoating::splitter(0.5))),
                ),
                _ => {
                    return Err(Error::InvalidParameter(
                        "wall behaviour must be Absorbing, Polished, Mirror, or Coated".into(),
                    )
                    .into());
                }
            };
            surface.interaction = behaviour.interaction(surface.frame.axis());
            surface.coating = None;
            role = behaviour.role();
        }
        _ => change_surface(&mut surface, field, text)?,
    }
    let mut replacement = SceneSurface::new(surface, front, back).with_role(role);
    if row.rehit != taffeta_waveguide::Rehit::of(&row.surface) {
        replacement.rehit = row.rehit;
    }
    replacement.name.clone_from(&row.name);
    Ok(replacement)
}

fn change_surface(surface: &mut Surface, field: Parameter, text: &str) -> EditResult<()> {
    match field {
        Parameter::Radius | Parameter::Conic => {
            let profile = surface
                .geometry
                .radial_profile()
                .ok_or("This geometry has no editable conic.")?;
            let base = surface.geometry.base_conic().ok_or("Missing conic base.")?;
            let radius = if field == Parameter::Radius {
                if text.trim().eq_ignore_ascii_case("plane") {
                    f64::INFINITY
                } else {
                    number(text)?
                }
            } else if base.curvature == 0.0 {
                f64::INFINITY
            } else {
                base.curvature.recip()
            };
            let k = if field == Parameter::Conic {
                number(text)?
            } else {
                base.conic_constant
            };
            surface.geometry = match profile {
                RadialProfile::Conic(_) => Arc::new(Conic::from_radius(radius, k)?),
                RadialProfile::Asphere(a) => {
                    let (even, odd) = (a.even_coefficients.clone(), a.odd_coefficients.clone());
                    Arc::new(Asphere::from_radius(radius, k, even)?.with_odd_terms(odd)?)
                }
            };
            validate_aperture_sag(surface)?;
        }
        Parameter::Aperture => {
            surface.aperture = Some(resize_aperture(surface.aperture.as_ref(), text)?);
            validate_aperture_sag(surface)?;
        }
        Parameter::Coating => {
            let (physics, _) = surface
                .interaction
                .simple_interaction()
                .ok_or("Coating is determined by the interaction.")?;
            surface.interaction = match physics {
                SimpleInteraction::Refractive(value) => Arc::new(value),
                SimpleInteraction::Reflective(value) => Arc::new(value),
                _ => return Err("Coating is determined by the interaction.".into()),
            };
            surface.coating = if text.trim().eq_ignore_ascii_case("bare") {
                None
            } else {
                let reflectance = number(text)?;
                if !(0.0..=1.0).contains(&reflectance) {
                    return Err(Error::InvalidParameter(
                        "reflectance fraction must be in [0, 1]".into(),
                    )
                    .into());
                }
                Some(Arc::new(IdealCoating::splitter(reflectance)))
            };
        }
        _ => return Err("This parameter is controlled by the parent prescription.".into()),
    }
    Ok(())
}

fn validate_aperture_sag(surface: &Surface) -> taffeta_core::Result<()> {
    let Some(aperture) = &surface.aperture else {
        return Ok(());
    };
    let max = aperture.max_radial_extent();
    if surface.geometry.is_rotationally_symmetric() && surface.geometry.sag(max, 0.0).is_none() {
        return Err(Error::InvalidSurface(format!(
            "sag is undefined at aperture radius {max:.4} mm"
        )));
    }
    Ok(())
}

fn aperture_text(aperture: Option<&Aperture>) -> String {
    match aperture.map(|a| &a.shape) {
        Some(ApertureShape::Circular { radius_mm }) => radius_mm.to_string(),
        Some(ApertureShape::Rectangular {
            half_width_mm,
            half_height_mm,
        }) => format!("{half_width_mm} {half_height_mm}"),
        Some(ApertureShape::Elliptical {
            semi_axis_x_mm,
            semi_axis_y_mm,
        }) => format!("{semi_axis_x_mm} {semi_axis_y_mm}"),
        Some(ApertureShape::Annular {
            inner_radius_mm,
            outer_radius_mm,
        }) => format!("{inner_radius_mm} {outer_radius_mm}"),
        Some(ApertureShape::Polygonal { vertices }) => format!("{} vertices", vertices.len()),
        None => "Unbounded".into(),
    }
}

fn resize_aperture(aperture: Option<&Aperture>, text: &str) -> EditResult<Aperture> {
    let mut result = aperture.cloned().unwrap_or_else(|| Aperture::circular(1.0));
    let sizes = numbers(text)?;
    let invalid = || {
        Error::InvalidParameter(
            "aperture requires positive semi-sizes and an annulus requires inner < outer".into(),
        )
    };
    result.shape = match (&result.shape, sizes.as_slice()) {
        (ApertureShape::Circular { .. }, &[r]) if r > 0.0 => Aperture::circular(r).shape,
        (ApertureShape::Rectangular { .. }, &[x, y]) if x > 0.0 && y > 0.0 => {
            Aperture::rectangular(x, y).shape
        }
        (ApertureShape::Elliptical { .. }, &[x, y]) if x > 0.0 && y > 0.0 => {
            Aperture::elliptical(x, y).shape
        }
        (ApertureShape::Annular { .. }, &[inner, outer]) if inner >= 0.0 && inner < outer => {
            Aperture::annular(inner, outer).shape
        }
        _ => return Err(invalid().into()),
    };
    Ok(result)
}

fn material(text: &str) -> EditResult<Arc<dyn taffeta_core::Material>> {
    let name = text.trim();
    taffeta::materials::presets().get(name).ok_or_else(|| {
        Error::InvalidParameter(format!("no catalogue material named {name:?}")).into()
    })
}

/// Material names accepted by the inspector's engine catalogue.
pub fn material_names() -> Vec<String> {
    let catalogue = taffeta::materials::presets();
    let mut names: Vec<_> = catalogue.names().into_iter().map(str::to_owned).collect();
    names.sort_unstable_by_key(|name| name.to_ascii_lowercase());
    names
}

fn vector_text(value: Vec3) -> String {
    format!("{} {} {}", value.x, value.y, value.z)
}

fn vector(text: &str) -> EditResult<Vec3> {
    match numbers(text)?.as_slice() {
        &[x, y, z] => Ok(Vec3::new(x, y, z)),
        _ => Err("Enter three coordinates separated by spaces.".into()),
    }
}

fn numbers(text: &str) -> EditResult<Vec<f64>> {
    text.split(|c: char| c.is_whitespace() || c == ',')
        .filter(|value| !value.is_empty())
        .map(number)
        .collect()
}

fn number(text: &str) -> EditResult<f64> {
    let value = text.trim().parse::<f64>()?;
    if !value.is_finite() {
        return Err(Error::InvalidParameter("value must be finite".into()).into());
    }
    Ok(value)
}

/// Editable field identifiers.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Parameter {
    /// Local decenter or world translation.
    Position,
    /// Local or world Euler tilts.
    Rotation,
    /// Signed radius of curvature.
    Radius,
    /// Conic constant.
    Conic,
    /// Clear aperture dimensions.
    Aperture,
    /// Sequential following material or waveguide front material.
    Material,
    /// Waveguide back material.
    BackMaterial,
    /// Sequential axial gap.
    Thickness,
    /// Surface coating.
    Coating,
    /// Edge or prism face behavior.
    Wall,
}

impl Parameter {
    /// The inspector label including units.
    pub fn label(self) -> &'static str {
        match self {
            Self::Position => "Position (mm)",
            Self::Rotation => "Rotation (°)",
            Self::Radius => "Radius (mm)",
            Self::Conic => "Conic constant",
            Self::Aperture => "Aperture (mm)",
            Self::Material => "Material / front",
            Self::BackMaterial => "Material / back",
            Self::Thickness => "Axial gap (mm)",
            Self::Coating => "Coating",
            Self::Wall => "Wall behaviour",
        }
    }
}

/// Value and help for a model parameter.
pub struct FieldValue {
    /// Model field.
    pub parameter: Parameter,
    /// Human-readable current value.
    pub text: String,
    /// Help when editable.
    pub help: &'static str,
    /// Reason when read-only.
    pub disabled: Option<&'static str>,
}

impl FieldValue {
    fn new(parameter: Parameter, text: String, help: &'static str) -> Self {
        Self {
            parameter,
            text,
            help,
            disabled: None,
        }
    }

    fn disabled_if(mut self, condition: bool, reason: &'static str) -> Self {
        self.disabled = condition.then_some(reason);
        self
    }
}

/// Bounded undo/redo history for successfully validated snapshots.
pub struct History<T> {
    current: T,
    past: VecDeque<T>,
    future: Vec<T>,
}

impl<T> History<T> {
    /// Start a fresh history.
    pub fn new(current: T) -> Self {
        Self {
            current,
            past: VecDeque::new(),
            future: Vec::new(),
        }
    }

    /// Current snapshot.
    pub fn current(&self) -> &T {
        &self.current
    }

    /// Commit a validated candidate and discard the redo tail.
    pub fn commit(&mut self, next: T) {
        self.past
            .push_back(std::mem::replace(&mut self.current, next));
        if self.past.len() > 64 {
            self.past.pop_front();
        }
        self.future.clear();
    }

    /// The prior snapshot, if undo is available.
    pub fn previous(&self) -> Option<&T> {
        self.past.back()
    }

    /// The next snapshot, if redo is available.
    pub fn next_snapshot(&self) -> Option<&T> {
        self.future.last()
    }

    /// Restore the previous snapshot.
    pub fn undo(&mut self) {
        if let Some(previous) = self.past.pop_back() {
            self.future
                .push(std::mem::replace(&mut self.current, previous));
        }
    }

    /// Reapply the next snapshot.
    pub fn redo(&mut self) {
        if let Some(next) = self.future.pop() {
            self.past
                .push_back(std::mem::replace(&mut self.current, next));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn retains_64_edits_and_clears_redo_after_a_branch() {
        let mut history = History::new(0);
        for value in 1..=80 {
            history.commit(value);
        }
        for _ in 0..64 {
            history.undo();
        }
        assert_eq!(*history.current(), 16);
        assert_eq!(history.previous(), None);
        history.redo();
        assert_eq!(*history.current(), 17);
        history.commit(81);
        assert_eq!(history.next_snapshot(), None);
        history.undo();
        assert_eq!(*history.current(), 17);
    }

    #[test]
    fn sequential_edits_reach_geometry_and_reject_invalid_values() -> EditResult<()> {
        let model = Model::preset(crate::presets::Preset::Cooke.build()?);
        let view = model.view()?;
        let face = view
            .elements
            .first()
            .and_then(|part| part.surfaces.first())
            .ok_or("No surface")?;
        assert!(model.edit(face, &[], Parameter::Radius, "0").is_err());
        assert!(model.edit(face, &[], Parameter::Aperture, "-3").is_err());
        let (next, view) = model.edit(face, &[], Parameter::Radius, "72")?;
        let next_face = view
            .elements
            .first()
            .and_then(|part| part.surfaces.first())
            .ok_or("No edited surface")?;
        assert_eq!(next_face.surface.geometry.paraxial_curvature(), 1.0 / 72.0);
        next.trace()?;
        Ok(())
    }

    #[test]
    fn prism_wall_edit_rebuilds_the_analytic_interaction() -> EditResult<()> {
        let model = Model::preset(crate::presets::Preset::Pentaprism.build()?);
        let view = model.view()?;
        let face = view
            .elements
            .first()
            .and_then(|part| part.surfaces.first())
            .ok_or("No prism face")?;
        let (next, _) = model.edit(face, &[], Parameter::Wall, "Absorbing")?;
        let edited = next.waveguide().ok_or("Missing edited prism")?;
        let row = edited
            .scene
            .surface(face.source_index)
            .ok_or("Missing edited face")?;
        assert_eq!(row.surface.interaction.kind(), InteractionKind::Absorb);
        assert_eq!(row.role, taffeta_waveguide::SurfaceRole::Edge);
        assert!(
            model
                .trace()?
                .groups
                .iter()
                .any(|group| !group.paths.is_empty())
        );
        Ok(())
    }
}
