//! The parts of a system that are drawn, with their analytic surfaces.

use std::f64::consts::TAU;
use std::sync::Arc;

use taffeta_core::aperture::ApertureShape;
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::PassThrough;
use taffeta_core::{Aperture, Error, InteractionKind, Material, Surface, Vec3};
use taffeta_seq::{ResolvedSurface, ResolvedSystem, SequentialSystem, SurfaceRole as SeqRole};
use taffeta_waveguide::{Scene, SceneSurface, SurfaceRole as WaveRole};

use crate::mesh::{Mesh, UNBOUNDED_RADIUS_MM, lens_solid, quad, tessellate};
use crate::refine::{lens_solid_within, tessellate_within};

/// Display role of an optical element.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Role {
    /// Two refracting faces and the rim between them.
    Lens,
    /// A reflecting surface.
    Mirror,
    /// The aperture stop.
    Stop,
    /// The sequential image surface.
    Image,
    /// A solid waveguide plate.
    Plate,
    /// Launch grating region.
    InCoupler,
    /// Turning grating region.
    Fold,
    /// Extraction grating region.
    OutCoupler,
    /// An embedded partial reflector.
    Facet,
    /// A prism or wedge coupling interface.
    Prism,
    /// Detector or eyebox.
    Detector,
    /// A standalone optical interface.
    Interface,
}

impl Role {
    /// Default linear RGBA material for this element.
    pub fn color(self) -> [f32; 4] {
        match self {
            Self::Lens => [0.26, 0.63, 0.83, 0.35],
            Self::Mirror => [0.65, 0.71, 0.78, 1.0],
            Self::Stop => [0.32, 0.28, 0.21, 1.0],
            Self::Image | Self::Detector => [0.41, 0.75, 0.52, 0.28],
            Self::Plate => [0.26, 0.62, 0.76, 0.21],
            Self::InCoupler => [0.82, 0.43, 0.09, 1.0],
            Self::Fold => [0.59, 0.28, 0.81, 1.0],
            Self::OutCoupler => [0.19, 0.60, 0.57, 1.0],
            Self::Facet => [0.20, 0.48, 0.76, 1.0],
            Self::Prism => [0.33, 0.72, 0.82, 0.65],
            Self::Interface => [0.46, 0.72, 0.86, 0.40],
        }
    }
}

/// Parameters of a grating region, evaluated at the footprint center.
#[derive(Clone, Debug)]
pub struct Grating {
    /// Local period in millimetres, if the phase gradient is nonzero.
    pub period_mm: Option<f64>,
    /// Listed diffraction orders.
    pub orders: Vec<i32>,
}

/// Analytic optical surface with its source identity and viewer metadata.
#[derive(Clone, Debug)]
pub struct ViewSurface {
    /// Surface index in the source system or scene.
    pub source_index: usize,
    /// Region index when this is a display patch of a shared physical surface.
    pub region: Option<usize>,
    /// Surface label shown in the tree and on hover.
    pub name: String,
    /// Optical surface in world placement, used for exact intersections.
    pub surface: Surface,
    /// The material following this surface or filling the associated part.
    pub material: Arc<dyn Material>,
    /// Following sequential gap or plate thickness.
    pub thickness_mm: Option<f64>,
    /// The grating on this region, when present.
    pub grating: Option<Grating>,
    /// Mean s/p reflectance at normal incidence and the scene wavelength.
    pub reflectance: Option<f64>,
}

impl ViewSurface {
    /// Human-readable clear aperture in millimetres.
    pub fn aperture_label(&self) -> String {
        let Some(aperture) = &self.surface.aperture else {
            return "Unbounded".into();
        };
        let mut label = match &aperture.shape {
            ApertureShape::Circular { radius_mm } => format!("Circle · r {radius_mm:.3} mm"),
            ApertureShape::Annular {
                inner_radius_mm,
                outer_radius_mm,
            } => {
                format!("Annulus · {inner_radius_mm:.3}–{outer_radius_mm:.3} mm")
            }
            ApertureShape::Rectangular {
                half_width_mm,
                half_height_mm,
            } => {
                format!(
                    "Rectangle · {:.3} × {:.3} mm",
                    half_width_mm * 2.0,
                    half_height_mm * 2.0
                )
            }
            ApertureShape::Elliptical {
                semi_axis_x_mm,
                semi_axis_y_mm,
            } => {
                format!("Ellipse · {:.3} × {:.3} mm", semi_axis_x_mm * 2.0, semi_axis_y_mm * 2.0)
            }
            ApertureShape::Polygonal { vertices } => {
                format!("Polygon · {} vertices", vertices.len())
            }
        };
        if aperture.is_obscuration {
            label.push_str(" · obscuration");
        }
        if aperture.decenter_x_mm != 0.0 || aperture.decenter_y_mm != 0.0 {
            label.push_str(&format!(
                " · center ({:.2}, {:.2}) mm",
                aperture.decenter_x_mm, aperture.decenter_y_mm
            ));
        }
        label
    }
}

/// Drawable object and the optical surfaces that contribute to it.
#[derive(Clone, Debug)]
pub struct Element {
    /// Label in the element tree.
    pub name: String,
    /// Optical display role.
    pub role: Role,
    /// Linear RGBA material.
    pub color: [f32; 4],
    /// Rendering triangles.
    pub mesh: Mesh,
    /// Analytic surfaces with their prescription and display metadata.
    pub surfaces: Vec<ViewSurface>,
}

impl Element {
    fn new(name: String, role: Role, mesh: Mesh, surfaces: Vec<ViewSurface>) -> Self {
        let mut color = role.color();
        if role == Role::Facet
            && let Some(r) = surfaces.first().and_then(|surface| surface.reflectance)
        {
            let r = r.clamp(0.0, 1.0).sqrt() as f32;
            color = [0.15 + r * 0.75, 0.33 + r * 0.37, 0.52 + r * 0.30, 1.0];
        }
        Self {
            name,
            role,
            color,
            mesh,
            surfaces,
        }
    }

    /// Whether the mesh closes a solid: a lens or a waveguide plate. Its first
    /// two surfaces are then the two faces.
    #[must_use]
    pub fn is_solid(&self) -> bool {
        matches!(self.role, Role::Lens | Role::Plate)
    }

    /// Whether the two faces of a solid cross inside their apertures, so that it
    /// cannot be made. Every vertex of the mesh is compared with the other face.
    ///
    /// Rims of different size may pass each other along the axis without a
    /// crossing, as on a meniscus whose steep face is the larger one.
    #[must_use]
    pub fn faces_cross(&self) -> bool {
        let (true, [front, back, ..], Some(split)) = (self.is_solid(), self.surfaces.as_slice(), self.mesh.back_start)
        else {
            return false;
        };
        let through = back.surface.frame.origin() - front.surface.frame.origin();
        let behind = |vertices: &[crate::mesh::Vertex], other: &Surface, sign: f64| {
            let along = sign * other.frame.axis().dot(&through).signum();
            let aperture = crate::mesh::aperture_of(other);
            let center = taffeta_core::Vec2::new(aperture.decenter_x_mm, aperture.decenter_y_mm);
            vertices.iter().any(|vertex| {
                let p = other.frame.to_local_point(vertex.position);
                // A rim that lies on the other rim counts as inside.
                let at = center + (p.xy() - center) * (1.0 - 1e-9);
                aperture.contains(at.x, at.y)
                    && other
                        .geometry
                        .sag(at.x, at.y)
                        .is_some_and(|sag| (sag - p.z) * along < -1e-6)
            })
        };
        let (first, second) = self.mesh.vertices.split_at(split);
        behind(first, &back.surface, 1.0) || behind(second, &front.surface, -1.0)
    }

    fn single(surface: ViewSurface, role: Role) -> taffeta_core::Result<Self> {
        let mesh = if matches!(role, Role::Facet | Role::Prism)
            && surface.surface.geometry.paraxial_curvature() == 0.0
            && surface
                .surface
                .aperture
                .as_ref()
                .is_some_and(|a| matches!(a.shape, ApertureShape::Rectangular { .. }))
        {
            quad(&surface.surface)
        } else {
            tessellate(&surface.surface)
        }
        .map_err(|error| named_error(&surface.name, error))?;
        Ok(Self::new(surface.name.clone(), role, mesh, vec![surface]))
    }
}

/// A UI-independent display scene extracted from either tracing engine.
#[derive(Clone, Debug, Default)]
pub struct ViewScene {
    /// Scene elements in source order.
    pub elements: Vec<Element>,
}

impl ViewScene {
    /// Resolve a sequential prescription and build its display geometry.
    pub fn from_sequential(system: &SequentialSystem) -> Result<Self, Box<dyn std::error::Error>> {
        Ok(Self::from_resolved(&system.resolve()?)?)
    }

    /// Build display geometry using the exact resolved frames of the tracer.
    pub fn from_resolved(system: &ResolvedSystem) -> taffeta_core::Result<Self> {
        let mut elements = Vec::new();
        let rows = system.surfaces();
        let mut used = vec![false; rows.len()];
        let mut lens_count = 0;
        for (i, row) in rows.iter().enumerate() {
            if row.role == SeqRole::Dummy {
                continue;
            }
            if row.kind() == InteractionKind::Refract
                && row.role.is_optical()
                && !row.medium_after.name().eq_ignore_ascii_case(system.object().name())
                && !matches!(row.medium_after.name().to_ascii_lowercase().as_str(), "air" | "vacuum")
                && let Some(next) = rows.get(i + 1)
                && next.kind() == InteractionKind::Refract
                && next.role.is_optical()
            {
                lens_count += 1;
                let name = format!("Lens {lens_count}");
                let mesh = lens_solid(&row.surface, &next.surface).map_err(|error| named_error(&name, error))?;
                let front = sequential_surface(row);
                let mut back = sequential_surface(next);
                back.material = Arc::clone(&front.material);
                elements.push(Element::new(name, Role::Lens, mesh, vec![front, back]));
                used[i] = true;
                used[i + 1] = true;
            }
            if row.role == SeqRole::Stop {
                elements.push(Element::single(stop_surface(row), Role::Stop)?);
            }
            // A mirror may be the stop as well, as the primary of a telescope is.
            if (row.role != SeqRole::Stop || row.is_reflective()) && !used[i] {
                let role = if row.role == SeqRole::Image {
                    Role::Image
                } else if row.is_reflective() {
                    Role::Mirror
                } else {
                    Role::Interface
                };
                elements.push(Element::single(sequential_surface(row), role)?);
            }
        }
        Ok(Self { elements })
    }

    /// Close waveguide plates and extract their optical patches, mirrors and
    /// detectors. Named builder parts carry their source identity.
    pub fn from_waveguide(scene: &Scene, wavelength_nm: f64) -> taffeta_core::Result<Self> {
        let rows = scene.surfaces();
        let mut elements = Vec::new();
        let mut used = vec![false; rows.len()];
        for (i, row) in rows.iter().enumerate() {
            let name = row.name.as_deref().unwrap_or("");
            if let Some(prefix) = name.strip_suffix(".bottom")
                && let Some((j, top)) = rows
                    .iter()
                    .enumerate()
                    .skip(i + 1)
                    .find(|(_, candidate)| candidate.name.as_deref() == Some(&format!("{prefix}.top")))
            {
                let mesh = lens_solid(&row.surface, &top.surface).map_err(|error| named_error(prefix, error))?;
                let thickness = (top.surface.frame.origin() - row.surface.frame.origin()).norm();
                let mut surfaces = vec![
                    waveguide_surface(i, row, wavelength_nm),
                    waveguide_surface(j, top, wavelength_nm),
                ];
                used[i] = true;
                used[j] = true;
                let edge_prefix = format!("{prefix}.edge.");
                for (id, edge) in rows.iter().enumerate() {
                    if edge.name.as_deref().is_some_and(|name| name.starts_with(&edge_prefix)) {
                        surfaces.push(waveguide_surface(id, edge, wavelength_nm));
                        used[id] = true;
                    }
                }
                for surface in &mut surfaces {
                    surface.thickness_mm = Some(thickness);
                }
                elements.push(Element::new(prefix.into(), Role::Plate, mesh, surfaces));
            }
            let original = waveguide_surface(i, row, wavelength_nm);
            if !used[i] {
                elements.push(Element::single(original.clone(), waveguide_role(row))?);
            }
            for (region, (aperture, interaction)) in row.surface.interaction.regions().iter().enumerate() {
                let mut patch = original.clone();
                patch.region = Some(region);
                patch.surface.aperture = Some(aperture.clone());
                patch.surface.interaction = Arc::clone(interaction);
                patch.grating = grating(&patch.surface, wavelength_nm);
                let role = grating_role(&patch.surface, wavelength_nm);
                patch.name = format!("{} · {:?} {}", original.name, role, region + 1);
                elements.push(Element::single(patch, role)?);
            }
        }
        Ok(Self { elements })
    }

    /// The same scene with meshes no further than `tolerance_mm` from their
    /// surfaces; see [`crate::refine`].
    ///
    /// # Errors
    /// The errors of [`tessellate_within`], naming the element.
    pub fn within(&self, tolerance_mm: f64) -> taffeta_core::Result<Self> {
        let refined = |element: &Element| {
            let mesh = match (element.is_solid(), element.surfaces.as_slice()) {
                (true, [front, back, ..]) => lens_solid_within(&front.surface, &back.surface, tolerance_mm),
                (false, [face, ..]) => tessellate_within(&face.surface, tolerance_mm),
                _ => Ok(element.mesh.clone()),
            };
            Ok(Element {
                mesh: mesh.map_err(|error| named_error(&element.name, error))?,
                ..element.clone()
            })
        };
        Ok(Self {
            elements: self.elements.iter().map(refined).collect::<taffeta_core::Result<_>>()?,
        })
    }

    /// Center and radius of a sphere enclosing all tessellated elements.
    pub fn bounds(&self) -> Option<(Vec3, f64)> {
        let positions = || {
            self.elements
                .iter()
                .flat_map(|e| e.mesh.vertices.iter().map(|v| v.position))
        };
        let first = positions().next()?;
        let (min, max) = positions().fold((first, first), |(min, max), p| (min.inf(&p), max.sup(&p)));
        let center = (min + max) * 0.5;
        let radius = positions().map(|p| (p - center).norm()).fold(0.0, f64::max);
        Some((center, radius))
    }
}

fn named_error(name: &str, error: Error) -> Error {
    Error::InvalidSurface(format!("{name}: {error}"))
}

fn sequential_surface(row: &ResolvedSurface) -> ViewSurface {
    let name = if row.role == SeqRole::Image {
        "Image plane".into()
    } else {
        format!("Surface {}", row.index + 1)
    };
    ViewSurface {
        source_index: row.index,
        region: None,
        name,
        surface: row.surface.clone(),
        material: Arc::clone(&row.medium_after),
        thickness_mm: Some(row.thickness_mm),
        grating: grating(&row.surface, 587.5618),
        reflectance: None,
    }
}

fn stop_surface(row: &ResolvedSurface) -> ViewSurface {
    let mut surface = sequential_surface(row);
    surface.name = format!("Aperture stop · surface {}", row.index + 1);
    let radius = row.semi_diameter_mm().unwrap_or(UNBOUNDED_RADIUS_MM);
    let mut aperture = Aperture::annular(radius, radius * 1.15);
    if let Some(clear) = &row.surface.aperture {
        aperture = aperture.decentered(clear.decenter_x_mm, clear.decenter_y_mm);
    }
    surface.surface = Surface::new(Arc::new(Conic::plane()), Arc::new(PassThrough))
        .with_frame(row.surface.frame)
        .with_aperture(aperture);
    surface
}

fn waveguide_surface(index: usize, row: &SceneSurface, wavelength: f64) -> ViewSurface {
    let n1 = row.front.nk(wavelength);
    let n2 = row.back.nk(wavelength);
    let name = row.name.clone().unwrap_or_else(|| format!("Surface {}", index + 1));
    let coating = row.surface.interaction.coating().or(row.surface.coating.as_deref());
    let reflectance = coating.and_then(|coating| {
        coating
            .try_response(1.0, wavelength, n1, n2, true)
            .ok()
            .map(|power| power.r())
    });
    ViewSurface {
        source_index: index,
        region: None,
        name,
        surface: row.surface.clone(),
        material: Arc::clone(if n2.re >= n1.re { &row.back } else { &row.front }),
        thickness_mm: None,
        grating: grating(&row.surface, wavelength),
        reflectance,
    }
}

fn waveguide_role(row: &SceneSurface) -> Role {
    let name = row.name.as_deref().unwrap_or("");
    if row.role == WaveRole::Detector {
        Role::Detector
    } else if name.rsplit('.').next().is_some_and(|part| part.starts_with("facet")) {
        Role::Facet
    } else if name.ends_with(".coupler") || name.contains("prism") || name.contains("wedge") {
        Role::Prism
    } else if row.surface.interaction.kind() == InteractionKind::Diffract {
        grating_role(&row.surface, 532.0)
    } else if row.surface.interaction.is_reflective()
        || name.rsplit('.').next().is_some_and(|part| part.starts_with("mirror"))
    {
        Role::Mirror
    } else {
        Role::Interface
    }
}

fn grating(surface: &Surface, wavelength: f64) -> Option<Grating> {
    let interaction = surface.interaction.diffractive()?;
    let (x, y) = surface
        .aperture
        .as_ref()
        .map_or((0.0, 0.0), |a| (a.decenter_x_mm, a.decenter_y_mm));
    let frequency = interaction.phase.phase_gradient(x, y, wavelength).norm();
    Some(Grating {
        period_mm: (frequency.is_finite() && frequency > 0.0).then(|| TAU / frequency),
        orders: interaction.orders.clone(),
    })
}

fn grating_role(surface: &Surface, wavelength: f64) -> Role {
    let Some(interaction) = surface.interaction.diffractive() else {
        return Role::Interface;
    };
    let (x, y) = surface
        .aperture
        .as_ref()
        .map_or((0.0, 0.0), |a| (a.decenter_x_mm, a.decenter_y_mm));
    let vector = interaction.phase.phase_gradient(x, y, wavelength);
    if vector.y.abs() > vector.x.abs() || surface.interaction.is_reflective() {
        Role::Fold
    } else if interaction
        .orders
        .iter()
        .any(|&order| f64::from(order) * vector.x < 0.0)
    {
        Role::OutCoupler
    } else {
        Role::InCoupler
    }
}
