//! `taffeta.component/1`: one manufactured optical part.
//!
//! A catalog singlet or a catalog cemented doublet is one component: the cement
//! layer is just a short `to_next_mm` with a cement `medium_after`. An assembly
//! of separately made parts, even when they are cemented together, is a
//! `taffeta.assembly/1` document instead.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use super::assembly::FrameSpec;
use super::common::{CoatingRef, Conventions, Datum, Datums, Fabrication, MediumRef, Meta};
use super::tolerances::{CoatingSpec, ComponentTolerances, SurfaceTolerances};

/// The `format` tag of a component document.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum ComponentFormat {
    /// Version 1.
    #[default]
    #[serde(rename = "taffeta.component/1")]
    V1,
}

/// Which kind of part a component document describes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ComponentKind {
    /// An ordered stack of surfaces along one axis: a singlet, an asphere, a freeform, a
    /// cemented group whose cement layer is one of its own gaps.
    #[default]
    Stack,
}

/// The part's nominal outer boundary for a drawing.
///
/// A drawing shows two diameters: the part diameter Ø, which is this outline and
/// whose tolerance is [`ComponentTolerances::diameter_mm`](super::tolerances::ComponentTolerances::diameter_mm),
/// and the effective aperture Ø_e of each surface, which is that surface's
/// [`aperture`](SurfaceSpec::aperture). The tracer reads the aperture and never
/// reads the outline, so adding one changes no traced geometry; the loader only
/// checks that no aperture extends beyond it (`E028`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OutlineSpec {
    /// The outer boundary: a circle for a round part.
    pub shape: ShapeSpec,
}

/// One surface in a component's own frame.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SurfaceSpec {
    /// Stable surface name, addressable from an assembly.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub id: Option<String>,
    /// Shape with its vertex at the local origin and its axis along +z.
    pub geometry: GeometrySpec,
    /// Decenter and tilt of this surface alone, measured from its station on
    /// the component axis: a wedge, a prism face, the section of an off-axis
    /// parabola.
    ///
    /// The stations of the other surfaces do not move, so `to_next_mm` keeps
    /// counting along the component axis.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub frame: Option<FrameSpec>,
    /// Physics at the surface.
    pub interaction: InteractionSpec,
    /// Coating, by catalog name or explicit stack.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coating: Option<CoatingRef>,
    /// What the drawing requires of that coating, ISO 10110-9.
    ///
    /// [`Self::coating`] names the design stack and this states the numbers it
    /// has to meet, so neither is derived from the other and a shop can be held
    /// to the requirement without the design being published.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coating_spec: Option<CoatingSpec>,
    /// Clear aperture in surface-local x/y.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aperture: Option<ApertureSpec>,
    /// Whether this is the aperture stop of the design. At most one surface of
    /// a system is; where the light meets it twice, the first pass counts.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub stop: bool,
    /// Axial distance to the next surface in mm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub to_next_mm: Option<f64>,
    /// Medium between this surface and the next.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub medium_after: Option<MediumRef>,
    /// How the index of `medium_after` varies with position, for a
    /// gradient-index part. The medium itself gives the index at this
    /// surface's vertex, from which the profile is measured.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gradient_after: Option<GradientSpec>,
    /// ISO 10110 tolerances for this surface.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tolerances: Option<SurfaceTolerances>,
    /// Manufacturing data the tracer ignores.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fabrication: Option<Fabrication>,
    /// Reserved escape hatch.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub meta: Option<Meta>,
}

/// What the departure of a [`GradientSpec`] is added to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GradientFormSpec {
    /// The departure is added to the index `n`.
    #[default]
    Index,
    /// The departure is added to the squared index `n²`.
    IndexSquared,
}

/// The departure of an index from its value at the surface vertex:
/// `b·r + Σ R_i·r^2i + Σ X_i·x^i + Σ Y_i·y^i + Σ Z_i·z^i`, lengths in mm.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GradientSpec {
    /// Whether the departure is added to `n` or to `n²`.
    #[serde(default)]
    pub form: GradientFormSpec,
    /// Coefficient of `r`, in 1/mm.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub radial_linear: f64,
    /// Coefficients of `r², r⁴, …`, in 1/mm^2i.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub radial_even: Vec<f64>,
    /// Coefficients of `x, x², …`, in 1/mm^i.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub x: Vec<f64>,
    /// Coefficients of `y, y², …`, in 1/mm^i.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub y: Vec<f64>,
    /// Coefficients of `z, z², …`, in 1/mm^i.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub z: Vec<f64>,
}

#[allow(clippy::trivially_copy_pass_by_ref)] // serde passes a reference
fn is_zero(value: &f64) -> bool {
    *value == 0.0
}

/// A rotationally symmetric profile: a conic with even and odd terms, as in
/// [`GeometrySpec::Asphere`]. A radius of 0 is flat.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RadialProfileSpec {
    /// Vertex radius in mm; 0 is flat.
    pub radius_mm: f64,
    /// Conic constant of the base.
    #[serde(default)]
    pub conic: f64,
    /// Even coefficients `[A2, A4, …]` of `r², r⁴, …`, in mm^(1−2i): `A4` is in mm⁻³.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub even_coefficients_mm: Vec<f64>,
    /// Odd coefficients `[B1, B3, …]` of `r, r³, …`, in mm^(2−2j): `B3` is in mm⁻².
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub odd_coefficients_mm: Vec<f64>,
}

/// A surface shape.
///
/// Radii are radii, not curvatures: a document is written by people reading
/// drawings. The loader converts once.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum GeometrySpec {
    /// A plane.
    Plane,
    /// A conic of revolution.
    Conic {
        /// Vertex radius in mm; negative for a surface concave towards −z.
        radius_mm: f64,
        /// Conic constant; 0 is a sphere.
        #[serde(default)]
        conic: f64,
    },
    /// An even and/or odd asphere on a conic base.
    Asphere {
        /// Vertex radius in mm.
        radius_mm: f64,
        /// Conic constant of the base.
        #[serde(default)]
        conic: f64,
        /// Even coefficients `[A2, A4, …]` of `r², r⁴, …`, in mm^(1−2i): `A4` is in mm⁻³.
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        even_coefficients_mm: Vec<f64>,
        /// Odd coefficients `[B1, B3, …]` of `r, r³, …`, in mm^(2−2j): `B3` is in mm⁻².
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        odd_coefficients_mm: Vec<f64>,
    },
    /// Different curvature along the two meridians.
    Biconic {
        /// Radius along x in mm.
        radius_x_mm: f64,
        /// Conic constant along x.
        #[serde(default)]
        conic_x: f64,
        /// Radius along y in mm.
        radius_y_mm: f64,
        /// Conic constant along y.
        #[serde(default)]
        conic_y: f64,
    },
    /// An `x^i y^j` polynomial departure.
    XyPolynomial {
        /// Vertex radius in mm.
        radius_mm: f64,
        /// Conic constant of the base.
        #[serde(default)]
        conic: f64,
        /// Terms.
        terms: Vec<XyTermSpec>,
    },
    /// A Zernike departure with Noll indices.
    Zernike {
        /// Vertex radius in mm.
        radius_mm: f64,
        /// Conic constant of the base.
        #[serde(default)]
        conic: f64,
        /// Pupil normalization radius in mm.
        norm_radius_mm: f64,
        /// `(Noll index, coefficient)` pairs, coefficient in mm.
        coefficients: Vec<ZernikeCoefficient>,
    },
    /// Forbes `Q_con` orthogonal asphere.
    ForbesQcon {
        /// Vertex radius in mm.
        radius_mm: f64,
        /// Conic constant of the base.
        #[serde(default)]
        conic: f64,
        /// Normalization radius in mm.
        r_max_mm: f64,
        /// Departure coefficients `a_m`.
        coefficients: Vec<f64>,
    },
    /// Forbes `Q_bfs` orthogonal asphere.
    ForbesQbfs {
        /// Best-fit-sphere radius in mm.
        radius_mm: f64,
        /// Normalization radius in mm.
        r_max_mm: f64,
        /// Departure coefficients `b_m`.
        coefficients: Vec<f64>,
    },
    /// A base curve in the y–z plane swept about an axis parallel to y.
    Toroidal {
        /// Radius of the sweep in mm, which is the radius along x; 0 is a
        /// cylinder, flat along x.
        rotation_radius_mm: f64,
        /// Radius of the base curve in mm; 0 is flat.
        base_radius_mm: f64,
        /// Conic constant of the base curve.
        #[serde(default)]
        base_conic: f64,
        /// Coefficients of `y², y⁴, …` on the base curve, in mm^(1−2i).
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        base_even_coefficients_mm: Vec<f64>,
    },
    /// The roof of a Powell lens: a conic along x, a straight slope along y.
    AcylindricalRoof {
        /// Radius along x in mm; 0 is flat.
        radius_x_mm: f64,
        /// Conic constant along x.
        #[serde(default)]
        conic_x: f64,
        /// Roof slope `dz/d|y|`.
        slope: f64,
    },
    /// A cone.
    Axicon {
        /// Slope `dz/dr`, the tangent of the base angle.
        slope: f64,
        /// Radius of curvature of the tip in mm; 0 is a sharp tip.
        #[serde(default)]
        tip_radius_mm: f64,
    },
    /// Fresnel facets on a substrate. The facets have the slope of the smooth
    /// profile they are cut from; their height is not modelled.
    Fresnel {
        /// The smooth profile the facets are cut from.
        facets: RadialProfileSpec,
        /// The shape the grooves lie on; flat when omitted.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        substrate: Option<RadialProfileSpec>,
    },
    /// Zernike terms added to any other shape.
    ZernikeDeparture {
        /// The shape the terms are added to.
        base: Box<GeometrySpec>,
        /// Pupil normalization radius in mm.
        norm_radius_mm: f64,
        /// `(Noll index, coefficient)` pairs, coefficient in mm.
        coefficients: Vec<ZernikeCoefficient>,
        /// Position `[x, y]` of the Zernike centre in mm.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        decenter_mm: Option<[f64; 2]>,
    },
}

/// One `x^i y^j` term of an XY polynomial.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct XyTermSpec {
    /// Power of x.
    pub x_power: u32,
    /// Power of y.
    pub y_power: u32,
    /// Coefficient in 1/mm^(i+j−1).
    pub coefficient_mm: f64,
}

/// One Zernike term.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ZernikeCoefficient {
    /// 1-based Noll index.
    pub noll: usize,
    /// Coefficient in mm.
    pub coefficient_mm: f64,
}

/// The physics at a surface.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum InteractionSpec {
    /// Refraction, including total internal reflection.
    Refractive,
    /// Specular reflection.
    Reflective,
    /// The ray dies here: a baffle, a beam dump, a blackened stop.
    ///
    /// This is an interaction, not a coating with zero reflectance, so a tracer
    /// never evaluates a thin-film stack just to extinguish a ray.
    Absorbing {
        /// Reserved escape hatch.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        meta: Option<Meta>,
    },
    /// The ray continues unchanged.
    PassThrough,
    /// An ideal thin lens.
    ThinLens {
        /// Focal length in mm.
        focal_length_mm: f64,
    },
    /// A diffraction grating.
    Diffractive {
        /// Grating geometry.
        grating: GratingSpec,
        /// Transmitted or reflected orders.
        #[serde(default)]
        side: GratingSide,
        /// Order a sequential trace follows.
        design_order: i32,
        /// Further propagating orders when `efficiency` is given.
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        orders: Vec<i32>,
        /// Treat order 0 as the guided term.
        #[serde(default)]
        guided_order0: bool,
        /// Per-order efficiency table.
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        efficiency: Vec<OrderEfficiency>,
    },
    /// A diffractive lens: the surface adds the phase `Σ a_i·(r/ρ)^2i`.
    DiffractiveLens {
        /// Coefficients `a₁, a₂, …` in radians, for the first order.
        coefficients_rad: Vec<f64>,
        /// Normalization radius ρ in mm.
        norm_radius_mm: f64,
        /// Transmitted or reflected light.
        #[serde(default)]
        side: GratingSide,
        /// Order the trace follows.
        design_order: i32,
    },
}

/// A linear grating.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GratingSpec {
    /// Period in mm.
    pub period_mm: f64,
    /// Grating vector direction in degrees from local +x.
    #[serde(default)]
    pub angle_deg: f64,
}

/// Which side of the surface the orders leave on.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GratingSide {
    /// Transmitted orders.
    #[default]
    Transmit,
    /// Reflected orders.
    Reflect,
}

/// One row of an efficiency table.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OrderEfficiency {
    /// Diffraction order.
    pub order: i32,
    /// Fraction of power in that order.
    pub efficiency: f64,
}

/// A clear aperture: an outer region minus obscurations, in surface-local x/y.
///
/// This is the whole of Taffeta's 2-D "boolean cut" support: a hole in a
/// primary, a D-shaped lens, a spider vane, a slotted stop all fit. Full 3-D
/// solids are deliberately out of scope.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ApertureSpec {
    /// Outer boundary of the clear region. Without one, light passes everywhere
    /// but through the obscurations: a central stop on its own.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub outer: Option<ShapeSpec>,
    /// Regions removed from the outer one, in order.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub obscurations: Vec<ShapeSpec>,
    /// Aperture decenter `[x, y]` in mm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub decenter_mm: Option<[f64; 2]>,
}

/// A closed 2-D region.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum ShapeSpec {
    /// A circle.
    Circle {
        /// Radius in mm.
        radius_mm: f64,
    },
    /// An axis-aligned rectangle.
    Rectangle {
        /// Half-width in mm.
        half_width_mm: f64,
        /// Half-height in mm.
        half_height_mm: f64,
    },
    /// An axis-aligned ellipse.
    Ellipse {
        /// Semi-axis along x in mm.
        semi_axis_x_mm: f64,
        /// Semi-axis along y in mm.
        semi_axis_y_mm: f64,
    },
    /// A closed polygon.
    Polygon {
        /// Vertices `[x, y]` in mm, in order.
        vertices_mm: Vec<[f64; 2]>,
    },
    /// Everything on one side of a line; intersect it to make a D-shape.
    HalfPlane {
        /// Outward normal in degrees from +x.
        normal_deg: f64,
        /// Distance of the edge from the origin along the normal, in mm.
        offset_mm: f64,
    },
    /// The common region of several shapes.
    Intersection {
        /// Shapes to intersect.
        shapes: Vec<ShapeSpec>,
    },
}

/// A `taffeta.component/1` document.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ComponentDocument {
    /// Format tag.
    pub format: ComponentFormat,
    /// Which kind of part this is.
    ///
    /// Version 1 defines only `stack`, and the field exists so that adding `solid` — a prism as
    /// faces meeting at edges, with total internal reflection inside it — is a new value rather
    /// than a breaking change to every document in the wild.
    #[serde(default)]
    pub kind: ComponentKind,
    /// Part name.
    pub name: String,
    /// Catalogue search order for bare glass and coating references.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub catalogue_order: Option<Vec<String>>,
    /// Free-text description.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub description: Option<String>,
    /// House rules.
    #[serde(default)]
    pub conventions: Conventions,
    /// Bulk medium.
    pub medium: MediumRef,
    /// Named datums for centering tolerances.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub datums: Datums,
    /// The part's nominal outer boundary, when the document states one.
    ///
    /// It is the diameter a drawing calls out as the part diameter, and
    /// `tolerances.diameter_mm` is its tolerance; the tracer never reads it. Each
    /// surface keeps its own aperture, which stays the effective aperture Ø_e.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub outline: Option<OutlineSpec>,
    /// Surfaces along the axis, in order.
    pub surfaces: Vec<SurfaceSpec>,
    /// Component-level mechanical tolerances.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tolerances: Option<ComponentTolerances>,
    /// Manufacturing data the tracer ignores.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fabrication: Option<Fabrication>,
    /// Reserved escape hatch.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub meta: Option<Meta>,
}

impl ComponentDocument {
    /// The surface addressed by an index or an id.
    #[must_use]
    pub fn surface(&self, address: &super::assembly::SurfaceAddress) -> Option<&SurfaceSpec> {
        match address.index {
            Some(i) => self.surfaces.get(i),
            None => match &address.id {
                Some(id) => self.surfaces.iter().find(|s| s.id.as_deref() == Some(id.as_str())),
                None => None,
            },
        }
    }

    /// A datum by name.
    #[must_use]
    pub fn datum(&self, name: &str) -> Option<&Datum> {
        self.datums.get(name)
    }
}

#[cfg(test)]
#[allow(clippy::expect_used, clippy::unwrap_used)]
mod tests {
    use super::*;

    const ACHROMAT: &str = include_str!("../../tests/data/example-achromat.component.json");

    #[test]
    fn the_example_component_round_trips() {
        let doc: ComponentDocument = serde_json::from_str(ACHROMAT).expect("parses");
        assert_eq!(doc.format, ComponentFormat::V1);
        assert_eq!(doc.surfaces.len(), 4);
        let json = serde_json::to_string(&doc).expect("serializes");
        let again: ComponentDocument = serde_json::from_str(&json).expect("reparses");
        assert_eq!(again, doc);
    }

    #[test]
    fn a_cemented_catalog_doublet_carries_its_cement_as_a_medium() {
        let doc: ComponentDocument = serde_json::from_str(ACHROMAT).expect("parses");
        let cement = doc.surfaces[1].medium_after.as_ref().expect("cement medium");
        assert_eq!(cement.name(), "NOA61");
        assert_eq!(doc.surfaces[1].to_next_mm, Some(0.005));
    }

    #[test]
    fn a_misspelled_surface_field_is_rejected() {
        let broken = ACHROMAT.replace("\"radius_mm\": 61.0", "\"raduis_mm\": 61.0");
        let err = serde_json::from_str::<ComponentDocument>(&broken).expect_err("a typo must not be ignored");
        assert!(
            err.to_string().contains("unknown field") || err.to_string().contains("missing field"),
            "{err}"
        );
    }

    #[test]
    fn the_wrong_format_tag_is_rejected() {
        let broken = ACHROMAT.replace("taffeta.component/1", "taffeta.component/2");
        assert!(serde_json::from_str::<ComponentDocument>(&broken).is_err());
    }

    #[test]
    fn an_obscured_aperture_and_a_d_shape_both_parse() {
        let mirror: ComponentDocument =
            serde_json::from_str(include_str!("../../tests/data/example-primary-mirror.component.json"))
                .expect("mirror parses");
        let aperture = mirror.surfaces[0].aperture.as_ref().expect("aperture");
        assert_eq!(aperture.obscurations.len(), 1);

        let lens: ComponentDocument =
            serde_json::from_str(include_str!("../../tests/data/example-dcut-lens.component.json"))
                .expect("d-cut lens parses");
        let aperture = lens.surfaces[0].aperture.as_ref().expect("aperture");
        let outer = aperture.outer.as_ref().expect("outer");
        assert!(matches!(outer, ShapeSpec::Intersection { shapes } if shapes.len() == 2));
    }

    #[test]
    fn absorption_is_an_interaction() {
        let baffle: ComponentDocument =
            serde_json::from_str(include_str!("../../tests/data/example-baffle.component.json"))
                .expect("baffle parses");
        assert!(matches!(
            baffle.surfaces[0].interaction,
            InteractionSpec::Absorbing { .. }
        ));
        assert!(baffle.surfaces[0].coating.is_none());
    }
}
