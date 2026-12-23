//! The two directions between a Format 1 surface and an engine surface.
//!
//! [`crate::document`] reads with [`shape_of`] and [`gradient_of`];
//! [`crate::format1`] writes with [`geometry_of`], [`interaction_of`] and
//! [`gradient_spec_of`]. Keeping each pair side by side is what keeps a file
//! that is written equal to the one that is read back.

use taffeta_core::geometry::{
    AcylindricalRoof, Asphere, Axicon, Biconic, Conic, ForbesQbfs, ForbesQcon, Fresnel, Shape, Toroidal, XyPolynomial,
    XyTerm, Zernike,
};
use taffeta_core::material::{GradientForm, GradientProfile};
use taffeta_core::snell::Side;
use taffeta_core::{Frame, InteractionKind, Surface};
use taffeta_io::document::{
    FrameSpec, GeometrySpec, GradientFormSpec, GradientSpec, GratingSide, GratingSpec, InteractionSpec,
    RadialProfileSpec, XyTermSpec, ZernikeCoefficient,
};

use crate::{Error, Result};

/// Curvatures below this are flat.
const FLAT: f64 = 1e-300;

/// A radius as a curvature; 0 and infinity are flat.
fn curvature(radius_mm: f64) -> f64 {
    if radius_mm == 0.0 || radius_mm.is_infinite() {
        0.0
    } else {
        1.0 / radius_mm
    }
}

/// A curvature as a radius; flat is 0.
fn radius(curvature: f64) -> f64 {
    if curvature.abs() < FLAT { 0.0 } else { 1.0 / curvature }
}

/// The engine shape a document geometry describes.
pub(crate) fn shape_of(geometry: &GeometrySpec) -> Result<Shape> {
    let noll = |terms: &[ZernikeCoefficient]| terms.iter().map(|term| (term.noll, term.coefficient_mm)).collect();
    Ok(match geometry {
        GeometrySpec::Plane => Conic::plane().into(),
        GeometrySpec::Conic { radius_mm, conic } => Conic {
            curvature: curvature(*radius_mm),
            conic_constant: *conic,
        }
        .into(),
        GeometrySpec::Asphere {
            radius_mm,
            conic,
            even_coefficients_mm,
            odd_coefficients_mm,
        } => asphere(*radius_mm, *conic, even_coefficients_mm, odd_coefficients_mm)?.into(),
        GeometrySpec::Biconic {
            radius_x_mm,
            conic_x,
            radius_y_mm,
            conic_y,
        } => {
            let flat = |radius_mm: f64| if radius_mm == 0.0 { f64::INFINITY } else { radius_mm };
            Biconic::from_radii(flat(*radius_x_mm), *conic_x, flat(*radius_y_mm), *conic_y)?.into()
        }
        GeometrySpec::XyPolynomial {
            radius_mm,
            conic,
            terms,
        } => XyPolynomial::from_curvature(
            curvature(*radius_mm),
            *conic,
            terms
                .iter()
                .map(|term| XyTerm::new(term.x_power, term.y_power, term.coefficient_mm))
                .collect(),
        )?
        .into(),
        GeometrySpec::Zernike {
            radius_mm,
            conic,
            norm_radius_mm,
            coefficients,
        } => Zernike::from_curvature(curvature(*radius_mm), *conic, *norm_radius_mm, noll(coefficients))?.into(),
        GeometrySpec::ForbesQcon {
            radius_mm,
            conic,
            r_max_mm,
            coefficients,
        } => ForbesQcon::from_curvature(curvature(*radius_mm), *conic, *r_max_mm, coefficients.clone())?.into(),
        GeometrySpec::ForbesQbfs {
            radius_mm,
            r_max_mm,
            coefficients,
        } => ForbesQbfs::from_curvature(curvature(*radius_mm), *r_max_mm, coefficients.clone())?.into(),
        GeometrySpec::Toroidal {
            rotation_radius_mm,
            base_radius_mm,
            base_conic,
            base_even_coefficients_mm,
        } => {
            let flat = |radius_mm: f64| if radius_mm == 0.0 { f64::INFINITY } else { radius_mm };
            let toroid = Toroidal::from_radii(flat(*rotation_radius_mm), flat(*base_radius_mm), *base_conic)?;
            toroid.with_y_terms(base_even_coefficients_mm.clone())?.into()
        }
        GeometrySpec::AcylindricalRoof {
            radius_x_mm,
            conic_x,
            slope,
        } => AcylindricalRoof::from_curvature(curvature(*radius_x_mm), *conic_x, *slope)?.into(),
        GeometrySpec::Axicon { slope, tip_radius_mm } => Axicon::new(*slope, *tip_radius_mm)?.into(),
        GeometrySpec::Fresnel { facets, substrate } => {
            let substrate = substrate.clone().unwrap_or_default();
            Fresnel::new(radial(&substrate)?, radial(facets)?).into()
        }
        GeometrySpec::ZernikeDeparture {
            base,
            norm_radius_mm,
            coefficients,
            decenter_mm,
        } => Shape::ZernikeDeparture {
            base: Box::new(shape_of(base)?),
            departure: Zernike::delta(*norm_radius_mm, noll(coefficients))?,
            decenter_mm: decenter_mm.unwrap_or_default(),
        },
    })
}

fn asphere(radius_mm: f64, conic: f64, even: &[f64], odd: &[f64]) -> Result<Asphere> {
    let base = Asphere::from_curvature(curvature(radius_mm), conic, even.to_vec())?;
    if odd.is_empty() {
        Ok(base)
    } else {
        Ok(base.with_odd_terms(odd.to_vec())?)
    }
}

fn radial(spec: &RadialProfileSpec) -> Result<Asphere> {
    asphere(
        spec.radius_mm,
        spec.conic,
        &spec.even_coefficients_mm,
        &spec.odd_coefficients_mm,
    )
}

fn radial_spec(asphere: &Asphere) -> RadialProfileSpec {
    RadialProfileSpec {
        radius_mm: radius(asphere.curvature),
        conic: asphere.conic_constant,
        even_coefficients_mm: asphere.even_coefficients.clone(),
        odd_coefficients_mm: asphere.odd_coefficients.clone(),
    }
}

/// The document geometry of an engine shape.
pub(crate) fn geometry_of(shape: &Shape) -> GeometrySpec {
    let terms = |zernike: &Zernike| {
        zernike
            .coefficients
            .iter()
            .map(|&(noll, coefficient_mm)| ZernikeCoefficient { noll, coefficient_mm })
            .collect()
    };
    match shape {
        Shape::Conic(conic) => conic_spec(conic.curvature, conic.conic_constant),
        Shape::Asphere(asphere) if asphere.even_coefficients.is_empty() && asphere.odd_coefficients.is_empty() => {
            conic_spec(asphere.curvature, asphere.conic_constant)
        }
        Shape::Asphere(asphere) => GeometrySpec::Asphere {
            radius_mm: radius(asphere.curvature),
            conic: asphere.conic_constant,
            even_coefficients_mm: asphere.even_coefficients.clone(),
            odd_coefficients_mm: asphere.odd_coefficients.clone(),
        },
        Shape::Biconic(biconic) => {
            let finite = |radius_mm: f64| if radius_mm.is_finite() { radius_mm } else { 0.0 };
            GeometrySpec::Biconic {
                radius_x_mm: finite(biconic.radius_x()),
                conic_x: biconic.kx,
                radius_y_mm: finite(biconic.radius_y()),
                conic_y: biconic.ky,
            }
        }
        Shape::XyPolynomial(surface) => GeometrySpec::XyPolynomial {
            radius_mm: radius(surface.curvature),
            conic: surface.conic_constant,
            terms: surface
                .terms
                .iter()
                .map(|term| XyTermSpec {
                    x_power: term.x_power,
                    y_power: term.y_power,
                    coefficient_mm: term.coefficient,
                })
                .collect(),
        },
        Shape::Zernike(surface) => GeometrySpec::Zernike {
            radius_mm: radius(surface.curvature),
            conic: surface.conic_constant,
            norm_radius_mm: surface.norm_radius_mm,
            coefficients: terms(surface),
        },
        Shape::ForbesQcon(surface) => GeometrySpec::ForbesQcon {
            radius_mm: radius(surface.curvature),
            conic: surface.conic_constant,
            r_max_mm: surface.r_max_mm,
            coefficients: surface.coefficients.clone(),
        },
        Shape::ForbesQbfs(surface) => GeometrySpec::ForbesQbfs {
            radius_mm: radius(surface.curvature),
            r_max_mm: surface.r_max_mm,
            coefficients: surface.coefficients.clone(),
        },
        Shape::Toroidal(surface) => GeometrySpec::Toroidal {
            rotation_radius_mm: radius(surface.cx),
            base_radius_mm: radius(surface.cy),
            base_conic: surface.ky,
            base_even_coefficients_mm: surface.y_even_coefficients.clone(),
        },
        Shape::AcylindricalRoof(roof) => GeometrySpec::AcylindricalRoof {
            radius_x_mm: radius(roof.cx),
            conic_x: roof.kx,
            slope: roof.slope,
        },
        Shape::Axicon(axicon) => GeometrySpec::Axicon {
            slope: axicon.slope,
            tip_radius_mm: axicon.tip_radius_mm,
        },
        Shape::Fresnel(fresnel) => {
            let substrate = radial_spec(&fresnel.substrate);
            GeometrySpec::Fresnel {
                facets: radial_spec(&fresnel.facets),
                substrate: (substrate != RadialProfileSpec::default()).then_some(substrate),
            }
        }
        Shape::ZernikeDeparture {
            base,
            departure,
            decenter_mm,
        } => GeometrySpec::ZernikeDeparture {
            base: Box::new(geometry_of(base)),
            norm_radius_mm: departure.norm_radius_mm,
            coefficients: terms(departure),
            decenter_mm: (*decenter_mm != [0.0, 0.0]).then_some(*decenter_mm),
        },
    }
}

fn conic_spec(curvature: f64, conic: f64) -> GeometrySpec {
    if curvature.abs() < FLAT {
        GeometrySpec::Plane
    } else {
        GeometrySpec::Conic {
            radius_mm: 1.0 / curvature,
            conic,
        }
    }
}

/// The document interaction of a built surface.
///
/// # Errors
/// [`Error::InvalidParameter`] for physics a sequential Format 1 surface
/// cannot state: absorption, region-dependent optics, a grating phase that is
/// not a built-in one, or an efficiency model.
pub(crate) fn interaction_of(surface: &Surface, index: usize) -> Result<InteractionSpec> {
    let refuse = |what: &str| Err(Error::InvalidParameter(format!("surface {index}: {what}")));
    match surface.interaction.kind() {
        InteractionKind::Refract => Ok(InteractionSpec::Refractive),
        InteractionKind::Reflect => Ok(InteractionSpec::Reflective),
        InteractionKind::PassThrough => Ok(InteractionSpec::PassThrough),
        InteractionKind::Absorb => refuse("an absorbing surface has no sequential row in taffeta.component/1"),
        InteractionKind::Composite => refuse("a region-dependent interaction is not a Format 1 stack surface"),
        InteractionKind::ThinLens => match surface.interaction.thin_lens_focal_length_mm() {
            Some(focal_length_mm) => Ok(InteractionSpec::ThinLens { focal_length_mm }),
            None => refuse("the thin lens does not state its focal length"),
        },
        InteractionKind::Diffract => {
            let Some(diffractive) = surface.interaction.diffractive() else {
                return refuse("the diffractive surface does not state its prescription");
            };
            if diffractive.efficiency.is_some() {
                return refuse("a diffraction efficiency model cannot be written to Format 1");
            }
            let side = match diffractive.side {
                Side::Transmit => GratingSide::Transmit,
                Side::Reflect => GratingSide::Reflect,
            };
            if let Some(grating) = diffractive.phase.linear_grating() {
                return Ok(InteractionSpec::Diffractive {
                    grating: GratingSpec {
                        period_mm: grating.period_mm,
                        angle_deg: grating.angle_rad.to_degrees(),
                    },
                    side,
                    design_order: diffractive.design_order,
                    orders: diffractive.orders.clone(),
                    guided_order0: diffractive.guided_order0,
                    efficiency: Vec::new(),
                });
            }
            match diffractive.phase.radial_phase() {
                Some(phase) => Ok(InteractionSpec::DiffractiveLens {
                    coefficients_rad: phase.coefficients.clone(),
                    norm_radius_mm: phase.norm_radius_mm,
                    side,
                    design_order: diffractive.design_order,
                }),
                None => refuse("the phase of this diffractive surface is not a grating or a radial series"),
            }
        }
    }
}

/// The engine profile of a document gradient.
pub(crate) fn gradient_of(spec: &GradientSpec) -> GradientProfile {
    GradientProfile {
        form: match spec.form {
            GradientFormSpec::Index => GradientForm::Index,
            GradientFormSpec::IndexSquared => GradientForm::IndexSquared,
        },
        radial_linear: spec.radial_linear,
        radial_even: spec.radial_even.clone(),
        x: spec.x.clone(),
        y: spec.y.clone(),
        z: spec.z.clone(),
    }
}

/// The document gradient of an engine profile.
pub(crate) fn gradient_spec_of(profile: &GradientProfile) -> GradientSpec {
    GradientSpec {
        form: match profile.form {
            GradientForm::Index => GradientFormSpec::Index,
            GradientForm::IndexSquared => GradientFormSpec::IndexSquared,
        },
        radial_linear: profile.radial_linear,
        radial_even: profile.radial_even.clone(),
        x: profile.x.clone(),
        y: profile.y.clone(),
        z: profile.z.clone(),
    }
}

/// The engine frame of a document one. Both turn as `Rz·Ry·Rx`.
pub(crate) fn frame_of(spec: &FrameSpec) -> Result<Frame> {
    let [x, y, z] = spec.tilt_deg;
    Ok(Frame::from_tilts_deg(spec.decenter_mm.into(), x, y, z)?)
}

/// The document frame of an engine one, with round-off read as zero.
pub(crate) fn frame_spec_of(frame: &Frame) -> FrameSpec {
    let placed = taffeta_core::CoordinateBreak::from_frame(frame);
    let clean = |value: f64| if value.abs() < 1e-12 { 0.0 } else { value };
    FrameSpec {
        decenter_mm: [placed.decenter_mm.x, placed.decenter_mm.y, placed.decenter_mm.z].map(clean),
        tilt_deg: [placed.tilt_deg.x, placed.tilt_deg.y, placed.tilt_deg.z].map(clean),
    }
}
