//! Scaling a lens document to another size.
//!
//! Multiplying every length of a lens by one factor multiplies its focal length and its geometrical
//! aberrations by the same factor and leaves its angles and its f-number unchanged. Polynomial
//! coefficients carry powers of a length, so each one takes its own power of the factor.

use taffeta_io::document::{
    ApertureSpec, AssemblyDocument, ComponentDocument, ComponentRef, FrameSpec, GeometrySpec, GradientSpec,
    InteractionSpec, RadialProfileSpec, ShapeSpec, SurfaceSpec, ZernikeCoefficient,
};

use crate::error::{Error, Result};

/// `document` with every length multiplied by `factor`.
///
/// Angles, glasses and grating periods stay as they are; a diffractive lens keeps its power relative
/// to the focal length. Tolerances and shop data are dropped, because they do not scale with the lens.
///
/// # Errors
/// [`Error::InvalidParameter`] for a factor that is not positive and finite, or a component that is
/// not embedded in the document.
pub fn scale_assembly(document: &AssemblyDocument, factor: f64) -> Result<AssemblyDocument> {
    if !(factor.is_finite() && factor > 0.0) {
        return Err(Error::InvalidParameter(format!(
            "a lens needs a positive finite scale factor, got {factor}"
        )));
    }
    let mut scaled = document.clone();
    scaled.tolerances = None;
    if let Some(object) = &mut scaled.object {
        scale_option(&mut object.distance_mm, factor);
    }
    if let Some(image) = &mut scaled.image {
        if let Some(frame) = &mut image.frame {
            scale_frame(frame, factor);
        }
        if let Some(geometry) = &mut image.geometry {
            scale_geometry(geometry, factor);
        }
        if let Some(aperture) = &mut image.aperture {
            scale_aperture(aperture, factor);
        }
    }
    for interface in &mut scaled.interfaces {
        scale_option(&mut interface.bond_thickness_mm, factor);
        interface.tolerances = None;
    }
    for instance in &mut scaled.instances {
        if let Some(frame) = &mut instance.frame {
            scale_frame(frame, factor);
        }
        for relation in &mut instance.relations {
            scale_option(&mut relation.gap_mm, factor);
        }
        instance.tolerances = None;
        instance.fabrication = None;
        let ComponentRef::Inline { inline } = &mut instance.component else {
            return Err(Error::InvalidParameter(format!(
                "part `{}` is a reference to another file; only embedded parts can be scaled",
                instance.id
            )));
        };
        scale_component(inline, factor);
    }
    Ok(scaled)
}

fn scale_component(component: &mut ComponentDocument, factor: f64) {
    if let Some(outline) = &mut component.outline {
        scale_shape(&mut outline.shape, factor);
    }
    component.tolerances = None;
    component.fabrication = None;
    for surface in &mut component.surfaces {
        scale_surface(surface, factor);
    }
}

fn scale_surface(surface: &mut SurfaceSpec, factor: f64) {
    scale_geometry(&mut surface.geometry, factor);
    if let Some(frame) = &mut surface.frame {
        scale_frame(frame, factor);
    }
    match &mut surface.interaction {
        InteractionSpec::ThinLens { focal_length_mm } => *focal_length_mm *= factor,
        // The phase in waves is a path difference, a length: it grows with the lens.
        InteractionSpec::DiffractiveLens {
            coefficients_rad,
            norm_radius_mm,
            ..
        } => {
            *norm_radius_mm *= factor;
            coefficients_rad.iter_mut().for_each(|a| *a *= factor);
        }
        InteractionSpec::Refractive
        | InteractionSpec::Reflective
        | InteractionSpec::Absorbing { .. }
        | InteractionSpec::PassThrough
        | InteractionSpec::Diffractive { .. } => {}
    }
    if let Some(aperture) = &mut surface.aperture {
        scale_aperture(aperture, factor);
    }
    scale_option(&mut surface.to_next_mm, factor);
    if let Some(gradient) = &mut surface.gradient_after {
        scale_gradient(gradient, factor);
    }
    surface.tolerances = None;
    surface.fabrication = None;
}

fn scale_option(value: &mut Option<f64>, factor: f64) {
    if let Some(value) = value {
        *value *= factor;
    }
}

fn scale_frame(frame: &mut FrameSpec, factor: f64) {
    frame.decenter_mm.iter_mut().for_each(|value| *value *= factor);
}

/// `a·r^p` keeps its shape when `a` takes the factor `s^(1−p)`; `power` gives `p` for each term.
fn scale_terms(terms: &mut [f64], factor: f64, power: impl Fn(usize) -> f64) {
    for (index, term) in terms.iter_mut().enumerate() {
        *term *= factor.powf(1.0 - power(index));
    }
}

fn even(index: usize) -> f64 {
    2.0 * (index as f64 + 1.0)
}

fn odd(index: usize) -> f64 {
    2.0 * index as f64 + 1.0
}

fn scale_zernike(terms: &mut [ZernikeCoefficient], factor: f64) {
    terms.iter_mut().for_each(|term| term.coefficient_mm *= factor);
}

fn scale_profile(profile: &mut RadialProfileSpec, factor: f64) {
    profile.radius_mm *= factor;
    scale_terms(&mut profile.even_coefficients_mm, factor, even);
    scale_terms(&mut profile.odd_coefficients_mm, factor, odd);
}

fn scale_geometry(geometry: &mut GeometrySpec, factor: f64) {
    match geometry {
        GeometrySpec::Plane => {}
        GeometrySpec::Conic { radius_mm, .. } => *radius_mm *= factor,
        GeometrySpec::Asphere {
            radius_mm,
            even_coefficients_mm,
            odd_coefficients_mm,
            ..
        } => {
            *radius_mm *= factor;
            scale_terms(even_coefficients_mm, factor, even);
            scale_terms(odd_coefficients_mm, factor, odd);
        }
        GeometrySpec::Biconic {
            radius_x_mm,
            radius_y_mm,
            ..
        } => {
            *radius_x_mm *= factor;
            *radius_y_mm *= factor;
        }
        GeometrySpec::XyPolynomial { radius_mm, terms, .. } => {
            *radius_mm *= factor;
            for term in terms {
                term.coefficient_mm *= factor.powf(1.0 - f64::from(term.x_power + term.y_power));
            }
        }
        GeometrySpec::Zernike {
            radius_mm,
            norm_radius_mm,
            coefficients,
            ..
        } => {
            *radius_mm *= factor;
            *norm_radius_mm *= factor;
            scale_zernike(coefficients, factor);
        }
        GeometrySpec::ForbesQcon {
            radius_mm,
            r_max_mm,
            coefficients,
            ..
        }
        | GeometrySpec::ForbesQbfs {
            radius_mm,
            r_max_mm,
            coefficients,
        } => {
            *radius_mm *= factor;
            *r_max_mm *= factor;
            coefficients.iter_mut().for_each(|a| *a *= factor);
        }
        GeometrySpec::Toroidal {
            rotation_radius_mm,
            base_radius_mm,
            base_even_coefficients_mm,
            ..
        } => {
            *rotation_radius_mm *= factor;
            *base_radius_mm *= factor;
            scale_terms(base_even_coefficients_mm, factor, even);
        }
        GeometrySpec::AcylindricalRoof { radius_x_mm, .. } => *radius_x_mm *= factor,
        GeometrySpec::Axicon { tip_radius_mm, .. } => *tip_radius_mm *= factor,
        GeometrySpec::Fresnel { facets, substrate } => {
            scale_profile(facets, factor);
            if let Some(substrate) = substrate {
                scale_profile(substrate, factor);
            }
        }
        GeometrySpec::ZernikeDeparture {
            base,
            norm_radius_mm,
            coefficients,
            decenter_mm,
        } => {
            scale_geometry(base, factor);
            *norm_radius_mm *= factor;
            scale_zernike(coefficients, factor);
            if let Some(decenter) = decenter_mm {
                decenter.iter_mut().for_each(|value| *value *= factor);
            }
        }
    }
}

/// The index departure has no length, so each term takes the inverse of its own power.
fn scale_gradient(gradient: &mut GradientSpec, factor: f64) {
    gradient.radial_linear /= factor;
    scale_terms(&mut gradient.radial_even, factor, |index| even(index) + 1.0);
    for terms in [&mut gradient.x, &mut gradient.y, &mut gradient.z] {
        scale_terms(terms, factor, |index| index as f64 + 2.0);
    }
}

fn scale_aperture(aperture: &mut ApertureSpec, factor: f64) {
    if let Some(outer) = &mut aperture.outer {
        scale_shape(outer, factor);
    }
    for shape in &mut aperture.obscurations {
        scale_shape(shape, factor);
    }
    if let Some(decenter) = &mut aperture.decenter_mm {
        decenter.iter_mut().for_each(|value| *value *= factor);
    }
}

fn scale_shape(shape: &mut ShapeSpec, factor: f64) {
    match shape {
        ShapeSpec::Circle { radius_mm } => *radius_mm *= factor,
        ShapeSpec::Rectangle {
            half_width_mm,
            half_height_mm,
        } => {
            *half_width_mm *= factor;
            *half_height_mm *= factor;
        }
        ShapeSpec::Ellipse {
            semi_axis_x_mm,
            semi_axis_y_mm,
        } => {
            *semi_axis_x_mm *= factor;
            *semi_axis_y_mm *= factor;
        }
        ShapeSpec::Polygon { vertices_mm } => vertices_mm.iter_mut().flatten().for_each(|value| *value *= factor),
        ShapeSpec::HalfPlane { offset_mm, .. } => *offset_mm *= factor,
        ShapeSpec::Intersection { shapes } => shapes.iter_mut().for_each(|inner| scale_shape(inner, factor)),
    }
}
