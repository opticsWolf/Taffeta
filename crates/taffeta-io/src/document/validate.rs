//! Structural checks that go beyond what a shape schema can say.
//!
//! The JSON Schema catches typos and wrong types; these checks catch documents
//! that are well-formed but contradictory — a fringe count next to a radius
//! tolerance, a datum that is not declared, a relation cycle, an interface that
//! cements a part to itself.
//!
//! Errors mean the document cannot be loaded. Warnings mean it loads, but the
//! author almost certainly meant something else.

use std::collections::{BTreeMap, BTreeSet};

use super::assembly::{AssemblyDocument, ComponentRef, InstanceTolerances, InterfaceKind, SurfaceAddress};
use super::component::{ApertureSpec, ComponentDocument, GeometrySpec, InteractionSpec, ShapeSpec, SurfaceSpec};
use super::tolerances::{
    CoatingRequirement, CoatingSpec, Imperfections, SlopeTolerances, SurfaceTolerances, TestArea, WavefrontTolerances,
};

/// How serious a diagnostic is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Severity {
    /// The document cannot be loaded.
    Error,
    /// The document loads, but something probably disagrees with intent.
    Warning,
}

/// One finding.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Diagnostic {
    /// Severity.
    pub severity: Severity,
    /// Stable code, so tests and tooling can match without parsing prose.
    pub code: &'static str,
    /// Where the problem is, as a dotted path.
    pub path: String,
    /// What is wrong.
    pub message: String,
}

impl Diagnostic {
    pub(crate) fn error(code: &'static str, path: impl Into<String>, message: impl Into<String>) -> Self {
        Self {
            severity: Severity::Error,
            code,
            path: path.into(),
            message: message.into(),
        }
    }

    pub(crate) fn warning(code: &'static str, path: impl Into<String>, message: impl Into<String>) -> Self {
        Self {
            severity: Severity::Warning,
            code,
            path: path.into(),
            message: message.into(),
        }
    }

    /// Whether this finding blocks loading.
    #[must_use]
    pub fn is_error(&self) -> bool {
        self.severity == Severity::Error
    }
}

/// Checks a component document.
#[must_use]
pub fn validate_component(doc: &ComponentDocument) -> Vec<Diagnostic> {
    let mut out = Vec::new();
    let last = doc.surfaces.len().saturating_sub(1);

    for (i, surface) in doc.surfaces.iter().enumerate() {
        let path = format!("surfaces[{i}]");
        let is_last = i == last;
        match (surface.to_next_mm, is_last) {
            (None, false) => out.push(Diagnostic::error(
                "E001",
                format!("{path}.to_next_mm"),
                "every surface but the last needs a distance to the next one",
            )),
            (Some(_), true) => out.push(Diagnostic::error(
                "E002",
                format!("{path}.to_next_mm"),
                "the last surface has no next surface in this component",
            )),
            _ => {}
        }
        match (surface.medium_after.is_some(), is_last) {
            (false, false) => out.push(Diagnostic::error(
                "E003",
                format!("{path}.medium_after"),
                "the medium between this surface and the next is missing; an assembly interface may override it, but it cannot invent it",
            )),
            (true, true) => out.push(Diagnostic::error(
                "E004",
                format!("{path}.medium_after"),
                "the last surface has nothing after it inside this component",
            )),
            _ => {}
        }
        check_surface_numbers(&path, surface, &mut out);
        if let Some(tolerances) = &surface.tolerances {
            check_surface_tolerances(&path, tolerances, &doc.datums, surface.aperture.as_ref(), &mut out);
        }
        if let Some(coating_spec) = &surface.coating_spec {
            if matches!(surface.interaction, InteractionSpec::Absorbing { .. }) {
                out.push(Diagnostic::warning(
                    "W015",
                    format!("{path}.coating_spec"),
                    "an absorbing surface ends the ray at the face, so no stack is evaluated and a coating requirement on it has nothing to hold; blackening is an interaction, not a coating",
                ));
            }
            check_coating_spec(
                &format!("{path}.coating_spec"),
                coating_spec,
                surface.aperture.as_ref(),
                &mut out,
            );
        }
        check_bulk_tolerances(
            &format!("{path}.medium_after.tolerances"),
            surface
                .medium_after
                .as_ref()
                .and_then(super::common::MediumRef::tolerances),
            &mut out,
        );
        if let Some(fabrication) = &surface.fabrication {
            check_fabrication(&format!("{path}.fabrication"), fabrication, &mut out);
        }
    }

    check_bulk_tolerances("medium.tolerances", doc.medium.tolerances(), &mut out);
    if let Some(tolerances) = &doc.tolerances
        && let Some(material) = &tolerances.assembly_material
    {
        check_material_imperfections("tolerances.assembly_material", material, &mut out);
    }
    // A component has no clear aperture of its own, so a wavefront area here is not compared
    // with one; each surface's aperture binds its own tolerances.
    if let Some(wavefront) = doc
        .tolerances
        .as_ref()
        .and_then(|tolerances| tolerances.wavefront.as_ref())
    {
        check_wavefront("tolerances.wavefront", wavefront, &mut out);
    }
    if let Some(fabrication) = &doc.fabrication {
        check_fabrication("fabrication", fabrication, &mut out);
    }

    check_unique_surface_ids(doc, &mut out);
    check_component_datums(doc, &mut out);
    check_outline(doc, &mut out);
    out
}

/// Checks that an aperture bounds or blocks something.
fn check_aperture(path: &str, aperture: &ApertureSpec, out: &mut Vec<Diagnostic>) {
    if aperture.outer.is_none() && aperture.obscurations.is_empty() {
        out.push(Diagnostic::error(
            "E047",
            path,
            "an aperture needs an outer boundary, an obscuration or both",
        ));
    }
}

/// Checks where the light comes from and where the image is.
fn check_ends(doc: &AssemblyDocument, out: &mut Vec<Diagnostic>) {
    let mut refuse = |path: &str, message: &str| out.push(Diagnostic::error("E046", path, message));
    if let Some(distance_mm) = doc.object.as_ref().and_then(|object| object.distance_mm)
        && !distance_mm.is_finite()
    {
        refuse(
            "object.distance_mm",
            "the object distance is not finite; omit it for an object at infinity",
        );
    }
    let Some(image) = &doc.image else {
        return;
    };
    match &image.frame {
        Some(frame) if !(finite(&frame.decenter_mm) && finite(&frame.tilt_deg)) => {
            refuse("image.frame", "a decenter or tilt is not finite");
        }
        None if image.geometry.is_some() || image.aperture.is_some() => {
            refuse("image", "an image surface with a shape or an aperture needs a `frame`");
        }
        _ => {}
    }
    if let Some(geometry) = &image.geometry {
        check_geometry("image.geometry", geometry, out);
    }
    if let Some(aperture) = &image.aperture {
        check_aperture("image.aperture", aperture, out);
    }
}

/// Checks the numbers of a surface's shape, physics, placement and gradient.
fn check_surface_numbers(path: &str, surface: &SurfaceSpec, out: &mut Vec<Diagnostic>) {
    check_geometry(&format!("{path}.geometry"), &surface.geometry, out);
    if let Some(aperture) = &surface.aperture {
        check_aperture(&format!("{path}.aperture"), aperture, out);
    }
    let mut physics = |message: &str| {
        out.push(Diagnostic::error("E044", format!("{path}.interaction"), message));
    };
    match &surface.interaction {
        InteractionSpec::ThinLens { focal_length_mm } if focal_length_mm.is_nan() || *focal_length_mm == 0.0 => {
            physics("a thin lens needs a non-zero focal length");
        }
        InteractionSpec::Diffractive { grating, .. } if !(grating.period_mm.is_finite() && grating.period_mm > 0.0) => {
            physics("a grating needs a positive period");
        }
        InteractionSpec::DiffractiveLens {
            coefficients_rad,
            norm_radius_mm,
            ..
        } if !(positive(*norm_radius_mm) && finite(coefficients_rad)) => {
            physics("a diffractive lens needs a positive norm radius and finite coefficients");
        }
        _ => {}
    }
    if let Some(frame) = &surface.frame
        && !(finite(&frame.decenter_mm) && finite(&frame.tilt_deg))
    {
        out.push(Diagnostic::error(
            "E044",
            format!("{path}.frame"),
            "a decenter or tilt is not finite",
        ));
    }
    if let Some(gradient) = &surface.gradient_after {
        if surface.medium_after.is_none() {
            out.push(Diagnostic::error(
                "E045",
                format!("{path}.gradient_after"),
                "a gradient needs `medium_after`, which gives the index at the vertex",
            ));
        }
        if ![&gradient.radial_even, &gradient.x, &gradient.y, &gradient.z]
            .iter()
            .all(|terms| finite(terms))
            || !gradient.radial_linear.is_finite()
        {
            out.push(Diagnostic::error(
                "E044",
                format!("{path}.gradient_after"),
                "a gradient coefficient is not finite",
            ));
        }
    }
}

fn finite(values: &[f64]) -> bool {
    values.iter().all(|value| value.is_finite())
}

fn positive(value: f64) -> bool {
    value.is_finite() && value > 0.0
}

/// Checks the numbers of a shape that no radius convention covers.
fn check_geometry(path: &str, geometry: &GeometrySpec, out: &mut Vec<Diagnostic>) {
    let message = match geometry {
        GeometrySpec::Zernike {
            norm_radius_mm,
            coefficients,
            ..
        }
        | GeometrySpec::ZernikeDeparture {
            norm_radius_mm,
            coefficients,
            ..
        } => {
            if !positive(*norm_radius_mm) {
                Some("a Zernike surface needs a positive normalization radius")
            } else if coefficients.iter().any(|term| term.noll == 0) {
                Some("Noll indices start at 1")
            } else {
                None
            }
        }
        GeometrySpec::ForbesQcon { r_max_mm, .. } | GeometrySpec::ForbesQbfs { r_max_mm, .. } => {
            (!positive(*r_max_mm)).then_some("a Forbes surface needs a positive normalization radius")
        }
        GeometrySpec::Axicon { slope, tip_radius_mm } => {
            (!(slope.is_finite() && *slope != 0.0 && tip_radius_mm.is_finite()))
                .then_some("an axicon needs a non-zero slope and a finite tip radius")
        }
        GeometrySpec::AcylindricalRoof { slope, .. } => {
            (!(slope.is_finite() && *slope >= 0.0)).then_some("a roof slope cannot be negative")
        }
        _ => None,
    };
    if let Some(message) = message {
        out.push(Diagnostic::error("E044", path, message));
    }
    if let GeometrySpec::ZernikeDeparture { base, .. } = geometry {
        check_geometry(&format!("{path}.base"), base, out);
    }
}

/// Checks an ISO 10110-8 texture block: the deprecated alias (`W013`), the two
/// ways of stating one roughness (`E033`), and every stated band (`E032`).
fn check_texture(path: &str, texture: &super::tolerances::Texture, out: &mut Vec<Diagnostic>) {
    if texture.rq_nm.is_some() {
        out.push(Diagnostic::warning(
            "W013",
            format!("{path}.rq_nm"),
            "rq_nm is a deprecated alias of roughness with a parameter of Rq, and it states no spatial-frequency band, so a measurement cannot be checked against it; it will be removed, so use the roughness block",
        ));
    }
    if texture.rq_nm.is_some() && texture.roughness.is_some() {
        out.push(Diagnostic::error(
            "E033",
            format!("{path}.roughness"),
            "rq_nm and a roughness block state the same surface's roughness; the alias is the older form of that one limit, so keep the roughness block",
        ));
    }
    let mut bands = Vec::new();
    if let Some(band) = texture.roughness.and_then(|roughness| roughness.band_per_mm) {
        bands.push(("roughness", band));
    }
    if let Some(band) = texture.waviness.and_then(|waviness| waviness.band_per_mm) {
        bands.push(("waviness", band));
    }
    if let Some(band) = texture.psd.and_then(|psd| psd.band_per_mm) {
        bands.push(("psd", band));
    }
    if let Some(band) = texture.rms_slope_urad.and_then(|slope| slope.band_per_mm) {
        bands.push(("rms_slope_urad", band));
    }
    for (name, [min, max]) in bands {
        if !super::tolerances::band_is_ordered([min, max]) {
            out.push(Diagnostic::error(
                "E032",
                format!("{path}.{name}.band_per_mm"),
                format!(
                    "ISO 10110-8 states a spatial-frequency band in 1/mm as [f_min, f_max] with 0 <= f_min < f_max; this one is [{min}, {max}]"
                ),
            ));
        }
    }
}

/// Checks one ISO 10110-18 material block: the finished-part codes it carries
/// inline, and the raw-blank block beside them.
fn check_bulk_tolerances(path: &str, tolerances: Option<&super::common::BulkTolerances>, out: &mut Vec<Diagnostic>) {
    let Some(tolerances) = tolerances else {
        return;
    };
    check_material_imperfections(path, &tolerances.imperfections, out);
    if let Some(blank) = &tolerances.blank {
        check_material_imperfections(&format!("{path}.blank"), blank, out);
    }
}

/// Checks one scope's material imperfections: the two striae methods (`E030`)
/// and a code both exempted and stated (`E031`).
fn check_material_imperfections(
    path: &str,
    imperfections: &super::common::MaterialImperfections,
    out: &mut Vec<Diagnostic>,
) {
    if imperfections.states_both_striae_methods() {
        out.push(Diagnostic::error(
            "E030",
            path,
            "ISO 10110-18 states one striae requirement by one of two methods, a density class in striae_class or a wavefront-deviation class in striae_wavefront_class; both at once states one requirement twice, so keep one",
        ));
    }
    for code in imperfections.exemptions_with_a_value() {
        out.push(Diagnostic::error(
            "E031",
            format!("{path}.no_requirement"),
            format!(
                "no_requirement names {}, which this block also gives a value; \"no requirement\" is a positive statement, so a code either carries a value or is exempt, not both",
                no_requirement_name(code)
            ),
        ));
    }
}

/// The JSON name of a `no_requirement` code, for a message a drawing reader can
/// match against the document.
fn no_requirement_name(code: super::common::NoRequirementCode) -> &'static str {
    use super::common::NoRequirementCode;
    match code {
        NoRequirementCode::StressBirefringence => "stress_birefringence",
        NoRequirementCode::Bubbles => "bubbles",
        NoRequirementCode::Inhomogeneity => "inhomogeneity",
        NoRequirementCode::Striae => "striae",
    }
}

/// Checks an ISO 10110-1 chamfer: one width in one of its two forms (`E034`),
/// and a width that is a width (`E035`).
fn check_fabrication(path: &str, fabrication: &super::common::Fabrication, out: &mut Vec<Diagnostic>) {
    let Some(chamfer) = &fabrication.chamfer else {
        return;
    };
    let path = format!("{path}.chamfer");
    if !chamfer.states_one_width() {
        let message = if chamfer.face_width_mm.is_some() {
            "a chamfer states its width once: this one gives face_width_mm and face_width_range_mm, which are two statements of one width, so keep one"
        } else {
            "a chamfer needs a width: give face_width_mm, or face_width_range_mm for the range a protective chamfer is drawn with, for example [0.2, 0.5]"
        };
        out.push(Diagnostic::error("E034", path.clone(), message));
    }
    match (chamfer.face_width_mm, chamfer.face_width_range_mm) {
        (Some(width), _) if width < 0.0 => out.push(Diagnostic::error(
            "E035",
            format!("{path}.face_width_mm"),
            format!("a face width is a length in mm and cannot be negative; this one is {width}"),
        )),
        (_, Some([min, max])) if min < 0.0 || min > max => out.push(Diagnostic::error(
            "E035",
            format!("{path}.face_width_range_mm"),
            format!("a chamfer range is [min, max] in mm with 0 <= min <= max; this one is [{min}, {max}]"),
        )),
        _ => {}
    }
}

/// Checks an ISO 10110-7 imperfection block: the two allowances that still have
/// a deprecated free-text form (`W012`), and the area it is inspected over.
fn check_imperfections(
    path: &str,
    imperfections: &Imperfections,
    aperture: Option<&ApertureSpec>,
    out: &mut Vec<Diagnostic>,
) {
    for (name, allowance) in [
        ("coating_blemish", &imperfections.coating_blemish),
        ("long_scratches", &imperfections.long_scratches),
    ] {
        if let Some(super::tolerances::ImperfectionAllowance::Legacy(text)) = allowance {
            out.push(Diagnostic::warning(
                "W012",
                format!("{path}.{name}"),
                format!(
                    "{name} is a free-text string (\"{text}\"); that form is deprecated and will be removed, so state it as a count and a grade, {{\"count\": N, \"grade_mm\": A}}"
                ),
            ));
        }
    }
    if let Some(area) = &imperfections.area {
        check_test_area(&format!("{path}.area"), area, aperture, out);
    }
}

/// Checks a test area: that it states one of its two forms (`E036`), and whether
/// the region it names fits inside the surface's clear aperture (`W014`).
fn check_test_area(path: &str, area: &TestArea, aperture: Option<&ApertureSpec>, out: &mut Vec<Diagnostic>) {
    if !area.states_one_form() {
        let message = if area.shape.is_some() {
            "a test area states its region once: this one gives both a shape and a subaperture_diameter_mm, which are two different regions, so keep one"
        } else {
            "a test area needs a region: give a shape in surface-local x/y, or a subaperture_diameter_mm for a circular patch inside the aperture"
        };
        out.push(Diagnostic::error("E036", path.to_owned(), message));
    } else if area.all_subapertures && area.subaperture_diameter_mm.is_none() {
        out.push(Diagnostic::error(
            "E036",
            path.to_owned(),
            "all_subapertures belongs to the subaperture form: it says the tolerance holds in every patch of subaperture_diameter_mm, and this area states a shape instead",
        ));
    }
    let Some(aperture) = aperture else {
        // No clear aperture is stated, so there is nothing for the area to fit inside.
        return;
    };
    let subaperture_shape;
    let (region, decenter_mm) = if let Some(shape) = &area.shape {
        (shape, area.decenter_mm)
    } else if let Some((diameter, centre)) = area.subaperture() {
        subaperture_shape = ShapeSpec::Circle {
            radius_mm: diameter / 2.0,
        };
        (&subaperture_shape, Some(centre))
    } else {
        return;
    };
    // The area is in surface-local x/y and so is the aperture: a region centred on the axis of
    // an aperture that is itself decentred is off that aperture's centre.
    let [ax, ay] = aperture.decenter_mm.unwrap_or([0.0, 0.0]);
    let relative = decenter_mm.map(|[dx, dy]| [dx - ax, dy - ay]);
    if let Some(outer) = &aperture.outer
        && let Some(overhang) = overhang(region, relative, outer, "the test area", "the clear aperture")
    {
        out.push(Diagnostic::warning(
            "W014",
            path.to_owned(),
            format!(
                "the test area reaches beyond the surface's clear aperture: {overhang}; a shop may deliberately test a larger area, which is why this is a warning rather than an error"
            ),
        ));
    }
}

/// Checks an ISO 10110-5 slope tolerance: that it states a value (`E037`), and
/// that its sampling geometry is a geometry (`E038`).
fn check_slope(path: &str, slope: &SlopeTolerances, aperture: Option<&ApertureSpec>, out: &mut Vec<Diagnostic>) {
    if slope.peak.is_none() && slope.rms.is_none() {
        out.push(Diagnostic::error(
            "E037",
            path.to_owned(),
            "a slope tolerance states a maximum of peak and rms, or both, each greater than zero; this one states neither",
        ));
    }
    let unit = slope.unit.symbol();
    for (name, value) in [("peak", slope.peak), ("rms", slope.rms)] {
        if let Some(value) = value
            && !(value.is_finite() && value > 0.0)
        {
            out.push(Diagnostic::error(
                "E037",
                format!("{path}.{name}"),
                format!("a slope deviation is a positive angle in {unit}, and this {name} is {value}"),
            ));
        }
    }
    let length = slope.sampling_length_mm;
    if !(length.is_finite() && length > 0.0) {
        out.push(Diagnostic::error(
            "E038",
            format!("{path}.sampling_length_mm"),
            format!("a slope value is taken over a sampling length in mm greater than zero; this one is {length}"),
        ));
    }
    if let Some(interval) = slope.sampling_interval_mm
        && !(interval.is_finite() && interval > 0.0 && interval < length)
    {
        out.push(Diagnostic::error(
            "E038",
            format!("{path}.sampling_interval_mm"),
            format!(
                "the sampling interval is the spacing between samples in mm: it is greater than zero and shorter than the sampling length of {length} mm, and this one is {interval}"
            ),
        ));
    }
    if let Some(area) = &slope.area {
        check_test_area(&format!("{path}.area"), area, aperture, out);
    }
}

/// Checks an ISO 10110-14 wavefront block: that it states a value (`E039`), and
/// that its target Zernike table names each term once (`E040`).
fn check_wavefront(path: &str, wavefront: &WavefrontTolerances, out: &mut Vec<Diagnostic>) {
    if !wavefront.states_a_value() {
        out.push(Diagnostic::error(
            "E039",
            path.to_owned(),
            "a wavefront specification states at least one value: power_nm (code A), irregularity_nm (code B), rot_sym_nm (code C), or rms_t_nm, rms_i_nm and rms_a_nm. The wavelength and the test geometry say how it is measured, not how large it may be",
        ));
    }
    for (i, term) in wavefront.target_zernike_nm.iter().enumerate() {
        if term.noll < 1 {
            out.push(Diagnostic::error(
                "E040",
                format!("{path}.target_zernike_nm[{i}].noll"),
                "a Noll index counts from 1; 0 names no Zernike term",
            ));
        }
    }
    if let Some(noll) = wavefront.duplicate_noll() {
        out.push(Diagnostic::error(
            "E040",
            format!("{path}.target_zernike_nm"),
            format!("Noll index {noll} is stated more than once; one term has one coefficient, so the repeated index is a second value for the same number"),
        ));
    }
}

/// Checks an ISO 10110-9 coating requirement: that it states its numbers
/// (`E042`) and that each one is in range (`E041`).
fn check_coating_spec(path: &str, spec: &CoatingSpec, aperture: Option<&ApertureSpec>, out: &mut Vec<Diagnostic>) {
    if spec.requirements.is_empty() {
        out.push(Diagnostic::error(
            "E042",
            format!("{path}.requirements"),
            "a coating requirement states at least one limit; with none the drawing names a coating without saying what it must do",
        ));
    }
    for (i, requirement) in spec.requirements.iter().enumerate() {
        let path = format!("{path}.requirements[{i}]");
        if !(0.0..=100.0).contains(&requirement.value_pct) {
            out.push(Diagnostic::error(
                "E041",
                format!("{path}.value_pct"),
                format!(
                    "a coating limit is a percentage from 0 to 100; this one is {}",
                    requirement.value_pct
                ),
            ));
        }
        if !CoatingRequirement::band_is_ordered(requirement.band_nm) {
            let [min, max] = requirement.band_nm;
            out.push(Diagnostic::error(
                "E041",
                format!("{path}.band_nm"),
                format!(
                    "a wavelength band in nm is [min, max] with 0 < min <= max, and equal ends state a single line; this one is [{min}, {max}]"
                ),
            ));
        }
        if !(requirement.aoi_deg >= 0.0 && requirement.aoi_deg < 90.0) {
            out.push(Diagnostic::error(
                "E041",
                format!("{path}.aoi_deg"),
                format!(
                    "an angle of incidence is in degrees from 0 up to but not including 90; this one is {}",
                    requirement.aoi_deg
                ),
            ));
        }
    }
    if let Some(area) = &spec.area {
        check_test_area(&format!("{path}.area"), area, aperture, out);
    }
    if let Some(imperfections) = &spec.imperfections {
        check_imperfections(&format!("{path}.imperfections"), imperfections, aperture, out);
    }
}

fn check_surface_tolerances(
    path: &str,
    tolerances: &SurfaceTolerances,
    datums: &super::common::Datums,
    aperture: Option<&ApertureSpec>,
    out: &mut Vec<Diagnostic>,
) {
    if let Some(centering) = &tolerances.centering
        && !datums.contains_key(&centering.datum_ref)
    {
        out.push(Diagnostic::error(
            "E005",
            format!("{path}.tolerances.centering.datum_ref"),
            format!(
                "datum {} is not declared in this document's datums; a tilt or decenter without a reference axis is meaningless",
                centering.datum_ref
            ),
        ));
    }
    if tolerances.double_counts_radius() {
        out.push(Diagnostic::error(
            "E006",
            format!("{path}.tolerances"),
            "ISO 10110-5 forbids a power tolerance next to a dimensional radius tolerance, in fringes or in nm: the same radius error would be counted twice",
        ));
    }
    if let Some(form) = &tolerances.form {
        // One code, one unit: a fringe count and a height in nm are two statements of the same
        // limit, and a reader would have to choose. The schema rejects the pair; this catches a
        // document built through the API.
        for (code, fringes, nanometres) in [
            ("A", form.power_fringes, form.power_nm),
            ("B", form.irregularity_fringes, form.irregularity_nm),
            ("C", form.rot_sym_fringes, form.rot_sym_nm),
        ] {
            if fringes.is_some() && nanometres.is_some() {
                out.push(Diagnostic::error(
                    "E029",
                    format!("{path}.tolerances.form"),
                    format!(
                        "ISO 10110-5 code {code} is stated twice, in fringes and in nm; one code takes one unit, and nanometres are the preferred one"
                    ),
                ));
            }
        }
        let has_fringes =
            form.power_fringes.is_some() || form.irregularity_fringes.is_some() || form.rot_sym_fringes.is_some();
        if has_fringes && form.test_wavelength_nm.is_none() {
            out.push(Diagnostic::warning(
                "W001",
                format!("{path}.tolerances.form.test_wavelength_nm"),
                "fringe counts inherit the document's test wavelength; say so per surface when the shop tests at another line",
            ));
        }
        if let Some(area) = &form.area {
            check_test_area(&format!("{path}.tolerances.form.area"), area, aperture, out);
        }
    }
    // Part 5 states slope as a separate callout, and the 2026 edition adds the 2-D form.
    if let Some(slope) = &tolerances.slope {
        check_slope(&format!("{path}.tolerances.slope"), slope, aperture, out);
    }
    if let Some(imperfections) = &tolerances.imperfections {
        check_imperfections(
            &format!("{path}.tolerances.imperfections"),
            imperfections,
            aperture,
            out,
        );
    }
    if let Some(texture) = &tolerances.texture {
        check_texture(&format!("{path}.tolerances.texture"), texture, out);
    }
    if let Some(lidt) = &tolerances.lidt {
        let needs_pulse = matches!(lidt.mode, super::tolerances::LidtMode::Pulsed);
        match (lidt.pulse_ns.is_some(), needs_pulse) {
            (false, true) => out.push(Diagnostic::error(
                "E007",
                format!("{path}.tolerances.lidt.pulse_ns"),
                "a pulsed LIDT needs a pulse duration",
            )),
            (true, false) => out.push(Diagnostic::error(
                "E008",
                format!("{path}.tolerances.lidt.pulse_ns"),
                "a continuous-wave LIDT has no pulse duration",
            )),
            _ => {}
        }
    }
    let names_standard = tolerances.standard.is_some();
    let has_any = tolerances.radius_mm.is_some()
        || tolerances.to_next_mm.is_some()
        || tolerances.form.is_some()
        || tolerances.slope.is_some()
        || tolerances.imperfections.is_some();
    if !names_standard && has_any {
        out.push(Diagnostic::warning(
            "W002",
            format!("{path}.tolerances.standard"),
            "tolerances are present without naming ISO 10110",
        ));
    }
}

fn check_unique_surface_ids(doc: &ComponentDocument, out: &mut Vec<Diagnostic>) {
    let mut seen = BTreeSet::new();
    for (i, surface) in doc.surfaces.iter().enumerate() {
        if let Some(id) = &surface.id
            && !seen.insert(id.clone())
        {
            out.push(Diagnostic::error(
                "E009",
                format!("surfaces[{i}].id"),
                format!("surface id {id} appears more than once"),
            ));
        }
    }
}

fn check_component_datums(doc: &ComponentDocument, out: &mut Vec<Diagnostic>) {
    for (name, datum) in &doc.datums {
        if let super::common::Datum::SurfaceAxis { surface } = datum
            && *surface >= doc.surfaces.len()
        {
            out.push(Diagnostic::error(
                "E010",
                format!("datums.{name}.surface"),
                format!(
                    "datum {name} names surface {surface}, but this component has {} surfaces",
                    doc.surfaces.len()
                ),
            ));
        }
    }
    for name in doc.datums.keys() {
        let referenced = doc.surfaces.iter().any(|s| {
            s.tolerances
                .as_ref()
                .and_then(|t| t.centering.as_ref())
                .is_some_and(|c| &c.datum_ref == name)
        });
        if !referenced {
            out.push(Diagnostic::warning(
                "W003",
                format!("datums.{name}"),
                "datum is declared but no tolerance refers to it",
            ));
        }
    }
}

/// Checks the nominal outline against the surface apertures, and the diameter
/// tolerance against the outline it tolerances.
fn check_outline(doc: &ComponentDocument, out: &mut Vec<Diagnostic>) {
    let has_diameter_tolerance = doc
        .tolerances
        .as_ref()
        .is_some_and(|tolerances| tolerances.diameter_mm.is_some());
    match &doc.outline {
        Some(outline) => {
            for (i, surface) in doc.surfaces.iter().enumerate() {
                let Some(aperture) = &surface.aperture else {
                    continue;
                };
                let Some(outer) = &aperture.outer else {
                    continue;
                };
                if let Some(overhang) = overhang(
                    outer,
                    aperture.decenter_mm,
                    &outline.shape,
                    "the surface's effective aperture",
                    "the outline",
                ) {
                    out.push(Diagnostic::error(
                        "E028",
                        format!("surfaces[{i}].aperture.outer"),
                        format!(
                            "the surface's effective aperture extends beyond the part outline: {overhang}; the outline is the part diameter a drawing calls out, and an aperture is the clear area of one surface"
                        ),
                    ));
                }
            }
        }
        None if has_diameter_tolerance => out.push(Diagnostic::warning(
            "W011",
            "tolerances.diameter_mm",
            "a diameter is toleranced but the component states no outline, so the tolerance has no nominal value to apply to",
        )),
        None => {}
    }
}

/// An axis-aligned box, infinite on the sides that bound nothing.
#[derive(Debug, Clone, Copy)]
struct Bounds {
    min_x: f64,
    max_x: f64,
    min_y: f64,
    max_y: f64,
}

impl Bounds {
    /// The whole plane, for a region nothing bounds.
    const UNBOUNDED: Self = Self {
        min_x: f64::NEG_INFINITY,
        max_x: f64::INFINITY,
        min_y: f64::NEG_INFINITY,
        max_y: f64::INFINITY,
    };

    /// The empty box, which widens to the first point folded into it.
    const EMPTY: Self = Self {
        min_x: f64::INFINITY,
        max_x: f64::NEG_INFINITY,
        min_y: f64::INFINITY,
        max_y: f64::NEG_INFINITY,
    };

    /// The common part of two boxes. A region's box is a superset of the region,
    /// so this stays a superset of the intersection.
    fn intersect(self, other: Self) -> Self {
        Self {
            min_x: self.min_x.max(other.min_x),
            max_x: self.max_x.min(other.max_x),
            min_y: self.min_y.max(other.min_y),
            max_y: self.max_y.min(other.max_y),
        }
    }

    /// The same box, moved by an aperture decenter.
    fn shifted(self, decenter_mm: Option<[f64; 2]>) -> Self {
        let [dx, dy] = decenter_mm.unwrap_or([0.0, 0.0]);
        Self {
            min_x: self.min_x + dx,
            max_x: self.max_x + dx,
            min_y: self.min_y + dy,
            max_y: self.max_y + dy,
        }
    }
}

/// The axis-aligned box a shape occupies.
fn bounds(shape: &super::component::ShapeSpec) -> Bounds {
    use super::component::ShapeSpec;
    match shape {
        ShapeSpec::Circle { radius_mm } => Bounds {
            min_x: -radius_mm,
            max_x: *radius_mm,
            min_y: -radius_mm,
            max_y: *radius_mm,
        },
        ShapeSpec::Rectangle {
            half_width_mm,
            half_height_mm,
        } => Bounds {
            min_x: -half_width_mm,
            max_x: *half_width_mm,
            min_y: -half_height_mm,
            max_y: *half_height_mm,
        },
        ShapeSpec::Ellipse {
            semi_axis_x_mm,
            semi_axis_y_mm,
        } => Bounds {
            min_x: -semi_axis_x_mm,
            max_x: *semi_axis_x_mm,
            min_y: -semi_axis_y_mm,
            max_y: *semi_axis_y_mm,
        },
        // Start from the empty box (min at +inf, max at -inf) so the vertices set the extent.
        ShapeSpec::Polygon { vertices_mm } => vertices_mm.iter().fold(Bounds::EMPTY, |mut box_, vertex| {
            box_.min_x = box_.min_x.min(vertex[0]);
            box_.max_x = box_.max_x.max(vertex[0]);
            box_.min_y = box_.min_y.min(vertex[1]);
            box_.max_y = box_.max_y.max(vertex[1]);
            box_
        }),
        // A half-plane is unbounded unless its normal lies along an axis, so normally it bounds
        // nothing and the bounded shapes of an intersection carry the extent. Comparing boxes is
        // a superset test either way: it can miss a corner that pokes out, never invent one, apart
        // from a rotated cut whose partner is larger than the outline.
        ShapeSpec::HalfPlane { normal_deg, offset_mm } => {
            let (sin, cos) = normal_deg.to_radians().sin_cos();
            let mut box_ = Bounds::UNBOUNDED;
            // sin and cos of an exact right angle are not exactly zero, so the axis case needs a
            // tolerance rather than an equality.
            const ALONG_AN_AXIS: f64 = 1e-12;
            if cos.abs() <= ALONG_AN_AXIS {
                let bound = offset_mm / sin;
                if sin > 0.0 {
                    box_.max_y = bound;
                } else {
                    box_.min_y = bound;
                }
            } else if sin.abs() <= ALONG_AN_AXIS {
                let bound = offset_mm / cos;
                if cos > 0.0 {
                    box_.max_x = bound;
                } else {
                    box_.min_x = bound;
                }
            }
            box_
        }
        ShapeSpec::Intersection { shapes } => shapes
            .iter()
            .fold(Bounds::UNBOUNDED, |box_, shape| box_.intersect(bounds(shape))),
    }
}

/// Describes how an aperture reaches past the outline, when it does.
///
/// A circle inside a circle is decided exactly, because that is the round part
/// every drawing starts from; any other pair of shapes is decided on their
/// bounding boxes. `inner` and `outer` name the two regions in the message, so
/// the same comparison serves the part outline (`E028`) and a test area inside
/// one surface's clearance (`W014`).
fn overhang(
    inner: &ShapeSpec,
    decenter_mm: Option<[f64; 2]>,
    outer: &ShapeSpec,
    inner_name: &str,
    outer_name: &str,
) -> Option<String> {
    if let (ShapeSpec::Circle { radius_mm: aperture_r }, ShapeSpec::Circle { radius_mm: outline_r }) = (inner, outer) {
        let [dx, dy] = decenter_mm.unwrap_or([0.0, 0.0]);
        let offset = dx.hypot(dy);
        return (offset + aperture_r > *outline_r).then(|| {
            format!(
                "{inner_name} is a circle of radius {aperture_r} mm decentred by {offset} mm, so it reaches {:.4} mm from the axis, and {outer_name} is a circle of radius {outline_r} mm",
                offset + aperture_r
            )
        });
    }
    let aperture_box = bounds(inner).shifted(decenter_mm);
    let outline_box = bounds(outer);
    let outside = aperture_box.min_x < outline_box.min_x
        || aperture_box.max_x > outline_box.max_x
        || aperture_box.min_y < outline_box.min_y
        || aperture_box.max_y > outline_box.max_y;
    outside.then(|| {
        format!(
            "{inner_name} box spans x {:.4} to {:.4} mm and y {:.4} to {:.4} mm, {outer_name} box x {:.4} to {:.4} mm and y {:.4} to {:.4} mm",
            aperture_box.min_x,
            aperture_box.max_x,
            aperture_box.min_y,
            aperture_box.max_y,
            outline_box.min_x,
            outline_box.max_x,
            outline_box.min_y,
            outline_box.max_y
        )
    })
}

/// Checks an assembly document without resolving the components it names.
#[must_use]
pub fn validate_assembly(doc: &AssemblyDocument) -> Vec<Diagnostic> {
    validate_assembly_with(doc, &|_| None)
}

/// Checks an assembly, resolving components when the caller can.
///
/// The resolver maps a [`ComponentRef`] to the component it names. Returning
/// `None` downgrades surface-address checks to a warning instead of guessing.
///
/// The errors of each component are part of the result, under
/// `instances[i].component`. A component that several instances name is reported
/// once, at the first. Its warnings are left to [`validate_component`].
#[must_use]
pub fn validate_assembly_with(
    doc: &AssemblyDocument,
    resolve: &dyn Fn(&ComponentRef) -> Option<ComponentDocument>,
) -> Vec<Diagnostic> {
    let mut out = Vec::new();
    check_instance_ids(doc, &mut out);
    check_placement(doc, &mut out);
    check_relation_graph(doc, &mut out);
    check_interfaces(doc, &mut out);
    check_instance_datums(doc, &mut out);
    check_groups(doc, &mut out);
    check_mounting_numbers(doc, &mut out);
    check_addresses(doc, resolve, &mut out);
    check_light_path(doc, resolve, &mut out);
    super::scenarios::check_scenarios(doc, &mut out);
    check_ends(doc, &mut out);
    if let Some(fabrication) = &doc.fabrication {
        check_fabrication("fabrication", fabrication, &mut out);
    }
    if let Some(wavefront) = doc
        .tolerances
        .as_ref()
        .and_then(|tolerances| tolerances.wavefront.as_ref())
    {
        check_wavefront("tolerances.wavefront", wavefront, &mut out);
    }
    for (i, instance) in doc.instances.iter().enumerate() {
        if let Some(fabrication) = &instance.fabrication {
            check_fabrication(&format!("instances[{i}].fabrication"), fabrication, &mut out);
        }
    }
    check_components(doc, resolve, &mut out);
    // The resolver is the second opinion: it derives the frames and reports what the structural
    // checks cannot see. A code already reported for the same path is not repeated, because a
    // cycle found by both passes is one finding, not two.
    let resolved = super::placement::resolve_placements(doc, resolve);
    for diagnostic in resolved.diagnostics {
        let known = out
            .iter()
            .any(|seen| seen.code == diagnostic.code && seen.path == diagnostic.path);
        if !known {
            out.push(diagnostic);
        }
    }
    out
}

/// The errors of the components themselves. Embedded ones need no resolver.
fn check_components(
    doc: &AssemblyDocument,
    resolve: &dyn Fn(&ComponentRef) -> Option<ComponentDocument>,
    out: &mut Vec<Diagnostic>,
) {
    for (i, instance) in doc.instances.iter().enumerate() {
        let reference = &instance.component;
        let diagnostics = if let ComponentRef::Inline { inline } = reference {
            validate_component(inline)
        } else if doc.instances[..i].iter().any(|earlier| earlier.component == *reference) {
            continue;
        } else {
            resolve(reference).as_ref().map(validate_component).unwrap_or_default()
        };
        out.extend(diagnostics.into_iter().filter(Diagnostic::is_error).map(|mut error| {
            error.path = format!("instances[{i}].component.{}", error.path);
            error
        }));
    }
}

fn check_instance_ids(doc: &AssemblyDocument, out: &mut Vec<Diagnostic>) {
    let mut seen = BTreeSet::new();
    for (i, instance) in doc.instances.iter().enumerate() {
        if !seen.insert(instance.id.clone()) {
            out.push(Diagnostic::error(
                "E011",
                format!("instances[{i}].id"),
                format!("instance id {} appears more than once", instance.id),
            ));
        }
    }
}

fn check_placement(doc: &AssemblyDocument, out: &mut Vec<Diagnostic>) {
    for (i, instance) in doc.instances.iter().enumerate() {
        let path = format!("instances[{i}]");
        match (&instance.frame, instance.relations.is_empty()) {
            (None, true) => out.push(Diagnostic::error(
                "E014",
                path.clone(),
                "an instance needs a frame or at least one relation to be placed at all",
            )),
            (Some(_), false) => out.push(Diagnostic::warning(
                "W004",
                format!("{path}.frame"),
                "frame and relations are both present: relations decide the placement and the frame is only checked against them",
            )),
            _ => {}
        }
        if instance.relations.len() > 1 {
            out.push(Diagnostic::warning(
                "W005",
                format!("{path}.relations"),
                "more than one relation on an instance: they are applied in written order",
            ));
        }
    }
}

fn check_relation_graph(doc: &AssemblyDocument, out: &mut Vec<Diagnostic>) {
    let ids: BTreeSet<String> = doc.instances.iter().map(|i| i.id.clone()).collect();
    let mut edges: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for (i, instance) in doc.instances.iter().enumerate() {
        for (j, relation) in instance.relations.iter().enumerate() {
            let path = format!("instances[{i}].relations[{j}].to");
            let Some(address) = SurfaceAddress::parse(&relation.to) else {
                out.push(Diagnostic::error(
                    "E012",
                    path,
                    format!(
                        "{} is not an address of the form <instance> or <instance>/<surface>",
                        relation.to
                    ),
                ));
                continue;
            };
            if !ids.contains(&address.instance) {
                out.push(Diagnostic::error(
                    "E013",
                    path,
                    format!("relation names unknown instance {}", address.instance),
                ));
                continue;
            }
            if address.instance == instance.id {
                out.push(Diagnostic::error(
                    "E015",
                    path,
                    "an instance cannot be positioned against itself",
                ));
                continue;
            }
            edges.entry(instance.id.clone()).or_default().push(address.instance);
        }
    }
    if let Some(cycle) = find_cycle(&edges, &ids) {
        out.push(Diagnostic::error(
            "E016",
            "instances",
            format!("relation cycle: {}", cycle.join(" -> ")),
        ));
    }
}

fn find_cycle(edges: &BTreeMap<String, Vec<String>>, ids: &BTreeSet<String>) -> Option<Vec<String>> {
    #[derive(Clone, Copy, PartialEq)]
    enum Mark {
        Open,
        Done,
    }
    fn visit(
        node: &str,
        edges: &BTreeMap<String, Vec<String>>,
        marks: &mut BTreeMap<String, Mark>,
        stack: &mut Vec<String>,
    ) -> Option<Vec<String>> {
        match marks.get(node).copied() {
            Some(Mark::Done) => return None,
            Some(Mark::Open) => {
                let start = stack.iter().position(|n| n == node).unwrap_or(0);
                let mut cycle: Vec<String> = stack[start..].to_vec();
                cycle.push(node.to_owned());
                return Some(cycle);
            }
            None => {}
        }
        marks.insert(node.to_owned(), Mark::Open);
        stack.push(node.to_owned());
        if let Some(next) = edges.get(node) {
            for child in next {
                if let Some(cycle) = visit(child, edges, marks, stack) {
                    return Some(cycle);
                }
            }
        }
        stack.pop();
        marks.insert(node.to_owned(), Mark::Done);
        None
    }

    let mut marks = BTreeMap::new();
    for id in ids {
        let mut stack = Vec::new();
        if let Some(cycle) = visit(id, edges, &mut marks, &mut stack) {
            return Some(cycle);
        }
    }
    None
}

fn check_interfaces(doc: &AssemblyDocument, out: &mut Vec<Diagnostic>) {
    let ids: BTreeSet<&str> = doc.instances.iter().map(|i| i.id.as_str()).collect();
    let mut pairs = BTreeSet::new();
    for (i, interface) in doc.interfaces.iter().enumerate() {
        let path = format!("interfaces[{i}]");
        let mut addressed = Vec::new();
        for (side, text) in interface.between.iter().enumerate() {
            match SurfaceAddress::parse(text) {
                None => out.push(Diagnostic::error(
                    "E017",
                    format!("{path}.between[{side}]"),
                    format!("{text} is not an address of the form <instance>/<surface>"),
                )),
                Some(address) => {
                    if !ids.contains(address.instance.as_str()) {
                        out.push(Diagnostic::error(
                            "E018",
                            format!("{path}.between[{side}]"),
                            format!("unknown instance {}", address.instance),
                        ));
                    }
                    if address.index.is_none() && address.id.is_none() {
                        out.push(Diagnostic::error(
                            "E019",
                            format!("{path}.between[{side}]"),
                            "an interface names faces, not whole instances",
                        ));
                    }
                    addressed.push(address);
                }
            }
        }
        if addressed.len() == 2 && addressed[0].instance == addressed[1].instance {
            out.push(Diagnostic::error(
                "E020",
                format!("{path}.between"),
                "an interface cannot join an instance to itself",
            ));
        }
        if addressed.len() == 2 {
            let mut key = [addressed[0].to_string(), addressed[1].to_string()];
            key.sort();
            if !pairs.insert(key.clone()) {
                out.push(Diagnostic::warning(
                    "W006",
                    format!("{path}.between"),
                    format!("another interface already joins {} and {}", key[0], key[1]),
                ));
            }
        }
        match (interface.kind, interface.cement.is_some()) {
            (InterfaceKind::Cemented, false) => out.push(Diagnostic::error(
                "E021",
                format!("{path}.cement"),
                "a cemented interface needs the cement medium",
            )),
            (InterfaceKind::AirGap, true) => out.push(Diagnostic::warning(
                "W007",
                format!("{path}.cement"),
                "an air gap carries a cement medium; it will be ignored",
            )),
            _ => {}
        }
        check_bulk_tolerances(
            &format!("{path}.cement.tolerances"),
            interface.cement.as_ref().and_then(super::common::MediumRef::tolerances),
            out,
        );
        if let Some(coatings) = &interface.coatings {
            let replace = super::assembly::CoatingPolicy::Replace;
            match (coatings.mode, coatings.replace_with.is_some()) {
                (mode, false) if mode == replace => out.push(Diagnostic::error(
                    "E022",
                    format!("{path}.coatings.replace_with"),
                    "replace mode needs the coating that replaces the authored ones",
                )),
                (mode, true) if mode != replace => out.push(Diagnostic::warning(
                    "W008",
                    format!("{path}.coatings.replace_with"),
                    "replace_with is only read in replace mode",
                )),
                _ => {}
            }
        }
    }
}

fn check_instance_datums(doc: &AssemblyDocument, out: &mut Vec<Diagnostic>) {
    for (i, instance) in doc.instances.iter().enumerate() {
        if let Some(centering) = instance.tolerances.as_ref().and_then(|t| t.centering.as_ref())
            && !doc.datums.contains_key(&centering.datum_ref)
        {
            out.push(Diagnostic::error(
                "E023",
                format!("instances[{i}].tolerances.centering.datum_ref"),
                format!("datum {} is not declared in this assembly", centering.datum_ref),
            ));
        }
    }
    for (i, group) in doc.groups.iter().enumerate() {
        if let Some(centering) = group.tolerances.as_ref().and_then(|t| t.centering.as_ref())
            && !doc.datums.contains_key(&centering.datum_ref)
        {
            out.push(Diagnostic::error(
                "E023",
                format!("groups[{i}].tolerances.centering.datum_ref"),
                format!("datum {} is not declared in this assembly", centering.datum_ref),
            ));
        }
    }
}

/// Group ids, membership, and joints that a group would tear apart.
fn check_groups(doc: &AssemblyDocument, out: &mut Vec<Diagnostic>) {
    let instances: BTreeSet<&str> = doc.instances.iter().map(|i| i.id.as_str()).collect();
    let mut declared: BTreeSet<&str> = BTreeSet::new();
    let mut held: BTreeMap<&str, &str> = BTreeMap::new();
    for (i, group) in doc.groups.iter().enumerate() {
        let path = format!("groups[{i}]");
        if group.id.trim().is_empty() {
            out.push(Diagnostic::error("E048", format!("{path}.id"), "a group needs a name"));
        }
        if instances.contains(group.id.as_str()) || declared.contains(group.id.as_str()) {
            out.push(Diagnostic::error(
                "E048",
                format!("{path}.id"),
                format!("{} already names an instance or a group", group.id),
            ));
        }
        if group.members.is_empty() {
            out.push(Diagnostic::error(
                "E048",
                format!("{path}.members"),
                "a group needs at least one member",
            ));
        }
        for (j, member) in group.members.iter().enumerate() {
            let path = format!("{path}.members[{j}]");
            if !instances.contains(member.as_str()) && !declared.contains(member.as_str()) {
                out.push(Diagnostic::error(
                    "E048",
                    path,
                    format!("{member} is neither an instance nor a group declared before this one"),
                ));
            } else if let Some(other) = held.insert(member, &group.id) {
                out.push(Diagnostic::error(
                    "E048",
                    path,
                    format!("{member} is already a member of {other}"),
                ));
            }
        }
        declared.insert(&group.id);
    }
    // Two parts in one joint are one solid, so they sit in one cell.
    for (i, interface) in doc.interfaces.iter().enumerate() {
        if interface.kind == InterfaceKind::AirGap {
            continue;
        }
        let ends = interface.between.each_ref().map(|text| SurfaceAddress::parse(text));
        if let [Some(a), Some(b)] = &ends
            && held.get(a.instance.as_str()) != held.get(b.instance.as_str())
        {
            out.push(Diagnostic::error(
                "E050",
                format!("interfaces[{i}].between"),
                format!(
                    "{} and {} are joined but not in the same group, so one of them would be torn off",
                    a.instance, b.instance
                ),
            ));
        }
    }
}

/// The numbers of the mounting fields that a tolerance run would use.
///
/// `centering` and `axial_mm` of an instance are older than these checks and
/// stay unchecked here, so that no document that used to load stops loading;
/// the tolerance model refuses unusable numbers in them.
fn check_mounting_numbers(doc: &AssemblyDocument, out: &mut Vec<Diagnostic>) {
    fn common(tolerances: &InstanceTolerances, path: &str, out: &mut Vec<Diagnostic>) {
        if let Some(roll) = tolerances.roll_arcmin
            && !(roll.is_finite() && roll >= 0.0)
        {
            out.push(Diagnostic::error(
                "E049",
                format!("{path}.roll_arcmin"),
                format!("a largest roll is a number of at least zero, got {roll}"),
            ));
        }
        if let Some(pivot) = tolerances.pivot_mm
            && !pivot.is_finite()
        {
            out.push(Diagnostic::error(
                "E049",
                format!("{path}.pivot_mm"),
                format!("the datum point is a finite distance along the axis, got {pivot}"),
            ));
        }
    }
    for (i, instance) in doc.instances.iter().enumerate() {
        if let Some(tolerances) = &instance.tolerances {
            common(tolerances, &format!("instances[{i}].tolerances"), out);
        }
    }
    for (i, group) in doc.groups.iter().enumerate() {
        if let Some(frame) = &group.frame
            && !frame.decenter_mm.iter().chain(&frame.tilt_deg).all(|v| v.is_finite())
        {
            out.push(Diagnostic::error(
                "E049",
                format!("groups[{i}].frame"),
                "a frame needs finite numbers",
            ));
        }
        let Some(tolerances) = &group.tolerances else {
            continue;
        };
        let path = format!("groups[{i}].tolerances");
        common(tolerances, &path, out);
        if let Some(centering) = &tolerances.centering {
            for (field, value) in [
                ("tilt_arcmin", centering.tilt_arcmin),
                ("decenter_mm", centering.decenter_mm),
            ] {
                if let Some(value) = value
                    && !(value.is_finite() && value >= 0.0)
                {
                    out.push(Diagnostic::error(
                        "E049",
                        format!("{path}.centering.{field}"),
                        format!("a centering allowance is a number of at least zero, got {value}"),
                    ));
                }
            }
        }
        if let Some(axial) = &tolerances.axial_mm {
            let (low, high) = (axial.minus_or_symmetric(), axial.plus);
            if !(low.is_finite() && high.is_finite() && low <= high) {
                out.push(Diagnostic::error(
                    "E049",
                    format!("{path}.axial_mm"),
                    format!("the limits must be finite and in order, got {low} and {high}"),
                ));
            }
        }
    }
}

fn check_addresses(
    doc: &AssemblyDocument,
    resolve: &dyn Fn(&ComponentRef) -> Option<ComponentDocument>,
    out: &mut Vec<Diagnostic>,
) {
    for (i, instance) in doc.instances.iter().enumerate() {
        let Some(component) = resolve(&instance.component) else {
            out.push(Diagnostic::warning(
                "W009",
                format!("instances[{i}].component"),
                "component could not be resolved, so surface addresses were not checked",
            ));
            continue;
        };
        for (j, relation) in instance.relations.iter().enumerate() {
            // The address names a face of the other part, not of this one.
            let target = SurfaceAddress::parse(&relation.to)
                .filter(|address| address.index.is_some() || address.id.is_some())
                .and_then(|address| doc.instance(&address.instance))
                .and_then(|other| resolve(&other.component));
            if let Some(target) = target {
                check_address(&target, &relation.to, &format!("instances[{i}].relations[{j}].to"), out);
            }
            if let Some(selector) = &relation.self_face {
                check_selector(
                    &component,
                    selector,
                    &format!("instances[{i}].relations[{j}].self_face"),
                    out,
                );
            }
        }
    }
    for (i, interface) in doc.interfaces.iter().enumerate() {
        for (side, text) in interface.between.iter().enumerate() {
            let Some(address) = SurfaceAddress::parse(text) else {
                continue;
            };
            let Some(other) = doc.instance(&address.instance) else {
                continue;
            };
            let Some(component) = resolve(&other.component) else {
                continue;
            };
            check_address(&component, text, &format!("interfaces[{i}].between[{side}]"), out);
        }
    }
}

fn check_light_path(
    doc: &AssemblyDocument,
    resolve: &dyn Fn(&ComponentRef) -> Option<ComponentDocument>,
    out: &mut Vec<Diagnostic>,
) {
    for (i, text) in doc.light_path.iter().enumerate() {
        let path = format!("light_path[{i}]");
        let Some(address) = SurfaceAddress::parse(text) else {
            out.push(Diagnostic::error(
                "E043",
                path,
                format!("{text} is not an address of the form <instance> or <instance>/<surface>"),
            ));
            continue;
        };
        let Some(instance) = doc.instance(&address.instance) else {
            out.push(Diagnostic::error(
                "E043",
                path,
                format!("the light path names unknown instance {}", address.instance),
            ));
            continue;
        };
        if (address.index.is_some() || address.id.is_some())
            && let Some(component) = resolve(&instance.component)
        {
            check_address(&component, text, &path, out);
        }
    }
}

fn check_address(component: &ComponentDocument, text: &str, path: &str, out: &mut Vec<Diagnostic>) {
    let Some(address) = SurfaceAddress::parse(text) else {
        return;
    };
    if component.surface(&address).is_none() {
        let named = address
            .index
            .map(|i| i.to_string())
            .or(address.id.clone())
            .unwrap_or_default();
        out.push(Diagnostic::error(
            "E024",
            path,
            format!("{} has no surface {named}", component.name),
        ));
    }
}

fn check_selector(
    component: &ComponentDocument,
    selector: &super::assembly::SurfaceSelector,
    path: &str,
    out: &mut Vec<Diagnostic>,
) {
    let exists = match selector {
        super::assembly::SurfaceSelector::Index(i) => *i < component.surfaces.len(),
        super::assembly::SurfaceSelector::Id(id) => {
            component.surfaces.iter().any(|s| s.id.as_deref() == Some(id.as_str()))
        }
    };
    if !exists {
        out.push(Diagnostic::error(
            "E025",
            path,
            format!("{} has no such surface", component.name),
        ));
    }
}

#[cfg(test)]
#[allow(clippy::expect_used, clippy::unwrap_used)]
mod tests {
    use super::*;

    fn achromat() -> ComponentDocument {
        serde_json::from_str(include_str!("../../tests/data/example-achromat.component.json")).expect("parses")
    }

    fn assembly() -> AssemblyDocument {
        serde_json::from_str(include_str!("../../tests/data/example-doublet.assembly.json")).expect("parses")
    }

    #[test]
    fn the_examples_carry_only_warnings() {
        let component = achromat();
        let diags = validate_component(&component);
        assert!(diags.iter().all(|d| !d.is_error()), "{diags:?}");

        let doc = assembly();
        let diags = validate_assembly(&doc);
        // Without a resolver the surface addresses cannot be checked, which is a warning.
        assert!(diags.iter().all(|d| !d.is_error()), "{diags:?}");
        assert!(diags.iter().any(|d| d.code == "W009"), "{diags:?}");
    }

    #[test]
    fn a_cycle_is_reported_once() {
        // Both the structural graph check and the resolver see this cycle. One finding, not two.
        let doc: AssemblyDocument = serde_json::from_str(
            r#"{"format":"taffeta.assembly/1","name":"loop",
                "instances":[
                  {"id":"A","component":{"path":"example-l1.component.json"},
                   "relations":[{"kind":"face_contact","to":"B/1"}]},
                  {"id":"B","component":{"path":"example-l2.component.json"},
                   "relations":[{"kind":"face_contact","to":"A/1"}]}
                ]}"#,
        )
        .expect("parses");
        let load = |reference: &ComponentRef| -> Option<ComponentDocument> {
            let ComponentRef::Path { path } = reference else {
                return None;
            };
            match path.as_str() {
                "example-l1.component.json" => Some(
                    serde_json::from_str(include_str!("../../tests/data/example-l1.component.json"))
                        .expect("l1 parses"),
                ),
                "example-l2.component.json" => Some(
                    serde_json::from_str(include_str!("../../tests/data/example-l2.component.json"))
                        .expect("l2 parses"),
                ),
                _ => None,
            }
        };
        let diags = validate_assembly_with(&doc, &load);
        let cycles = diags.iter().filter(|d| d.code == "E016").count();
        assert_eq!(cycles, 1, "{diags:?}");
    }

    #[test]
    fn a_fringe_count_next_to_a_radius_tolerance_is_an_error() {
        let mut doc = achromat();
        let tolerances = doc.surfaces[3].tolerances.as_mut().expect("tolerances");
        tolerances.form = Some(super::super::tolerances::FormTolerances {
            power_fringes: Some(2.0),
            ..Default::default()
        });
        let diags = validate_component(&doc);
        assert!(diags.iter().any(|d| d.code == "E006"), "{diags:?}");
    }

    #[test]
    fn an_undeclared_datum_is_an_error() {
        let mut doc = achromat();
        doc.datums.remove("A");
        let diags = validate_component(&doc);
        assert!(diags.iter().any(|d| d.code == "E005"), "{diags:?}");
    }

    #[test]
    fn an_aperture_beyond_the_outline_is_an_error() {
        let doc = achromat();
        // The example's apertures are circles of radius 12.7 inside a 12.7 outline: flush, not over.
        assert!(
            validate_component(&doc).iter().all(|d| d.code != "E028"),
            "{:?}",
            validate_component(&doc)
        );

        let mut tight = achromat();
        tight.outline = Some(super::super::component::OutlineSpec {
            shape: super::super::component::ShapeSpec::Circle { radius_mm: 12.0 },
        });
        let diags = validate_component(&tight);
        assert!(diags.iter().any(|d| d.code == "E028"), "{diags:?}");

        // A decenter is allowed for, so a centred-but-offset aperture is caught as well.
        let mut off_axis = achromat();
        off_axis.outline = Some(super::super::component::OutlineSpec {
            shape: super::super::component::ShapeSpec::Circle { radius_mm: 13.0 },
        });
        off_axis.surfaces[0].aperture.as_mut().expect("aperture").decenter_mm = Some([0.5, 0.0]);
        let diags = validate_component(&off_axis);
        assert!(diags.iter().any(|d| d.code == "E028"), "{diags:?}");
    }

    #[test]
    fn shapes_other_than_two_circles_are_compared_by_their_bounding_boxes() {
        let mut doc = achromat();
        doc.outline = Some(super::super::component::OutlineSpec {
            shape: super::super::component::ShapeSpec::Rectangle {
                half_width_mm: 10.0,
                half_height_mm: 10.0,
            },
        });
        let diags = validate_component(&doc);
        assert!(diags.iter().any(|d| d.code == "E028"), "{diags:?}");

        // A D-cut that fits inside a square outline passes, obscured aperture and all.
        let mut fits = achromat();
        fits.outline = Some(super::super::component::OutlineSpec {
            shape: super::super::component::ShapeSpec::Rectangle {
                half_width_mm: 13.0,
                half_height_mm: 13.0,
            },
        });
        assert!(
            validate_component(&fits).iter().all(|d| d.code != "E028"),
            "{:?}",
            validate_component(&fits)
        );
    }

    #[test]
    fn a_polygon_aperture_inside_the_outline_passes() {
        let mut doc = achromat();
        doc.outline = Some(super::super::component::OutlineSpec {
            shape: super::super::component::ShapeSpec::Circle { radius_mm: 12.7 },
        });
        let square = super::super::component::ShapeSpec::Polygon {
            vertices_mm: vec![[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]],
        };
        for surface in &mut doc.surfaces {
            if let Some(aperture) = surface.aperture.as_mut() {
                aperture.outer = Some(square.clone());
            }
        }
        let diags = validate_component(&doc);
        assert!(diags.iter().all(|d| d.code != "E028"), "{diags:?}");
    }

    #[test]
    fn an_unstated_reference_wavelength_is_not_serialized() {
        let json = serde_json::to_string(&super::super::common::Conventions::default()).expect("serializes");
        assert!(!json.contains("reference_wavelength_nm"), "{json}");
    }

    #[test]
    fn a_diameter_tolerance_without_an_outline_is_a_warning() {
        let mut doc = achromat();
        doc.outline = None;
        let diags = validate_component(&doc);
        assert!(diags.iter().any(|d| d.code == "W011"), "{diags:?}");
        assert!(diags.iter().all(|d| !d.is_error()), "{diags:?}");
    }

    #[test]
    fn one_form_code_in_fringes_and_in_nm_is_an_error() {
        let mut doc = achromat();
        let tolerances = doc.surfaces[0].tolerances.as_mut().expect("tolerances");
        tolerances.form = Some(super::super::tolerances::FormTolerances {
            power_fringes: Some(3.0),
            power_nm: Some(819.0),
            ..Default::default()
        });
        let diags = validate_component(&doc);
        let found = diags
            .iter()
            .find(|d| d.code == "E029")
            .expect("the doubled code is reported");
        assert!(found.message.contains("code A"), "{found:?}");
    }

    #[test]
    fn a_power_in_nm_next_to_a_radius_tolerance_is_an_error() {
        let mut doc = achromat();
        let tolerances = doc.surfaces[3].tolerances.as_mut().expect("tolerances");
        tolerances.form = Some(super::super::tolerances::FormTolerances {
            power_nm: Some(819.0),
            ..Default::default()
        });
        let diags = validate_component(&doc);
        assert!(diags.iter().any(|d| d.code == "E006"), "{diags:?}");
    }

    #[test]
    fn a_free_text_imperfection_allowance_is_a_deprecation_warning() {
        let legacy: ComponentDocument = serde_json::from_str(
            r#"{"format":"taffeta.component/1","name":"legacy","medium":{"ref":"N-BK7"},
                "surfaces":[{"geometry":{"type":"plane"},"interaction":{"type":"refractive"},
                  "tolerances":{"standard":"ISO 10110",
                    "imperfections":{"count":3,"grade_mm":0.16,"coating_blemish":"4 x 0.1"}}}]}"#,
        )
        .expect("the legacy string form parses");
        let diags = validate_component(&legacy);
        let found = diags
            .iter()
            .find(|d| d.code == "W012")
            .expect("the string form is deprecated");
        assert_eq!(found.path, "surfaces[0].tolerances.imperfections.coating_blemish");
        assert!(diags.iter().all(|d| !d.is_error()), "{diags:?}");

        // The structured form the examples use says nothing.
        let structured = achromat();
        assert!(
            validate_component(&structured).iter().all(|d| d.code != "W012"),
            "{:?}",
            validate_component(&structured)
        );
    }

    #[test]
    fn a_relation_cycle_is_an_error() {
        let mut doc = assembly();
        doc.instances[0].relations.push(super::super::assembly::RelationSpec {
            kind: super::super::assembly::RelationKind::FaceContact,
            to: "L2/0".to_owned(),
            self_face: None,
            gap_mm: None,
            flip: false,
        });
        let diags = validate_assembly(&doc);
        assert!(diags.iter().any(|d| d.code == "E016"), "{diags:?}");
    }

    #[test]
    fn a_cemented_interface_without_cement_is_an_error() {
        let mut doc = assembly();
        doc.interfaces[0].cement = None;
        let diags = validate_assembly(&doc);
        assert!(diags.iter().any(|d| d.code == "E021"), "{diags:?}");
    }

    #[test]
    fn the_tolerances_of_a_cement_are_checked() {
        let mut doc = assembly();
        doc.interfaces[0].cement = Some(
            serde_json::from_str(r#"{"ref":"NOA61","tolerances":{"striae_class":1,"no_requirement":["striae"]}}"#)
                .expect("parses"),
        );
        let diags = validate_assembly(&doc);
        assert!(
            diags
                .iter()
                .any(|d| d.code == "E031" && d.path == "interfaces[0].cement.tolerances.no_requirement"),
            "{diags:?}"
        );
    }

    #[test]
    fn a_resolver_checks_surface_addresses() {
        let doc = assembly();
        let l1: ComponentDocument =
            serde_json::from_str(include_str!("../../tests/data/example-l1.component.json")).expect("parses");
        let l2: ComponentDocument =
            serde_json::from_str(include_str!("../../tests/data/example-l2.component.json")).expect("parses");
        let resolver = |r: &ComponentRef| match r {
            ComponentRef::Path { path } if path.contains("l1") => Some(l1.clone()),
            ComponentRef::Path { path } if path.contains("l2") => Some(l2.clone()),
            _ => None,
        };
        let diags = validate_assembly_with(&doc, &resolver);
        assert!(diags.iter().all(|d| d.code != "E024"), "{diags:?}");

        let mut broken = doc;
        broken.interfaces[0].between[1] = "L2/9".to_owned();
        let diags = validate_assembly_with(&broken, &resolver);
        assert!(diags.iter().any(|d| d.code == "E024"), "{diags:?}");
    }

    #[test]
    fn a_relation_is_checked_against_the_part_it_names() {
        // L1 has two surfaces here and L2 three, so each address is right for
        // one of them only.
        let l1: ComponentDocument =
            serde_json::from_str(include_str!("../../tests/data/example-l1.component.json")).expect("parses");
        let mut l2: ComponentDocument =
            serde_json::from_str(include_str!("../../tests/data/example-l2.component.json")).expect("parses");
        l2.surfaces.push(l2.surfaces[1].clone());
        let resolver = |r: &ComponentRef| match r {
            ComponentRef::Path { path } if path.contains("l1") => Some(l1.clone()),
            ComponentRef::Path { path } if path.contains("l2") => Some(l2.clone()),
            _ => None,
        };
        let codes = |to: &str| {
            let mut doc = assembly();
            doc.instances[1].relations[0].to = to.to_owned();
            validate_assembly_with(&doc, &resolver)
                .into_iter()
                .filter(|d| d.path == "instances[1].relations[0].to")
                .map(|d| d.code)
                .collect::<Vec<_>>()
        };
        assert_eq!(codes("L1/2"), ["E024"], "L1 has no third surface, although L2 has");
        assert!(codes("L1/rear").is_empty());
        assert!(codes("L1").is_empty(), "a bare part stands for its first surface");
    }

    fn mounted() -> AssemblyDocument {
        serde_json::from_str(include_str!("../../tests/data/example-mounted-pair.assembly.json")).expect("parses")
    }

    fn errors(doc: &AssemblyDocument) -> Vec<(&'static str, String)> {
        validate_assembly(doc)
            .into_iter()
            .filter(Diagnostic::is_error)
            .map(|d| (d.code, d.path))
            .collect()
    }

    #[test]
    fn a_group_names_parts_that_exist_and_holds_each_once() {
        assert!(errors(&mounted()).is_empty());
        let group = |id: &str, members: &[&str]| super::super::assembly::GroupSpec {
            id: id.to_owned(),
            members: members.iter().map(|m| (*m).to_owned()).collect(),
            frame: None,
            tolerances: None,
            meta: None,
        };

        let mut nested = mounted();
        nested.groups.push(group("barrel", &["cell"]));
        assert!(errors(&nested).is_empty());
        assert_eq!(nested.group_of("L1").map(|g| g.id.as_str()), Some("cell"));
        assert_eq!(nested.group_of("cell").map(|g| g.id.as_str()), Some("barrel"));
        assert!(nested.group("barrel").is_some());

        for (added, path) in [
            (group("L1", &["cell"]), "groups[1].id"),
            (group("cell", &["cell"]), "groups[1].id"),
            (group("", &["cell"]), "groups[1].id"),
            (group("barrel", &[]), "groups[1].members"),
            (group("barrel", &["L3"]), "groups[1].members[0]"),
            (group("barrel", &["barrel"]), "groups[1].members[0]"),
            (group("barrel", &["cell", "L1"]), "groups[1].members[1]"),
        ] {
            let mut doc = mounted();
            doc.groups.push(added);
            assert_eq!(errors(&doc), [("E048", path.to_owned())]);
        }
    }

    #[test]
    fn a_group_does_not_tear_a_joint_apart() {
        let mut doc = assembly();
        doc.groups = mounted().groups;
        doc.datums = mounted().datums;
        assert!(errors(&doc).is_empty());
        doc.groups[0].members.pop();
        assert_eq!(errors(&doc), [("E050", "interfaces[0].between".to_owned())]);
        doc.interfaces[0].kind = InterfaceKind::AirGap;
        assert!(errors(&doc).is_empty());
    }

    #[test]
    fn mounting_numbers_that_mean_nothing_are_errors() {
        type Edit = fn(&mut AssemblyDocument);
        fn own(doc: &mut AssemblyDocument) -> &mut InstanceTolerances {
            doc.instances[0].tolerances.as_mut().expect("tolerances")
        }
        fn cell(doc: &mut AssemblyDocument) -> &mut InstanceTolerances {
            doc.groups[0].tolerances.as_mut().expect("tolerances")
        }
        let cases: [(Edit, &str, &str); 8] = [
            (
                |d| own(d).roll_arcmin = Some(-1.0),
                "E049",
                "instances[0].tolerances.roll_arcmin",
            ),
            (
                |d| own(d).pivot_mm = Some(f64::NAN),
                "E049",
                "instances[0].tolerances.pivot_mm",
            ),
            (
                |d| cell(d).roll_arcmin = Some(f64::INFINITY),
                "E049",
                "groups[0].tolerances.roll_arcmin",
            ),
            (
                |d| cell(d).centering.as_mut().expect("centering").tilt_arcmin = Some(-2.0),
                "E049",
                "groups[0].tolerances.centering.tilt_arcmin",
            ),
            (
                |d| cell(d).centering.as_mut().expect("centering").decenter_mm = Some(f64::NAN),
                "E049",
                "groups[0].tolerances.centering.decenter_mm",
            ),
            (
                |d| cell(d).axial_mm.as_mut().expect("axial").minus = Some(0.2),
                "E049",
                "groups[0].tolerances.axial_mm",
            ),
            (
                |d| d.groups[0].frame.as_mut().expect("frame").decenter_mm[1] = f64::NAN,
                "E049",
                "groups[0].frame",
            ),
            (
                |d| cell(d).centering.as_mut().expect("centering").datum_ref = "Z".to_owned(),
                "E023",
                "groups[0].tolerances.centering.datum_ref",
            ),
        ];
        for (edit, code, path) in cases {
            let mut doc = mounted();
            edit(&mut doc);
            assert_eq!(errors(&doc), [(code, path.to_owned())]);
        }
    }

    #[test]
    fn an_assembly_reports_the_errors_of_its_components_once() {
        let mut doc = assembly();
        let mut l1: ComponentDocument =
            serde_json::from_str(include_str!("../../tests/data/example-l1.component.json")).expect("parses");
        let last = l1.surfaces.len() - 1;
        l1.surfaces[last].to_next_mm = Some(1.0);
        let own = validate_component(&l1);
        assert!(own.iter().any(|d| d.code == "E002"), "{own:?}");

        let errors = |doc: &AssemblyDocument, broken: &ComponentDocument| -> Vec<String> {
            let resolver = |r: &ComponentRef| match r {
                ComponentRef::Path { path } if path.contains("l1") => Some(broken.clone()),
                _ => None,
            };
            let diags = validate_assembly_with(doc, &resolver);
            let parts = diags.iter().filter(|d| d.path.contains(".component."));
            assert!(parts.clone().all(Diagnostic::is_error), "{diags:?}");
            parts.map(|d| format!("{} {}", d.code, d.path)).collect()
        };
        let i = doc
            .instances
            .iter()
            .position(|instance| matches!(&instance.component, ComponentRef::Path { path } if path.contains("l1")))
            .expect("the example uses l1");
        let expected = format!("E002 instances[{i}].component.surfaces[{last}].to_next_mm");
        assert_eq!(errors(&doc, &l1), [expected.as_str()]);

        // The same part again is the same error.
        let mut again = doc.instances[i].clone();
        again.id = "L1-again".to_owned();
        doc.instances.push(again);
        assert_eq!(errors(&doc, &l1), [expected.as_str()]);

        // An embedded part is checked without a resolver.
        doc.instances.pop();
        doc.instances[i].component = ComponentRef::Inline { inline: Box::new(l1) };
        let diags = validate_assembly(&doc);
        assert!(
            diags.iter().any(|d| format!("{} {}", d.code, d.path) == expected),
            "{diags:?}"
        );
    }

    #[test]
    fn a_frame_next_to_relations_is_only_a_warning() {
        let doc = assembly();
        let diags = validate_assembly(&doc);
        assert!(diags.iter().any(|d| d.code == "W004"), "{diags:?}");
        assert!(diags.iter().all(|d| !d.is_error()), "{diags:?}");
    }

    /// The example's medium carries a material block, so its finished part's codes are the
    /// ones a test can change.
    fn medium_imperfections(doc: &mut ComponentDocument) -> &mut super::super::common::MaterialImperfections {
        let super::super::common::MediumRef::Ref {
            tolerances: Some(tolerances),
            ..
        } = &mut doc.medium
        else {
            panic!("the example's medium carries tolerances");
        };
        &mut tolerances.imperfections
    }

    #[test]
    fn the_edited_examples_state_no_material_or_chamfer_conflict() {
        // Every rule below is checked against these two files by the schema tests as well, so
        // a clean result here is the evidence that the examples state each field legally.
        let component = achromat();
        let diags = validate_component(&component);
        for code in ["E030", "E031", "E032", "E033", "E034", "E035"] {
            assert!(diags.iter().all(|d| d.code != code), "{code}: {diags:?}");
        }
        // The achromat's front surface still states the deprecated alias on purpose: it is the
        // example that exercises the deprecation warning.
        let warning = diags
            .iter()
            .find(|d| d.code == "W013")
            .expect("the deprecated roughness alias warns");
        assert_eq!(warning.path, "surfaces[0].tolerances.texture.rq_nm");

        let mirror: ComponentDocument =
            serde_json::from_str(include_str!("../../tests/data/example-primary-mirror.component.json"))
                .expect("parses");
        let diags = validate_component(&mirror);
        assert!(diags.iter().all(|d| !d.is_error()), "{diags:?}");
        assert!(diags.iter().all(|d| d.code != "W013"), "{diags:?}");
    }

    #[test]
    fn both_striae_methods_are_an_error() {
        let mut doc = achromat();
        // The finished part states the density class, so adding the wavefront class states one
        // requirement twice.
        medium_imperfections(&mut doc).striae_wavefront_class = Some(2);
        let diags = validate_component(&doc);
        let found = diags
            .iter()
            .find(|d| d.code == "E030")
            .expect("one requirement, two methods");
        assert_eq!(found.path, "medium.tolerances");

        // The raw blank is a scope of its own, and the rule holds inside it too.
        let mut blank = achromat();
        let super::super::common::MediumRef::Ref {
            tolerances: Some(tolerances),
            ..
        } = &mut blank.medium
        else {
            panic!("the example's medium carries tolerances");
        };
        tolerances.blank.as_mut().expect("the raw blank is stated").striae_class = Some(4);
        let diags = validate_component(&blank);
        let found = diags
            .iter()
            .find(|d| d.code == "E030")
            .expect("the blank states both methods");
        assert_eq!(found.path, "medium.tolerances.blank");
    }

    #[test]
    fn a_code_exempted_and_stated_is_an_error() {
        // The finished part states striae, so exempting striae contradicts itself.
        let mut doc = achromat();
        medium_imperfections(&mut doc).no_requirement = vec![super::super::common::NoRequirementCode::Striae];
        let diags = validate_component(&doc);
        let found = diags
            .iter()
            .find(|d| d.code == "E031")
            .expect("an exemption for a stated code");
        assert_eq!(found.path, "medium.tolerances.no_requirement");
        assert!(found.message.contains("striae"), "{found:?}");

        // The assembly scope is checked the same way.
        let mut assembled = achromat();
        assembled
            .tolerances
            .as_mut()
            .expect("tolerances")
            .assembly_material
            .as_mut()
            .expect("the assembly scope is stated")
            .no_requirement = vec![super::super::common::NoRequirementCode::Inhomogeneity];
        let diags = validate_component(&assembled);
        let found = diags
            .iter()
            .find(|d| d.code == "E031")
            .expect("the assembly scope is checked");
        assert_eq!(found.path, "tolerances.assembly_material.no_requirement");

        // Exempting a code that has no value is what section 8 is for, and the example's blank
        // states exactly that.
        let mut exempt = achromat();
        let imperfections = medium_imperfections(&mut exempt);
        imperfections.striae_class = None;
        imperfections.striae_directions.clear();
        imperfections.no_requirement = vec![super::super::common::NoRequirementCode::Striae];
        let diags = validate_component(&exempt);
        assert!(diags.iter().all(|d| d.code != "E031"), "{diags:?}");
    }

    #[test]
    fn a_band_that_is_not_ordered_is_an_error() {
        // Each of the four texture blocks carries a band, and each is checked.
        for (name, block) in [
            (
                "roughness",
                r#"{"parameter":"Rq","value_nm":1.0,"band_per_mm":[1.0,0.5]}"#,
            ),
            ("waviness", r#"{"value_nm":1.0,"band_per_mm":[1.0,0.5]}"#),
            ("psd", r#"{"kind":"line","a":1.0,"b":2.0,"band_per_mm":[1.0,0.5]}"#),
            ("rms_slope_urad", r#"{"value":1.0,"band_per_mm":[1.0,0.5]}"#),
        ] {
            let mut texture = serde_json::Map::new();
            texture.insert(name.to_owned(), serde_json::from_str(block).expect("the block is JSON"));
            let texture: super::super::tolerances::Texture =
                serde_json::from_value(serde_json::Value::Object(texture)).expect("the texture parses");
            let mut doc = achromat();
            doc.surfaces[0].tolerances.as_mut().expect("tolerances").texture = Some(texture);
            let diags = validate_component(&doc);
            let found = diags
                .iter()
                .find(|d| d.code == "E032")
                .unwrap_or_else(|| panic!("{name}: a reversed band is reported"));
            assert_eq!(found.path, format!("surfaces[0].tolerances.texture.{name}.band_per_mm"));
        }

        // A negative limit breaks the same rule even with the order right.
        let mut negative = achromat();
        negative.surfaces[0]
            .tolerances
            .as_mut()
            .expect("tolerances")
            .texture
            .as_mut()
            .expect("texture")
            .roughness = Some(super::super::tolerances::Roughness {
            parameter: super::super::tolerances::RoughnessParameter::Rq,
            value_nm: 1.0,
            band_per_mm: Some([-0.001, 0.1]),
        });
        let diags = validate_component(&negative);
        assert!(diags.iter().any(|d| d.code == "E032"), "{diags:?}");
    }

    #[test]
    fn rq_nm_beside_a_roughness_block_is_an_error() {
        let both: ComponentDocument = serde_json::from_str(
            r#"{"format":"taffeta.component/1","name":"both","medium":{"ref":"N-BK7"},
                "surfaces":[{"geometry":{"type":"plane"},"interaction":{"type":"refractive"},
                  "tolerances":{"standard":"ISO 10110",
                    "texture":{"rq_nm":2.0,"roughness":{"parameter":"Rq","value_nm":2.0}}}}]}"#,
        )
        .expect("the pair parses; the loader is what reports it");
        let diags = validate_component(&both);
        let found = diags.iter().find(|d| d.code == "E033").expect("one limit stated twice");
        assert_eq!(found.path, "surfaces[0].tolerances.texture.roughness");
        // The alias is still a deprecation warning as well, so a reader sees both halves.
        assert!(diags.iter().any(|d| d.code == "W013"), "{diags:?}");
    }

    #[test]
    fn a_chamfer_states_one_width_and_a_width_that_is_one() {
        // The example is clean: a single width on the component and a protective range on a
        // surface, which is where a per-edge chamfer is written.
        let clean = achromat();
        let diags = validate_component(&clean);
        assert!(diags.iter().all(|d| d.code != "E034" && d.code != "E035"), "{diags:?}");

        let mut both = achromat();
        both.fabrication
            .as_mut()
            .expect("fabrication")
            .chamfer
            .as_mut()
            .expect("chamfer")
            .face_width_range_mm = Some([0.2, 0.5]);
        let diags = validate_component(&both);
        let found = diags.iter().find(|d| d.code == "E034").expect("two widths");
        assert_eq!(found.path, "fabrication.chamfer");

        let mut neither = achromat();
        neither
            .fabrication
            .as_mut()
            .expect("fabrication")
            .chamfer
            .as_mut()
            .expect("chamfer")
            .face_width_mm = None;
        let diags = validate_component(&neither);
        let found = diags.iter().find(|d| d.code == "E034").expect("no width");
        assert!(found.message.contains("face_width_range_mm"), "{found:?}");

        // A range whose ends are the wrong way round is reported where the surface states it.
        let mut reversed = achromat();
        reversed.surfaces[3]
            .fabrication
            .as_mut()
            .expect("fabrication")
            .chamfer
            .as_mut()
            .expect("chamfer")
            .face_width_range_mm = Some([0.5, 0.2]);
        let diags = validate_component(&reversed);
        let found = diags.iter().find(|d| d.code == "E035").expect("a reversed range");
        assert_eq!(found.path, "surfaces[3].fabrication.chamfer.face_width_range_mm");

        // A negative width is no width, and a surface-level chamfer is checked where it sits.
        let mut negative = achromat();
        let chamfer = negative.surfaces[3]
            .fabrication
            .as_mut()
            .expect("fabrication")
            .chamfer
            .as_mut()
            .expect("chamfer");
        chamfer.face_width_range_mm = None;
        chamfer.face_width_mm = Some(-0.1);
        let diags = validate_component(&negative);
        let found = diags.iter().find(|d| d.code == "E035").expect("a negative width");
        assert_eq!(found.path, "surfaces[3].fabrication.chamfer.face_width_mm");
    }

    /// A test area with one of the two forms, for the tests below.
    fn circle_area(radius_mm: f64, decenter_mm: Option<[f64; 2]>) -> TestArea {
        TestArea {
            shape: Some(ShapeSpec::Circle { radius_mm }),
            subaperture_diameter_mm: None,
            all_subapertures: false,
            decenter_mm,
        }
    }

    fn subaperture_area(diameter_mm: f64, all: bool) -> TestArea {
        TestArea {
            shape: None,
            subaperture_diameter_mm: Some(diameter_mm),
            all_subapertures: all,
            decenter_mm: None,
        }
    }

    #[test]
    fn a_test_area_states_one_form_and_one_only() {
        let mut doc = achromat();
        // Both forms in one area describe two regions.
        doc.surfaces[0]
            .tolerances
            .as_mut()
            .expect("tolerances")
            .form
            .as_mut()
            .expect("form")
            .area = Some(TestArea {
            subaperture_diameter_mm: Some(10.0),
            ..circle_area(10.0, None)
        });
        let diags = validate_component(&doc);
        let found = diags.iter().find(|d| d.code == "E036").expect("two forms in one area");
        assert_eq!(found.path, "surfaces[0].tolerances.form.area");
        assert!(found.message.contains("shape"), "{found:?}");

        // Neither form is no test area at all.
        doc.surfaces[0]
            .tolerances
            .as_mut()
            .expect("tolerances")
            .form
            .as_mut()
            .expect("form")
            .area = Some(TestArea::default());
        let diags = validate_component(&doc);
        let found = diags.iter().find(|d| d.code == "E036").expect("no region");
        assert!(found.message.contains("subaperture_diameter_mm"), "{found:?}");

        // all_subapertures says "every patch of that size", so it belongs to the subaperture
        // form and not to a shape.
        doc.surfaces[0]
            .tolerances
            .as_mut()
            .expect("tolerances")
            .form
            .as_mut()
            .expect("form")
            .area = Some(TestArea {
            all_subapertures: true,
            ..circle_area(10.0, None)
        });
        let diags = validate_component(&doc);
        let found = diags.iter().find(|d| d.code == "E036").expect("a stray flag");
        assert!(found.message.contains("all_subapertures"), "{found:?}");

        // Either form on its own is fine, and it is the examples that prove the loader accepts
        // an area a shop can actually test.
        doc.surfaces[0]
            .tolerances
            .as_mut()
            .expect("tolerances")
            .form
            .as_mut()
            .expect("form")
            .area = Some(subaperture_area(10.0, true));
        assert!(
            validate_component(&doc).iter().all(|d| d.code != "E036"),
            "{:?}",
            validate_component(&doc)
        );
    }

    #[test]
    fn a_test_area_beyond_the_clear_aperture_is_a_warning() {
        // The achromat's surfaces are circles of radius 12.7 mm, so a 40 mm subaperture cannot
        // fit inside one. A shop may still test a larger area deliberately, so this warns.
        let mut doc = achromat();
        doc.surfaces[0]
            .tolerances
            .as_mut()
            .expect("tolerances")
            .form
            .as_mut()
            .expect("form")
            .area = Some(subaperture_area(40.0, false));
        let diags = validate_component(&doc);
        let found = diags
            .iter()
            .find(|d| d.code == "W014")
            .expect("a subaperture past the aperture");
        assert_eq!(found.path, "surfaces[0].tolerances.form.area");
        assert!(diags.iter().all(|d| !d.is_error()), "{diags:?}");

        // A region that fits, decentred but still inside, says nothing.
        doc.surfaces[0]
            .tolerances
            .as_mut()
            .expect("tolerances")
            .form
            .as_mut()
            .expect("form")
            .area = Some(circle_area(10.0, Some([2.0, 0.0])));
        assert!(
            validate_component(&doc).iter().all(|d| d.code != "W014"),
            "{:?}",
            validate_component(&doc)
        );

        // A decentred region that runs past the edge on one side is caught, and so is one on an
        // aperture that is itself decentred.
        doc.surfaces[0]
            .tolerances
            .as_mut()
            .expect("tolerances")
            .form
            .as_mut()
            .expect("form")
            .area = Some(circle_area(10.0, Some([4.0, 0.0])));
        assert!(validate_component(&doc).iter().any(|d| d.code == "W014"));

        let mut offset = achromat();
        offset.surfaces[0].aperture.as_mut().expect("aperture").decenter_mm = Some([-3.0, 0.0]);
        offset.surfaces[0]
            .tolerances
            .as_mut()
            .expect("tolerances")
            .form
            .as_mut()
            .expect("form")
            .area = Some(circle_area(10.0, Some([5.0, 0.0])));
        let diags = validate_component(&offset);
        assert!(diags.iter().any(|d| d.code == "W014"), "{diags:?}");

        // A surface with no clear aperture stated has nothing to compare against.
        let mut bare = achromat();
        bare.surfaces[0].aperture = None;
        bare.surfaces[0]
            .tolerances
            .as_mut()
            .expect("tolerances")
            .form
            .as_mut()
            .expect("form")
            .area = Some(subaperture_area(400.0, true));
        assert!(
            validate_component(&bare).iter().all(|d| d.code != "W014"),
            "{:?}",
            validate_component(&bare)
        );
    }

    #[test]
    fn a_slope_tolerance_states_a_value_and_a_sampling_geometry() {
        let mut doc = achromat();
        let tolerances = doc.surfaces[0].tolerances.as_mut().expect("tolerances");
        tolerances.slope = Some(super::super::tolerances::SlopeTolerances {
            peak: None,
            rms: None,
            unit: super::super::tolerances::SlopeUnit::Microradian,
            sampling_length_mm: 1.0,
            sampling_interval_mm: None,
            evaluation: super::super::tolerances::SlopeEvaluation::Profile,
            area: None,
        });
        let diags = validate_component(&doc);
        let found = diags.iter().find(|d| d.code == "E037").expect("no slope value");
        assert_eq!(found.path, "surfaces[0].tolerances.slope");

        // A value that is not a deviation is not a tolerance.
        doc.surfaces[0]
            .tolerances
            .as_mut()
            .expect("tolerances")
            .slope
            .as_mut()
            .expect("slope")
            .peak = Some(-50.0);
        let diags = validate_component(&doc);
        let found = diags.iter().find(|d| d.code == "E037").expect("a negative slope");
        assert_eq!(found.path, "surfaces[0].tolerances.slope.peak");

        // The interval is the sample spacing: positive and shorter than the length.
        let slope = doc.surfaces[0]
            .tolerances
            .as_mut()
            .expect("tolerances")
            .slope
            .as_mut()
            .expect("slope");
        slope.peak = Some(50.0);
        slope.sampling_interval_mm = Some(1.0);
        let diags = validate_component(&doc);
        let found = diags
            .iter()
            .find(|d| d.code == "E038")
            .expect("an interval that is no interval");
        assert_eq!(found.path, "surfaces[0].tolerances.slope.sampling_interval_mm");

        let slope = doc.surfaces[0]
            .tolerances
            .as_mut()
            .expect("tolerances")
            .slope
            .as_mut()
            .expect("slope");
        slope.sampling_interval_mm = None;
        slope.sampling_length_mm = 0.0;
        let diags = validate_component(&doc);
        let found = diags.iter().find(|d| d.code == "E038").expect("a length of zero");
        assert_eq!(found.path, "surfaces[0].tolerances.slope.sampling_length_mm");
        assert!(diags.iter().all(|d| d.code != "E037"), "{diags:?}");
    }

    #[test]
    fn a_wavefront_block_states_a_value_and_names_each_term_once() {
        let mut doc = achromat();
        let wavefront = super::super::tolerances::WavefrontTolerances {
            wavelength_nm: 632.8,
            pass: super::super::tolerances::WavefrontPass::Single,
            power_nm: None,
            irregularity_nm: None,
            rot_sym_nm: None,
            rms_t_nm: None,
            rms_i_nm: None,
            rms_a_nm: None,
            area: None,
            object_point: None,
            image_point: None,
            target_zernike_nm: Vec::new(),
        };
        doc.tolerances.as_mut().expect("tolerances").wavefront = Some(wavefront);
        let diags = validate_component(&doc);
        let found = diags.iter().find(|d| d.code == "E039").expect("no value");
        assert_eq!(found.path, "tolerances.wavefront");

        // One Zernike term, two coefficients is one number with two values, and Noll counts
        // from 1.
        let wavefront = doc
            .tolerances
            .as_mut()
            .expect("tolerances")
            .wavefront
            .as_mut()
            .expect("wavefront");
        wavefront.power_nm = Some(150.0);
        wavefront.target_zernike_nm = vec![
            super::super::tolerances::TargetZernikeNm {
                noll: 4,
                coefficient_nm: 12.0,
            },
            super::super::tolerances::TargetZernikeNm {
                noll: 4,
                coefficient_nm: 8.0,
            },
        ];
        let diags = validate_component(&doc);
        let found = diags.iter().find(|d| d.code == "E040").expect("a repeated term");
        assert_eq!(found.path, "tolerances.wavefront.target_zernike_nm");
        assert!(found.message.contains("Noll index 4"), "{found:?}");

        let wavefront = doc
            .tolerances
            .as_mut()
            .expect("tolerances")
            .wavefront
            .as_mut()
            .expect("wavefront");
        wavefront.target_zernike_nm = vec![super::super::tolerances::TargetZernikeNm {
            noll: 0,
            coefficient_nm: 12.0,
        }];
        let diags = validate_component(&doc);
        let found = diags.iter().find(|d| d.code == "E040").expect("Noll counts from 1");
        assert_eq!(found.path, "tolerances.wavefront.target_zernike_nm[0].noll");

        // The assembly document carries the same block at its root.
        let mut assembled = assembly();
        assembled.tolerances = Some(super::super::tolerances::AssemblyTolerances {
            wavefront: Some(super::super::tolerances::WavefrontTolerances {
                wavelength_nm: 632.8,
                pass: super::super::tolerances::WavefrontPass::Double,
                power_nm: None,
                irregularity_nm: None,
                rot_sym_nm: None,
                rms_t_nm: None,
                rms_i_nm: None,
                rms_a_nm: None,
                area: None,
                object_point: None,
                image_point: None,
                target_zernike_nm: Vec::new(),
            }),
        });
        let diags = validate_assembly(&assembled);
        let found = diags.iter().find(|d| d.code == "E039").expect("no value");
        assert_eq!(found.path, "tolerances.wavefront");
    }

    #[test]
    fn a_coating_requirement_states_its_numbers_in_range() {
        let mut doc = achromat();
        let requirement = super::super::tolerances::CoatingRequirement {
            quantity: super::super::tolerances::CoatingQuantity::Reflectance,
            limit: super::super::tolerances::CoatingLimit::Max,
            value_pct: 120.0,
            band_nm: [450.0, 650.0],
            aoi_deg: 0.0,
            polarization: super::super::tolerances::Polarization::Average,
        };
        doc.surfaces[0].coating_spec = Some(super::super::tolerances::CoatingSpec {
            function: super::super::tolerances::CoatingFunction::Antireflection,
            requirements: vec![requirement],
            area: None,
            imperfections: None,
        });
        let diags = validate_component(&doc);
        let found = diags.iter().find(|d| d.code == "E041").expect("120 percent");
        assert_eq!(found.path, "surfaces[0].coating_spec.requirements[0].value_pct");

        // A band runs from the shorter wavelength to the longer, and starts above zero.
        let requirement = &mut doc.surfaces[0]
            .coating_spec
            .as_mut()
            .expect("coating_spec")
            .requirements[0];
        requirement.value_pct = 0.5;
        requirement.band_nm = [650.0, 450.0];
        let diags = validate_component(&doc);
        let found = diags.iter().find(|d| d.code == "E041").expect("a reversed band");
        assert_eq!(found.path, "surfaces[0].coating_spec.requirements[0].band_nm");

        // Grazing incidence is not an angle a stack is specified at.
        let requirement = &mut doc.surfaces[0]
            .coating_spec
            .as_mut()
            .expect("coating_spec")
            .requirements[0];
        requirement.band_nm = [450.0, 450.0];
        requirement.aoi_deg = 90.0;
        let diags = validate_component(&doc);
        let found = diags.iter().find(|d| d.code == "E041").expect("grazing incidence");
        assert_eq!(found.path, "surfaces[0].coating_spec.requirements[0].aoi_deg");

        // A coating requirement with no requirement is a name without a number.
        doc.surfaces[0]
            .coating_spec
            .as_mut()
            .expect("coating_spec")
            .requirements
            .clear();
        let diags = validate_component(&doc);
        let found = diags.iter().find(|d| d.code == "E042").expect("no requirements");
        assert_eq!(found.path, "surfaces[0].coating_spec.requirements");
    }

    #[test]
    fn a_coating_requirement_on_an_absorbing_surface_is_a_warning() {
        let mut baffle: ComponentDocument =
            serde_json::from_str(include_str!("../../tests/data/example-baffle.component.json")).expect("parses");
        let requirement = super::super::tolerances::CoatingRequirement {
            quantity: super::super::tolerances::CoatingQuantity::Reflectance,
            limit: super::super::tolerances::CoatingLimit::Max,
            value_pct: 1.0,
            band_nm: [1064.0, 1064.0],
            aoi_deg: 45.0,
            polarization: super::super::tolerances::Polarization::S,
        };
        baffle.surfaces[0].coating_spec = Some(super::super::tolerances::CoatingSpec {
            function: super::super::tolerances::CoatingFunction::Protective,
            requirements: vec![requirement],
            area: None,
            imperfections: None,
        });
        let diags = validate_component(&baffle);
        let found = diags
            .iter()
            .find(|d| d.code == "W015")
            .expect("a coating on a black face");
        assert_eq!(found.path, "surfaces[0].coating_spec");
        // The requirement itself is legal, so nothing else is reported.
        assert_eq!(diags.len(), 1, "{diags:?}");
    }

    #[test]
    fn the_examples_state_their_areas_slopes_and_wavefronts_legally() {
        // Every rule in this change is checked against the examples by the schema tests as well,
        // so a clean result here is the evidence that they exercise each field legally.
        for name in [
            "example-achromat.component.json",
            "example-primary-mirror.component.json",
            "example-dcut-lens.component.json",
        ] {
            let text = std::fs::read_to_string(
                std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
                    .join("tests/data")
                    .join(name),
            )
            .expect("the example is readable");
            let doc: ComponentDocument = serde_json::from_str(&text).expect("the example parses");
            let diags = validate_component(&doc);
            for code in ["E036", "E037", "E038", "E039", "E040", "E041", "E042", "W014", "W015"] {
                assert!(diags.iter().all(|d| d.code != code), "{name} {code}: {diags:?}");
            }
        }

        let text = std::fs::read_to_string(
            std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/example-doublet.assembly.json"),
        )
        .expect("the assembly is readable");
        let doc: AssemblyDocument = serde_json::from_str(&text).expect("the assembly parses");
        let diags = validate_assembly(&doc);
        for code in ["E039", "E040"] {
            assert!(diags.iter().all(|d| d.code != code), "assembly {code}: {diags:?}");
        }
    }
}
