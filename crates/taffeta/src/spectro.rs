//! Dispersive spectrometers: Czerny–Turner and Littrow grating instruments
//! and a prism spectrometer at minimum deviation.
//!
//! All three are sequential systems in the unfolded spelling with
//! coordinate breaks at the folds, like the catadioptric telescopes: the
//! grating/prism and camera element are centred on the design‑wavelength
//! chief ray by break knobs (tilt/decenter) that the builders solve on
//! traced chief‑ray residuals inside the builder — the grating tilt on the
//! symmetry condition `s_in = −mλ₀/(2Λ)`, the camera‑mirror/lens decenter
//! on a centred chief hit and the camera tilt on a chief aligned with the
//! camera axis. The returned systems are therefore aligned by construction
//! at the design wavelength, and their traced linear dispersion
//! `dx/dλ` on the focal plane matches the grating/prism equations (the
//! tests assert this).
//!
//! Because the spelling uses breaks, the Format 1 exporter refuses these
//! systems by name: a folded spectrometer layout is not a manufactured
//! stack.

use std::sync::Arc;

use taffeta_core::geometry::Conic;
use taffeta_core::interaction::PassThrough;
use taffeta_core::material::{MaterialLibrary, Vacuum};
use taffeta_core::{Aperture, CoordinateBreak, Ray, Surface, Vec3};
use taffeta_seq::SequentialSystem;
use taffeta_seq::builder::{Grating, Row, SystemBuilder};
use taffeta_seq::system::{SeqSurface, SurfaceRole};
use taffeta_seq::trace;

use crate::catadioptric::solve_bracketed;
use crate::catalogue::{glass, positive_nominal};
use crate::error::{Error, Result};
use crate::lenses::{MirrorSpec, mirror_row};

/// Off‑axis angle (deg) of the collimator mirror's chief ray in the grating
/// spectrometers: the slit sits on the incoming axis and the mirror is
/// tilted by this much, a typical small Czerny–Turner/Littrow arm angle.
const COLLIMATOR_OFF_AXIS_DEG: f64 = 8.0;

/// Apex angle of the prism spectrometer's prism, radians (60°).
const PRISM_APEX_RAD: f64 = core::f64::consts::FRAC_PI_3;

/// Traces the chief ray (slit point on the incoming axis, launched along
/// +z) at `wavelength_nm` and returns `(hit_x, incoming_tangential)` at
/// `target`: the chief hit's local `x` coordinate on the target surface
/// and the tangential `x` component of the incoming chief direction in the
/// target surface's (post‑break) frame. Both are zero for a centred,
/// axis‑aligned chief.
fn chief_residuals(
    system: &SequentialSystem,
    slit_origin: Vec3,
    wavelength_nm: f64,
    target: usize,
    previous: usize,
) -> Result<(f64, f64)> {
    let resolved = system.resolve()?;
    let ray =
        Ray::new(slit_origin, Vec3::z(), wavelength_nm, 1.0).map_err(|e| Error::InvalidParameter(e.to_string()))?;
    let result = trace::trace(&resolved, &ray)?;
    let surface = &resolved.surfaces()[target];
    let rotation = surface.frame().rotation_matrix();
    let hit = result.record(target).ok_or_else(|| {
        Error::InvalidParameter(format!(
            "the chief ray did not reach surface {target} (blocked earlier: {:?})",
            result.blocked
        ))
    })?;
    let incoming = result
        .record(previous)
        .ok_or_else(|| Error::InvalidParameter(format!("the chief ray did not reach surface {previous}")))?
        .direction;
    let hit_local = rotation.transpose() * (hit.point - surface.vertex());
    let incoming_local = rotation.transpose() * incoming;
    Ok((hit_local.x, incoming_local.x))
}

/// First‑guess centring knobs for a camera element at `target`: the
/// decenter that puts its vertex on the design chief line (intersection of
/// the incoming chief with the un‑knobbed target plane) and the tilt that
/// rotates the target axis onto the incoming chief direction. Sign
/// conventions are verified by the traced solves that follow.
fn centring_guess(
    system: &SequentialSystem,
    slit_origin: Vec3,
    wavelength_nm: f64,
    target: usize,
    previous: usize,
) -> Result<(f64, f64)> {
    let resolved = system.resolve()?;
    let ray =
        Ray::new(slit_origin, Vec3::z(), wavelength_nm, 1.0).map_err(|e| Error::InvalidParameter(e.to_string()))?;
    let result = trace::trace(&resolved, &ray)?;
    let surface = &resolved.surfaces()[target];
    let incoming_record = result
        .record(previous)
        .ok_or_else(|| Error::InvalidParameter(format!("the chief ray did not reach surface {previous}")))?;
    let axis = surface.frame().axis();
    let direction = incoming_record.direction;
    let denom = direction.dot(&axis);
    if denom.abs() < 1e-12 {
        return Err(Error::InvalidParameter(
            "the design chief ray runs parallel to the camera surface".to_string(),
        ));
    }
    let t = (surface.vertex() - incoming_record.point).dot(&axis) / denom;
    let offset = incoming_record.point + direction * t - surface.vertex();
    let rotation = surface.frame().rotation_matrix();
    let decenter_guess = offset.dot(&(rotation * Vec3::x()));
    let y_local = rotation * Vec3::y();
    let tilt_guess = (axis.cross(&direction).dot(&y_local))
        .atan2(axis.dot(&direction))
        .to_degrees();
    Ok((decenter_guess, tilt_guess))
}

/// Solves a camera element's decenter (centred chief hit) and tilt (chief
/// aligned with the element axis) on traced residuals. `make(decenter_x_mm,
/// tilt_y_deg)` builds the system with those break knobs on the camera
/// element.
fn solve_centring<F>(
    mut make: F,
    slit_origin: Vec3,
    wavelength_nm: f64,
    target: usize,
    previous: usize,
    what: &str,
) -> Result<(f64, f64)>
where
    F: FnMut(f64, f64) -> Result<SequentialSystem>,
{
    let (decenter_guess, tilt_guess) = centring_guess(&make(0.0, 0.0)?, slit_origin, wavelength_nm, target, previous)?;
    let decenter_probes: Vec<f64> = (-10..=10).map(|k| decenter_guess + 1.5 * f64::from(k)).collect();
    let decenter = solve_bracketed(
        &decenter_probes,
        |d| {
            let (hit_x, _) = chief_residuals(&make(d, 0.0)?, slit_origin, wavelength_nm, target, previous)?;
            Ok(hit_x)
        },
        &format!("the {what} decenter"),
    )?;
    let tilt_probes: Vec<f64> = (-16..=16).map(|k| tilt_guess + 2.5 * f64::from(k)).collect();
    let tilt = solve_bracketed(
        &tilt_probes,
        |t| {
            let (_, tangential) = chief_residuals(&make(decenter, t)?, slit_origin, wavelength_nm, target, previous)?;
            Ok(tangential)
        },
        &format!("the {what} tilt"),
    )?;
    Ok((decenter, tilt))
}

/// The groove‑count resolving‑power limit of a grating, `R = m·N`, for
/// `illuminated_width_mm` of grating illuminated at `lines_per_mm` in
/// order `order`.
#[must_use]
pub fn groove_resolving_power(lines_per_mm: f64, illuminated_width_mm: f64, order: i32) -> f64 {
    f64::from(order.unsigned_abs()) * lines_per_mm * illuminated_width_mm.max(0.0)
}

/// Linear dispersion at a grating focal plane, mm per nm, from the grating
/// equation: `dx/dλ = f · |m| / (Λ cos β)`, with `Λ` the period in mm and
/// `beta_sin = sin β` the signed tangential direction cosine of the
/// diffracted chief ray at the design wavelength. Infinite when the
/// diffracted ray is grazing (`|sin β| ≥ 1`).
#[must_use]
pub fn grating_dispersion_mm_per_nm(camera_focal_mm: f64, period_mm: f64, order: i32, beta_sin: f64) -> f64 {
    let cos_beta_sq = 1.0 - beta_sin * beta_sin;
    let valid = cos_beta_sq > 0.0 && period_mm > 0.0;
    if !valid {
        return f64::INFINITY;
    }
    camera_focal_mm * f64::from(order.unsigned_abs()) / period_mm / cos_beta_sq.sqrt() * 1e-6
}

/// A plane‑grating spectrometer with two concave mirrors: the Czerny–Turner
/// (`collimator_focal_mm ≠ camera_focal_mm`) and, with equal focals, the
/// Littrow autocollimation layout ([`littrow`]). The slit sits one
/// collimator focal length before the collimating mirror on the incoming
/// axis; the grating sits one collimator focal length past it in the
/// collimated space, tilted to the symmetric condition
/// `s_in = −mλ₀/(2Λ)` (incidence and diffraction angles equal at the
/// design wavelength `design_wavelength_nm`); the camera mirror sits one
/// camera focal length past the grating and is centred/tilted onto the
/// design chief ray, with the detector at its focal plane.
///
/// # Errors
/// [`Error::InvalidParameter`] for non‑positive sizes, a zero order, a
/// symmetric angle that does not exist (`|mλ₀/Λ| ≥ 2`), or when a traced
/// alignment solve does not bracket.
#[allow(clippy::too_many_arguments)]
fn grating_spectrometer(
    catalogue: &MaterialLibrary,
    collimator_focal_mm: f64,
    camera_focal_mm: f64,
    lines_per_mm: f64,
    order: i32,
    design_wavelength_nm: f64,
    beam_semi_mm: f64,
) -> Result<SequentialSystem> {
    let f_coll = positive_nominal(collimator_focal_mm, "spectrometer collimator focal length")?;
    let f_cam = positive_nominal(camera_focal_mm, "spectrometer camera focal length")?;
    let lines = positive_nominal(lines_per_mm, "grating line density")?;
    let beam_semi = positive_nominal(beam_semi_mm, "spectrometer beam semi-diameter")?;
    let wavelength = positive_nominal(design_wavelength_nm, "spectrometer design wavelength")?;
    if order == 0 {
        return Err(Error::InvalidParameter(
            "a spectrometer grating needs a non-zero diffraction order".to_string(),
        ));
    }
    let period = 1.0 / lines;
    let q = f64::from(order) * wavelength * 1e-6 / period;
    if q.abs() >= 2.0 {
        return Err(Error::InvalidParameter(format!(
            "no symmetric grating angle exists: |mλ₀/Λ| = {:.3} ≥ 2 for order {order} at {wavelength} nm",
            q.abs()
        )));
    }
    let alpha_rad = (q.abs() / 2.0).asin();
    let s_in_target = -q / 2.0;
    let grating_semi = beam_semi / alpha_rad.cos() + 3.0;
    let camera_semi = beam_semi + 4.0;
    let slit_origin = Vec3::new(0.0, 0.0, -f_coll);
    let make = |grating_tilt: f64, decenter: f64, tilt: f64| -> Result<SequentialSystem> {
        let collimator = mirror_row(
            &MirrorSpec::new(f_coll)?.semi_diameter_mm(beam_semi).tilt_deg(Vec3::new(
                0.0,
                COLLIMATOR_OFF_AXIS_DEG,
                0.0,
            )),
        )?
        .thickness(f_coll);
        let grating = Row::new(0.0, f_cam)
            .mirror()
            .grating(Grating::new(period, order).along_x())
            .tilt_deg(Vec3::new(0.0, grating_tilt, 0.0))
            .semi_diameter(grating_semi);
        let camera = mirror_row(
            &MirrorSpec::new(f_cam)?
                .semi_diameter_mm(camera_semi)
                .tilt_deg(Vec3::new(0.0, tilt, 0.0))
                .decenter_mm(Vec3::new(decenter, 0.0, 0.0)),
        )?
        .thickness(f_cam);
        let system = SystemBuilder::new()
            .row(collimator)
            .row(grating)
            .row(camera)
            .build(catalogue)?;
        Ok(system)
    };
    // Grating tilt on the symmetric-incidence residual.
    let tilt_guess = if q >= 0.0 { alpha_rad } else { -alpha_rad }.to_degrees();
    let grating_probes: Vec<f64> = (-12..=12).map(|k| tilt_guess + 2.5 * f64::from(k)).collect();
    let grating_tilt = solve_bracketed(
        &grating_probes,
        |t| {
            let (_, tangential) = chief_residuals(&make(t, 0.0, 0.0)?, slit_origin, wavelength, 1, 0)?;
            Ok(tangential - s_in_target)
        },
        "the spectrometer grating tilt",
    )?;
    let (decenter, tilt) = solve_centring(
        |d, t| make(grating_tilt, d, t),
        slit_origin,
        wavelength,
        2,
        1,
        "camera mirror",
    )?;
    let detector_semi = (f_cam * 0.25).max(2.0 * beam_semi);
    // The detector row: a plane one camera focal length past the camera
    // mirror, centred and squared onto the design chief ray by its own
    // break (the fold frame after the camera mirror does not run along
    // the returning chief, so an un-broken image plane would sit
    // f·tan δ off the λ₀ focus).
    let make_full = |det_decenter: f64, det_tilt: f64| -> Result<SequentialSystem> {
        let mut system = make(grating_tilt, decenter, tilt)?;
        system.push(
            SeqSurface::new(
                Surface::new(Arc::new(Conic::plane()), Arc::new(PassThrough))
                    .with_aperture(Aperture::circular(detector_semi)),
                Arc::new(Vacuum),
                0.0,
            )
            .with_role(SurfaceRole::Image)
            .with_break(CoordinateBreak::new(
                Vec3::new(det_decenter, 0.0, 0.0),
                Vec3::new(0.0, det_tilt, 0.0),
            )),
        );
        system.validate()?;
        Ok(system)
    };
    let (det_decenter, det_tilt) = solve_centring(make_full, slit_origin, wavelength, 3, 2, "detector")?;
    make_full(det_decenter, det_tilt)
}

/// A Czerny–Turner spectrometer: slit, concave collimating mirror, plane
/// reflection grating, concave camera mirror and focal‑plane detector, in
/// the unfolded sequential spelling described on the module. See
/// [`grating_spectrometer`] for the layout and errors.
#[allow(clippy::too_many_arguments)]
pub fn czerny_turner(
    catalogue: &MaterialLibrary,
    collimator_focal_mm: f64,
    camera_focal_mm: f64,
    lines_per_mm: f64,
    order: i32,
    design_wavelength_nm: f64,
    beam_semi_mm: f64,
) -> Result<SequentialSystem> {
    grating_spectrometer(
        catalogue,
        collimator_focal_mm,
        camera_focal_mm,
        lines_per_mm,
        order,
        design_wavelength_nm,
        beam_semi_mm,
    )
}

/// A Littrow (autocollimation) spectrometer: one concave mirror used twice
/// — collimator on the way out, camera on the way back — with the plane
/// grating at the symmetric Littrow angle, so the design wavelength
/// returns on itself and focuses at the centre of the focal plane while
/// other wavelengths walk across it. Slit and detector both sit one focal
/// length from the mirror, on opposite sides of its axis in the unfolded
/// spelling. See [`grating_spectrometer`] for the shared layout and
/// errors.
pub fn littrow(
    catalogue: &MaterialLibrary,
    focal_mm: f64,
    lines_per_mm: f64,
    order: i32,
    design_wavelength_nm: f64,
    beam_semi_mm: f64,
) -> Result<SequentialSystem> {
    grating_spectrometer(
        catalogue,
        focal_mm,
        focal_mm,
        lines_per_mm,
        order,
        design_wavelength_nm,
        beam_semi_mm,
    )
}

/// Front/back focal distances (mm) of a symmetric biconvex singlet of
/// radius `radius_mm` (both faces), thickness `thickness_mm` and index
/// `index`, from its paraxial ABCD matrix: `(front_focal_mm,
/// back_focal_mm)` measured from the front/rear vertices.
fn symmetric_singlet_focals(radius_mm: f64, thickness_mm: f64, index: f64) -> (f64, f64) {
    let phi = (index - 1.0) / radius_mm;
    let a = 1.0 - (thickness_mm / index) * phi;
    let d = a;
    let power = 2.0 * phi - (thickness_mm / index) * phi * phi;
    (d / power, a / power)
}

/// A prism spectrometer: slit, symmetric‑singlet collimator, an equilateral
/// (60°) prism used at minimum deviation for the design wavelength, a
/// matching singlet camera centred on the deviated design chief ray, and
/// a focal‑plane detector at the camera's back focus. The prism entrance
/// face is tilted to the minimum‑deviation incidence
/// `i₁ = asin(n(λ₀) sin(A/2))`; the exit‑face tilt is solved on the traced
/// chief deviation so the design wavelength sits exactly at minimum
/// deviation, still `δ_min(λ₀) = 2i₁ − A`. The prism is written as its two
/// faces (tilted planes in glass): for the chief ray and any ray the
/// deviation depends only on the face orientations, which the sequential
/// trace applies exactly.
///
/// `lens_radius_mm`/`lens_thickness_mm` describe both the collimator and
/// the camera singlet (a symmetric instrument); the slit sits at the
/// collimator's front focal point and the detector at the camera's back
/// focal point, both at the design wavelength.
///
/// # Errors
/// [`Error::InvalidParameter`] for non‑positive sizes, an unknown glass,
/// a prism incidence that cannot exist, or when a traced alignment solve
/// does not bracket.
#[allow(clippy::too_many_arguments)]
pub fn prism_spectrometer(
    catalogue: &MaterialLibrary,
    lens_radius_mm: f64,
    lens_thickness_mm: f64,
    collimator_to_prism_mm: f64,
    prism_thickness_mm: f64,
    prism_to_camera_mm: f64,
    glass_name: &str,
    design_wavelength_nm: f64,
    beam_semi_mm: f64,
) -> Result<SequentialSystem> {
    let radius = positive_nominal(lens_radius_mm, "prism spectrometer lens radius")?;
    let lens_thickness = positive_nominal(lens_thickness_mm, "prism spectrometer lens thickness")?;
    let to_prism = positive_nominal(collimator_to_prism_mm, "collimator-to-prism distance")?;
    let prism_thickness = positive_nominal(prism_thickness_mm, "prism thickness")?;
    let to_camera = positive_nominal(prism_to_camera_mm, "prism-to-camera distance")?;
    let beam_semi = positive_nominal(beam_semi_mm, "prism spectrometer beam semi-diameter")?;
    let wavelength = positive_nominal(design_wavelength_nm, "prism spectrometer design wavelength")?;
    let n0 = glass(catalogue, glass_name)?.n(wavelength);
    let sin_i1 = n0 * (PRISM_APEX_RAD / 2.0).sin();
    if sin_i1 >= 1.0 {
        return Err(Error::InvalidParameter(format!(
            "no minimum-deviation incidence exists for index {n0} at a 60° apex"
        )));
    }
    let i1_rad = sin_i1.asin();
    let deviation_min = 2.0 * i1_rad - PRISM_APEX_RAD;
    let (front_focal, back_focal) = symmetric_singlet_focals(radius, lens_thickness, n0);
    if !(front_focal > 0.0 && back_focal > 0.0) {
        return Err(Error::InvalidParameter(
            "the prism spectrometer lenses have no positive focal distances".to_string(),
        ));
    }
    let prism_semi = beam_semi / i1_rad.cos() * 1.3 + 8.0;
    let slit_origin = Vec3::new(0.0, 0.0, -front_focal);
    let make = |exit_tilt: f64, decenter: f64, tilt: f64| -> Result<SequentialSystem> {
        let collimator_front = Row::new(radius, lens_thickness)
            .glass(glass_name)
            .semi_diameter(beam_semi);
        let collimator_back = Row::new(-radius, to_prism).semi_diameter(beam_semi);
        let entrance = Row::new(0.0, prism_thickness)
            .glass(glass_name)
            .tilt_deg(Vec3::new(0.0, i1_rad.to_degrees(), 0.0))
            .semi_diameter(prism_semi);
        let exit = Row::new(0.0, to_camera)
            .tilt_deg(Vec3::new(0.0, exit_tilt, 0.0))
            .semi_diameter(prism_semi);
        let camera_front = Row::new(radius, lens_thickness)
            .glass(glass_name)
            .semi_diameter(beam_semi + 2.0)
            .tilt_deg(Vec3::new(0.0, tilt, 0.0))
            .decenter_mm(Vec3::new(decenter, 0.0, 0.0));
        let camera_back = Row::new(-radius, 0.0).semi_diameter(beam_semi + 2.0);
        let system = SystemBuilder::new()
            .row(collimator_front)
            .row(collimator_back)
            .row(entrance)
            .row(exit)
            .row(camera_front)
            .row(camera_back)
            .build(catalogue)?;
        Ok(system)
    };
    let signed_deviation = |system: &SequentialSystem| -> Result<f64> {
        let resolved = system.resolve()?;
        let ray =
            Ray::new(slit_origin, Vec3::z(), wavelength, 1.0).map_err(|e| Error::InvalidParameter(e.to_string()))?;
        let result = trace::trace(&resolved, &ray)?;
        let incoming = result
            .record(1)
            .ok_or_else(|| Error::InvalidParameter("the chief ray did not reach the collimator".to_string()))?
            .direction;
        let outgoing = result
            .record(3)
            .ok_or_else(|| Error::InvalidParameter("the chief ray did not reach the prism exit".to_string()))?
            .direction;
        Ok(incoming.cross(&outgoing).dot(&Vec3::y()).atan2(incoming.dot(&outgoing)))
    };
    // Exit-face tilt relative the entrance frame: the faces of a 60° prism
    // start 60° apart (sign set by the entrance tilt convention above).
    let exit_probes: Vec<f64> = (-10..=10)
        .map(|k| -PRISM_APEX_RAD.to_degrees() + 2.0 * f64::from(k))
        .collect();
    let exit_tilt = solve_bracketed(
        &exit_probes,
        |t| Ok(signed_deviation(&make(t, 0.0, 0.0)?)? - deviation_min),
        "the prism exit-face tilt",
    )?;
    let (decenter, tilt) = solve_centring(
        |d, t| make(exit_tilt, d, t),
        slit_origin,
        wavelength,
        4,
        3,
        "camera lens",
    )?;
    let detector_semi = (back_focal * 0.25).max(2.0 * beam_semi);
    let system = make(exit_tilt, decenter, tilt)?;
    Ok(system.with_image_plane(back_focal, Some(detector_semi))?)
}
