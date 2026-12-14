//! The closed-form planes of the roofed solids the prism tests build.
//!
//! Each fixture is written out from the geometry the documentation states — an
//! extruded section's own half-spaces, plus the two roof planes tilted `±θ/2`
//! about the ridge — so the trace, the walk oracle and the Jones oracle all
//! compare against one description of the solid, and none of them against the
//! builder.
//!
//! The order of the planes is the order the fixtures and the tests name them in:
//! the working faces first, then the roof pair, then the two ends.

#![allow(dead_code)]

use taffeta_core::Vec3;

use super::oracle::{Face, Optic};

/// N-BK7's helium-d-line index, which the fixtures build their glass at.
pub const N_GLASS: f64 = 1.5168;

/// `sin 22.5°`.
pub const SIN_HALF: f64 = 0.382_683_432_365_089_8;
/// `cos 22.5°`.
pub const COS_HALF: f64 = 0.923_879_532_511_286_7;

/// The bare N-BK7-to-air interface.
pub fn bare() -> Optic {
    Optic::Refractive {
        n_inside: N_GLASS,
        n_outside: 1.0,
    }
}

/// The Amici roof prism's six planes, in this order: the entrance (the `x` leg),
/// the exit (the `y` leg), roof A, roof B, and the two ends.
///
/// The hypotenuse's plane is `x + y = leg`; the ridge stands `h = length/2`
/// outside it for a 90° roof, so each roof plane passes through one of the
/// hypotenuse's long edges (`z = +h` for the `+z`-leaning face, `z = −h` for the
/// other) and through the ridge. `ridge_angle_deg` is the dihedral the two roof
/// faces meet at, so each is `θ/2` from the hypotenuse.
pub fn amici(leg_mm: f64, length_mm: f64, ridge_angle_deg: f64) -> Vec<Face> {
    let half = length_mm / 2.0;
    let half_ridge = 0.5 * ridge_angle_deg.to_radians();
    let (sin, cos) = half_ridge.sin_cos();
    let diagonal = Vec3::new(1.0, 1.0, 0.0).normalize();
    vec![
        Face::through(Vec3::zeros(), -Vec3::y(), bare()),
        Face::through(Vec3::zeros(), -Vec3::x(), bare()),
        Face::through(Vec3::new(leg_mm, 0.0, half), diagonal * cos + Vec3::z() * sin, bare()),
        Face::through(Vec3::new(0.0, leg_mm, -half), diagonal * cos - Vec3::z() * sin, bare()),
        Face::through(Vec3::new(0.0, 0.0, half), Vec3::z(), Optic::Stop),
        Face::through(Vec3::new(0.0, 0.0, -half), -Vec3::z(), Optic::Stop),
    ]
}

/// The roof pentaprism's eight planes, in this order: the entrance, the exit, the
/// truncation, the unroofed reflector (reflecting face B), the roofed face A's two
/// roof planes (`+z`-leaning first), and the two ends.
///
/// Every optic here is the one the built solid carries: the unroofed reflector is
/// the only `Mirror` — it is met at 22.5°, below the glass's 41.24° critical
/// angle, so an uncoated face there would pass the beam — while the roof pair and
/// the truncation are bare refracting faces, met at 49.21° and never. The roof
/// pair therefore reflects by total internal reflection, with the retardance a
/// TIR at that angle carries.
///
/// The section is the pentagon of `PrismSection::pentaprism` written out in closed
/// form: the two 90° faces are the axes' own legs, and the two 112.5° ones leave
/// each at 45° for the reflectors.
pub fn roof_pentaprism(face_mm: f64, length_mm: f64) -> Vec<Face> {
    let polygon = [
        (0.0, 0.0),
        (face_mm, 0.0),
        (face_mm * (1.0 + SIN_HALF), face_mm * COS_HALF),
        (face_mm * COS_HALF, face_mm * (1.0 + SIN_HALF)),
        (0.0, face_mm),
    ];
    let half = length_mm / 2.0;
    let edge = |index: usize| {
        let (x0, y0) = polygon[index];
        let (x1, y1) = polygon[(index + 1) % polygon.len()];
        let (dx, dy) = (x1 - x0, y1 - y0);
        let length = dx.hypot(dy);
        (
            Vec3::new(f64::midpoint(x0, x1), f64::midpoint(y0, y1), 0.0),
            Vec3::new(dy / length, -dx / length, 0.0),
        )
    };
    let (entrance, entrance_normal) = edge(0);
    let (exit, exit_normal) = edge(4);
    let (truncation, truncation_normal) = edge(2);
    let (reflector, reflector_normal) = edge(3);
    let (roofed, roofed_normal) = edge(1);
    let root_half = core::f64::consts::FRAC_1_SQRT_2;
    vec![
        Face::through(entrance, entrance_normal, bare()),
        Face::through(exit, exit_normal, bare()),
        Face::through(truncation, truncation_normal, bare()),
        Face::through(reflector, reflector_normal, Optic::Mirror),
        Face::through(
            roofed + Vec3::z() * half,
            roofed_normal * root_half + Vec3::z() * root_half,
            bare(),
        ),
        Face::through(
            roofed - Vec3::z() * half,
            roofed_normal * root_half - Vec3::z() * root_half,
            bare(),
        ),
        Face::through(Vec3::new(0.0, 0.0, half), Vec3::z(), Optic::Stop),
        Face::through(Vec3::new(0.0, 0.0, -half), -Vec3::z(), Optic::Stop),
    ]
}
