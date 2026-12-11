// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-geometric/src/abcd.rs (MIT OR Apache-2.0).
//! ABCD matrix formalism for paraxial systems.
//!
//! Ray-vector convention: a column `(y, u)` — transverse height in mm and
//! paraxial angle in radians. The determinant of a refraction matrix is
//! `n₁/n₂`, so a whole system traced from index `n₁` into index `n₂` has
//! `det = n₁/n₂`; in one index the determinant is 1, the symplectic condition.
//!
//! Changes from tpt: `f64` instead of a generic scalar (the automatic
//! differentiation pass is not ported), and `nalgebra`'s `Matrix2` instead of
//! the private one, so matrices compose with the rest of the workspace.

use taffeta_core::nalgebra::Matrix2;

/// Free-space propagation over the distance `d` in mm.
#[must_use]
pub fn free_space(d: f64) -> Matrix2<f64> {
    Matrix2::new(1.0, d, 0.0, 1.0)
}

/// Thin lens of focal length `f` in mm (positive is converging).
#[must_use]
pub fn thin_lens(f: f64) -> Matrix2<f64> {
    Matrix2::new(1.0, 0.0, -1.0 / f, 1.0)
}

/// Refraction at a spherical surface of curvature `c` (1/mm) from index `n1`
/// into `n2`. Determinant `n1/n2`.
#[must_use]
pub fn refracting_surface(n1: f64, n2: f64, c: f64) -> Matrix2<f64> {
    Matrix2::new(1.0, 0.0, (n1 - n2) * c / n2, n1 / n2)
}

/// Reflection off a spherical mirror of curvature `c` (1/mm), unfolded about
/// the mirror: it acts like a lens with determinant 1 (the index sign flip of
/// the unfolded convention).
///
/// The sign follows `taffeta_core`: a surface's sag is `c·r²/2`, so the centre
/// of curvature sits at `z = +1/c` and the mirror that is concave toward the
/// incoming beam (and therefore converging) has `c < 0`, with focal length
/// `|R|/2 = −1/(2c)`. This is the same power
/// [`taffeta_core::Interaction::paraxial_power`] reports (`−2·n·c`), which is
/// what the sequential paraxial trace uses; the collected tpt matrix assumed
/// `c > 0` for that mirror and was transposed in sign here.
#[must_use]
pub fn mirror(c: f64) -> Matrix2<f64> {
    Matrix2::new(1.0, 0.0, 2.0 * c, 1.0)
}

/// A Keplerian telescope: two thin lenses `f1` and `f2` separated by
/// `f1 + f2` — afocal, with angular magnification `−f1/f2`.
#[must_use]
pub fn keplerian_telescope(f1: f64, f2: f64) -> Matrix2<f64> {
    thin_lens(f2) * free_space(f1 + f2) * thin_lens(f1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn determinants_are_the_index_ratio() {
        let m = refracting_surface(1.0, 1.5, 0.02);
        assert!((m.determinant() - 1.0 / 1.5).abs() < 1e-15);
        assert!((mirror(-0.02).determinant() - 1.0).abs() < 1e-15);
        assert!((free_space(12.0).determinant() - 1.0).abs() < 1e-15);
    }

    #[test]
    fn a_single_thin_lens_has_its_focal_length() {
        // A parallel ray at height 1 leaves with slope −1/f.
        let m = thin_lens(100.0);
        let out = m * taffeta_core::nalgebra::Vector2::new(1.0, 0.0);
        assert!((out[1] + 1.0 / 100.0).abs() < 1e-15);
    }

    #[test]
    fn a_mirror_of_radius_minus_100_focuses_at_50() {
        // c = −1/100 is the concave mirror facing the incoming beam: f = 50 mm,
        // so the ray crosses the axis 50 mm along the reflected axis.
        let m = mirror(-0.01);
        let out = m * taffeta_core::nalgebra::Vector2::new(1.0, 0.0);
        assert!((1.0 + 50.0 * out[1]).abs() < 1e-12, "{out:?}");
    }

    #[test]
    fn a_mirror_matrix_matches_the_core_power() {
        // The matrix must reproduce `n' u' = n u − y·φ` with core's mirror power.
        use taffeta_core::Interaction;
        for c in [-0.02_f64, -0.005, 0.004] {
            let power =
                taffeta_core::interaction::Reflective::default().paraxial_power(c, 1.0, 1.0, 550.0);
            let out = mirror(c) * taffeta_core::nalgebra::Vector2::new(0.3, 0.01);
            assert!((out[1] - (0.01 - 0.3 * power)).abs() < 1e-15, "{c}");
        }
    }

    #[test]
    fn a_keplerian_telescope_is_afocal() {
        let (f1, f2) = (100.0, -20.0);
        let m = keplerian_telescope(f1, f2);
        // Afocal means no power: the (1, 0) element vanishes.
        assert!(m[(1, 0)].abs() < 1e-12, "{m:?}");
        assert!((m[(0, 0)] - -f2 / f1).abs() < 1e-12, "{m:?}");
        assert!((m[(1, 1)] - -f1 / f2).abs() < 1e-12, "{m:?}");
        assert!((m[(0, 1)] - (f1 + f2)).abs() < 1e-12, "{m:?}");
    }
}
