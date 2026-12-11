// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-geometric/src/presets.rs (`plano_convex`,
// `cooke_triplet_50mm`, `double_gauss_100mm`) (MIT OR Apache-2.0).
//!
//! Built-in prescriptions, usable as test cases.
//!
//! Every preset takes a [`MaterialLibrary`] and resolves its glasses by name
//! there, so a catalogue change moves the numbers rather than hiding an index
//! in this file. Lengths are millimetres and angles degrees.
//!
//! Changes from tpt: metres to millimetres, `MaterialLibrary` instead of
//! `MaterialDatabase`, the aperture stop is declared by role (surface 3 of the
//! Cooke triplet, as in the source tutorial), and the image plane is a separate
//! call ([`SequentialSystem::with_image_plane`]) instead of an extra row, so the
//! back focal distance stays measurable from the last optical surface —
//! [`crate::paraxial::ParaxialSystem::bfl`] measures from the last
//! [`crate::system::SurfaceRole::Normal`] row, whatever follows it.

use taffeta_core::material::MaterialLibrary;

use crate::builder::{Row, SystemBuilder};
use crate::error::Result;
use crate::system::SequentialSystem;

/// A plano-convex singlet: a spherical front surface of radius `radius_mm`,
/// a flat back surface, and a flat image plane `image_distance_mm` behind it.
///
/// `thickness_mm` is the centre thickness and `semi_diameter_mm` the clear
/// semi-diameter of both glass surfaces.
///
/// # Errors
/// [`SeqError::UnknownGlass`](crate::SeqError::UnknownGlass) for a glass the
/// catalogue does not hold, and the builder's row errors.
pub fn plano_convex(
    catalogue: &MaterialLibrary,
    radius_mm: f64,
    semi_diameter_mm: f64,
    thickness_mm: f64,
    glass: &str,
    image_distance_mm: f64,
) -> Result<SequentialSystem> {
    SystemBuilder::new()
        .row(
            Row::new(radius_mm, thickness_mm)
                .glass(glass)
                .semi_diameter(semi_diameter_mm),
        )
        .row(Row::new(0.0, image_distance_mm).semi_diameter(semi_diameter_mm))
        .build(catalogue)?
        .with_image_plane(0.0, Some(semi_diameter_mm))
}

/// The Cooke triplet of Optiland's "Tutorial 3d" case study: 50 mm focal
/// length, three elements, a stop on the back of the middle element.
///
/// The prescription is the tutorial's final optimised design, which reports a
/// focal length of 50.002 mm; the glasses are SK16 (crown) and F2 (flint), so
/// the catalogue must hold `sk16` and `f2`. The tutorial publishes no
/// semi-diameters, so all six surfaces are given the 6 mm of the collected
/// tpt preset; the stop is surface 3 (the back of the F2 element), which is
/// where the tutorial puts it.
///
/// The returned system ends at the last glass surface, so
/// [`ParaxialSystem::bfl`](crate::paraxial::ParaxialSystem::bfl) reports the
/// back focal distance at the published 43.5928 mm; append an image plane with
/// [`SequentialSystem::with_image_plane`] to trace spots.
///
/// # Errors
/// [`SeqError::UnknownGlass`](crate::SeqError::UnknownGlass) when `sk16` or `f2`
/// is missing.
pub fn cooke_triplet_50mm(catalogue: &MaterialLibrary) -> Result<SequentialSystem> {
    const SEMI_DIAMETER_MM: f64 = 6.0;
    SystemBuilder::new()
        .row(Row::new(30.0189, 4.0).glass("sk16").semi_diameter(SEMI_DIAMETER_MM))
        .row(Row::new(-63.0945, 4.21698).semi_diameter(SEMI_DIAMETER_MM))
        .row(Row::new(-18.2466, 4.0).glass("f2").semi_diameter(SEMI_DIAMETER_MM))
        .row(Row::new(31.338, 2.17393).semi_diameter(SEMI_DIAMETER_MM))
        .row(Row::new(623.507, 4.0).glass("sk16").semi_diameter(SEMI_DIAMETER_MM))
        .row(Row::new(-16.4225, 43.5928).semi_diameter(SEMI_DIAMETER_MM))
        .with_stop(3)
        .build(catalogue)
}

/// The six-element, 100.2 mm, f/1.7 Double Gauss of Lautenbacher and Brendel
/// (Agfa, U.S. Patent 2,784,643), in the prescription tabulated by the COMSOL
/// "Double Gauss Lens" model (1095781).
///
/// Blank radii of the table are flat surfaces, and the cemented pairs have no
/// air gap. The catalogue must hold `s-lam3`, `s-bah11` and `n-sf5`. The last
/// row's 61.418 mm is the published back focal distance, which the paraxial
/// model reproduces from the last surface.
///
/// # Errors
/// [`SeqError::UnknownGlass`](crate::SeqError::UnknownGlass) for a missing
/// glass.
pub fn double_gauss_100mm(catalogue: &MaterialLibrary) -> Result<SequentialSystem> {
    SystemBuilder::new()
        .row(Row::new(75.050, 9.000).glass("s-lam3").semi_diameter(33.0))
        .row(Row::new(270.700, 0.100).semi_diameter(33.0))
        .row(Row::new(39.270, 16.510).glass("s-bah11").semi_diameter(27.5))
        .row(Row::new(0.0, 0.0).semi_diameter(27.5))
        .row(Row::new(0.0, 2.000).glass("n-sf5").semi_diameter(24.5))
        .row(Row::new(25.650, 10.990).semi_diameter(19.5))
        .row(Row::new(0.0, 13.000).semi_diameter(18.6))
        .row(Row::new(-31.870, 7.030).glass("n-sf5").semi_diameter(18.5))
        .row(Row::new(0.0, 0.0).semi_diameter(18.5))
        .row(Row::new(0.0, 8.980).glass("s-lam3").semi_diameter(21.0))
        .row(Row::new(-43.510, 0.100).semi_diameter(21.0))
        .row(Row::new(221.140, 7.980).glass("s-bah11").semi_diameter(23.0))
        .row(Row::new(-88.790, 61.418).semi_diameter(23.0))
        .with_stop(6)
        .build(catalogue)
}

#[cfg(test)]
mod tests {
    use super::*;
    use taffeta_core::material::{Constant, Vacuum};
    use taffeta_materials::{NavetteMaterial, SellmeierN, presets::presets};

    /// A catalogue with the glasses the presets need.
    ///
    /// The three non-preset glasses use the Sellmeier fits of their datasheets,
    /// with `(Bᵢ, Cᵢ)` in µm²: Schott N-SF5, and OHARA S-LAM3 and S-BAH11.
    fn catalogue() -> MaterialLibrary {
        let mut library = presets();
        library.insert(std::sync::Arc::new(Vacuum));
        // SK16 at its published d-line index; the reference test does the same.
        library.insert(std::sync::Arc::new(Constant::real("SK16", 1.62041)));
        library.insert(std::sync::Arc::new(NavetteMaterial::new(
            "s-lam3",
            SellmeierN::from_pairs([
                (1.642_587_13, 0.008_682_460_20),
                (0.239_634_610, 0.035_122_624_2),
                (1.224_830_26, 116.604_369),
            ]),
        )));
        library.insert(std::sync::Arc::new(NavetteMaterial::new(
            "s-bah11",
            SellmeierN::from_pairs([
                (1.571_388_60, 0.009_108_079_36),
                (0.147_869_313, 0.040_240_168_4),
                (1.280_928_46, 130.399_367),
            ]),
        )));
        library.insert(std::sync::Arc::new(NavetteMaterial::new(
            "n-sf5",
            SellmeierN::from_pairs([
                (1.524_818_89, 0.011_254_756),
                (0.187_085_527, 0.058_899_539_2),
                (1.427_290_15, 129.141_675),
            ]),
        )));
        library
    }

    #[test]
    fn the_presets_build() {
        let cat = catalogue();
        let singlet = plano_convex(&cat, 51.68, 12.5, 4.0, "N-BK7", 95.0).unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(singlet.len(), 3);
        let cooke = cooke_triplet_50mm(&cat).unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(cooke.len(), 6);
        assert_eq!(cooke.stop_index(), Some(3));
        let gauss = double_gauss_100mm(&cat).unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(gauss.len(), 13);
        assert_eq!(gauss.stop_index(), Some(6));
    }

    #[test]
    fn a_missing_glass_is_reported_with_a_suggestion() {
        // A catalogue with `SK16` and `f2` only: the Cooke triplet also needs
        // nothing else, so remove `SK16`'s registration to provoke the error.
        let mut cat = MaterialLibrary::new();
        cat.insert(std::sync::Arc::new(Constant::real("SK15", 1.62041)));
        cat.insert(std::sync::Arc::new(NavetteMaterial::new("f2", SellmeierN::f2())));
        match cooke_triplet_50mm(&cat).err() {
            Some(crate::SeqError::UnknownGlass { name, suggestion }) => {
                assert_eq!(name, "sk16");
                assert!(suggestion.is_some(), "expected a suggestion");
            }
            other => panic!("expected an unknown glass, got {other:?}"),
        }
    }
}
