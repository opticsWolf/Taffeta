//! The Taffeta catalogue: named optical components and systems, by generator and by preset.
//!
//! This module is an index over the builders and presets that already live in the
//! workspace — it adds no new tracing physics:
//!
//! | Entry kind | Built from |
//! |---|---|
//! | [`EntryKind::Lens`] | the parametric generators in [`crate::lenses`] (singlet, cemented and air‑spaced achromats, aspheric singlet) and the plano‑convex preset |
//! | [`EntryKind::LensSystem`] | the published prescriptions in `taffeta_seq::presets` (Cooke triplet, Double Gauss), the eyepiece assemblies below, and the combined instruments (telescopes, binoculars, spotting scope, microscopes) assembled from catalogue objective/eyepiece generators and prism erectors |
//! | [`EntryKind::Mirror`] | the mirror rows of [`crate::lenses`] (fold mirror, spherical and off‑axis paraboloid mirrors) |
//! | [`EntryKind::Prism`] | `taffeta_waveguide` prism sections and roof prisms |
//!
//! Every entry has a stable id ([`CatalogueEntry::id`]) and a default instance that
//! [`build`] constructs from a glass catalogue. The default instance is the entry's
//! catalogue form; the parametric generators behind it (`SingletSpec`, `AchromatSpec`,
//! `fold_mirror`, the prism builders) accept other focal lengths, glasses and sizes
//! directly.
//!
//! [`summaries`] builds every entry and reports its surface count and, for sequential
//! systems, its paraxial effective focal length at the d line; [`manifest_json`]
//! serialises the same index. Both are how the catalogue is listed, tested and
//! inspected — there is no second, hand‑maintained table to drift from the code.
//!
//! Provenance is per entry: generators are original to Taffeta; the Cooke triplet and
//! Double Gauss prescriptions are published designs, credited in
//! [`CatalogueEntry::provenance`] and in the `taffeta_seq::presets` module that holds
//! their numbers.
//!
//! Units are the workspace's: millimetres, nanometres, degrees.

use std::sync::Arc;

use crate::catadioptric;
use crate::spectro;
use serde_json::{Value, json};
use taffeta_core::material::{Material, MaterialLibrary, Vacuum};
use taffeta_materials::{ModelGlass, NavetteMaterial};
use taffeta_seq::SequentialSystem;
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_waveguide::{
    Prism, PrismBuilder, PrismSection, RoofPrism, Scene, SceneSurface, amici_roof, roof_pentaprism,
};

use crate::roof_systems::schmidt_pechan;

use crate::error::{Error, Result};
use crate::lenses::{
    Achromat, AchromatSpec, AirSpacedDoublet, AirSpacedDoubletSpec, Apochromat, ApochromatCoupling, ApochromatSpec,
    AsphericSinglet, AsphericSingletSpec, MirrorSpec, Singlet, SingletSpec, fold_mirror, mirror_row, off_axis_parabola,
};

/// Which sort of thing a catalogue entry is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EntryKind {
    /// A single lens element or cemented group, as a sequential system.
    Lens,
    /// A complete multi‑element lens system, as a sequential system.
    LensSystem,
    /// A mirror component (a builder `Row` to place in a system).
    Mirror,
    /// A prism solid in a non‑sequential scene.
    Prism,
}

impl EntryKind {
    /// The word used in the manifest.
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::Lens => "lens",
            Self::LensSystem => "lens_system",
            Self::Mirror => "mirror",
            Self::Prism => "prism",
        }
    }
}

/// One named catalogue entry: its stable id, its kind, and where it comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CatalogueEntry {
    /// Stable identifier, e.g. `lens.achromat.bk7-sf11-100`.
    pub id: &'static str,
    /// Human‑readable name.
    pub name: &'static str,
    /// What sort of entry this is.
    pub kind: EntryKind,
    /// One line on what the entry is and its default instance.
    pub description: &'static str,
    /// Where the design comes from: an original generator, or a published
    /// prescription with its source.
    pub provenance: &'static str,
}

/// The catalogue, in the order it is listed.
pub const ENTRIES: &[CatalogueEntry] = &[
    CatalogueEntry {
        id: "lens.singlet.bk7-100",
        name: "Singlet, N-BK7, f = 100 mm",
        kind: EntryKind::Lens,
        description: "Equiconvex singlet solved for 100 mm in N-BK7, with image plane at the focus; \
                      bending, thickness and glass are the `SingletSpec` parameters.",
        provenance: "original generator (`lenses::Singlet`)",
    },
    CatalogueEntry {
        id: "lens.achromat.bk7-sf11-100",
        name: "Cemented achromat, N-BK7/N-SF11, f = 100 mm",
        kind: EntryKind::Lens,
        description: "Cemented crown/flint doublet solved for 100 mm, with image plane at the focus; \
                      the glass pair and focal length are the `AchromatSpec` parameters.",
        provenance: "original generator (`lenses::Achromat`)",
    },
    CatalogueEntry {
        id: "lens.doublet.air-spaced.bk7-sf11-100",
        name: "Air-spaced doublet, N-BK7/N-SF11, f = 100 mm",
        kind: EntryKind::Lens,
        description: "Two equiconvex elements (N-BK7 crown, N-SF11 flint) separated by a 2 mm air gap, \
                      solved for 100 mm, with image plane at the focus.",
        provenance: "original generator (`lenses::AirSpacedDoublet`)",
    },
    CatalogueEntry {
        id: "lens.aspheric-singlet.bk7-100",
        name: "Aspheric singlet, N-BK7, f = 100 mm",
        kind: EntryKind::Lens,
        description: "Equiconvex N-BK7 singlet solved for 100 mm with a conic front surface (K = −0.5) \
                      and an r⁴ term of −2×10⁻⁶ mm⁻³, the moulded‑asphere form.",
        provenance: "original generator (`lenses::AsphericSinglet`)",
    },
    CatalogueEntry {
        id: "lens.apochromat.fpl53-f2-sf11-100",
        name: "Apochromatic triplet, S-FPL53/F2/N-SF11, f = 100 mm",
        kind: EntryKind::Lens,
        description: "Air-spaced apochromatic triplet (anomalous-dispersion S-FPL53 positive, F2 negative, \
                      N-SF11 positive) whose powers bring the g, F and C foci together, solved for 100 mm, \
                      semi-diameter 12.5 mm, with image plane at the focus.",
        provenance: "original generator (`lenses::Apochromat`); S-FPL53 fit from the refractiveindex.info shelf (CC0)",
    },
    CatalogueEntry {
        id: "lens.apochromat.cemented.fpl53-f2-sf11-100",
        name: "Cemented apochromatic triplet, S-FPL53/F2/N-SF11, f = 100 mm",
        kind: EntryKind::Lens,
        description: "The same three glasses cemented face to face (four surfaces, shared cement interfaces), \
                      solved for 100 mm apochromatically, semi-diameter 10 mm, with image plane.",
        provenance: "original generator (`lenses::Apochromat`, cemented coupling)",
    },
    CatalogueEntry {
        id: "lens.apochromat.oil-coupled.fpl53-f2-sf11-100",
        name: "Oil-coupled apochromatic triplet, S-FPL53/F2/N-SF11, f = 100 mm",
        kind: EntryKind::Lens,
        description: "The same three glasses as separate elements with 0.1 mm coupling-oil layers (n = 1.515) \
                      between them, solved for 100 mm apochromatically, semi-diameter 12.5 mm, with image plane.",
        provenance: "original generator (`lenses::Apochromat`, oil-coupled coupling)",
    },
    CatalogueEntry {
        id: "lens.plano-convex.bk7-100",
        name: "Plano-convex singlet, N-BK7, f ≈ 100 mm",
        kind: EntryKind::Lens,
        description: "Plano-convex singlet of 51.68 mm front radius in N-BK7 (f ≈ 100 mm).",
        provenance: "preset (`taffeta_seq::presets::plano_convex`)",
    },
    CatalogueEntry {
        id: "system.cooke-triplet-50mm",
        name: "Cooke triplet, f = 50 mm",
        kind: EntryKind::LensSystem,
        description: "Three-element Cooke triplet at 50 mm (N-SK16/F2), stop on the middle element's back surface; \
                      the published design's SK16 crown is modelled with the current N-SK16 preset.",
        provenance: "published prescription (Taylor's Cooke triplet via Optiland's tutorial case study); \
                     published SK16 modelled with the current N-SK16 preset",
    },
    CatalogueEntry {
        id: "system.double-gauss-100mm",
        name: "Double Gauss, f = 100 mm",
        kind: EntryKind::LensSystem,
        description: "Six-element Double Gauss at 100.2 mm, f/1.7 (S-LAM3/S-BAH11/N-SF5), after Lautenbacher & Brendel.",
        provenance: "published prescription (US Patent 2,784,643, via the COMSOL Double Gauss model)",
    },
    CatalogueEntry {
        id: "system.cooke-triplet-75mm",
        name: "Cooke triplet, scaled to f = 75 mm",
        kind: EntryKind::LensSystem,
        description: "The published Cooke triplet prescription scaled uniformly (radii, thicknesses, \
                      apertures) from its 50 mm form to a 75 mm focal length.",
        provenance: "published prescription, scaled (`catalogue::cooke_triplet_scaled`)",
    },
    CatalogueEntry {
        id: "system.double-gauss-50mm",
        name: "Double Gauss, scaled to f = 50 mm",
        kind: EntryKind::LensSystem,
        description: "The published six-element Double Gauss prescription scaled uniformly from its \
                      100.2 mm form to a 50 mm focal length.",
        provenance: "published prescription, scaled (`catalogue::double_gauss_scaled`)",
    },
    CatalogueEntry {
        id: "system.tessar-50mm",
        name: "Tessar, f = 50 mm at f/5.5 (1902 patent)",
        kind: EntryKind::LensSystem,
        description: "Rudolph's four-element Tessar: two singlets ahead of the stop and a cemented \
                      rear doublet, at the patent's 50 mm / f/5.5 form. The patent's four glasses \
                      are specified by nD/Vd only and are modelled from those numbers on the normal \
                      line under their own names.",
        provenance: "published prescription (P. Rudolph, Carl Zeiss, US 721,240 / DE 142,294, 1902, \
                     single example; via the lensed corpus record tessar-1902.50mm), scaled \
                     (`catalogue::tessar_scaled`); patent glasses modelled from nD/Vd, not presets \
                     (nD values verified against the patent's nD/nF/nG′ table)",
    },
    CatalogueEntry {
        id: "system.sonnar-50mm",
        name: "Sonnar, f = 50 mm at f/2 (1931 patent)",
        kind: EntryKind::LensSystem,
        description: "Bertele's six-element Sonnar in three groups (two cemented pairs) at the \
                      patent's 50 mm / f/2 form, stop mid‑way ahead of the rear group. Every glass \
                      is the patent's own Example I nD/V (the front glass 1.6185/60.5, the shared \
                      middle/rear glass 1.6711/47.3), modelled under descriptive names.",
        provenance: "published prescription (L. Bertele, Zeiss Ikon, US 1,998,704 Example I, 1931 \
                     priority), scaled (`catalogue::sonnar_scaled`); geometry via the lensed corpus \
                     record sonnar-1931.50mm, but that record's modern N‑SK16/N‑BAF10 glass \
                     substitutions are replaced by the patent's own glass data",
    },
    CatalogueEntry {
        id: "system.heliar-100mm",
        name: "Heliar, f = 100 mm at f/4 (1901 patent)",
        kind: EntryKind::LensSystem,
        description: "Harting's symmetric five-element Heliar: cemented doublet, central singlet, \
                      stop just behind it, mirrored doublet, at the patent's 100 mm / f/4 form \
                      (80 mm image circle). Its two alternating patent glasses are modelled from \
                      their nD/Vd under their own names.",
        provenance: "published prescription (C. A. H. Harting, Voigtländer, US 716,035, 1901, single \
                     example; via the lensed corpus record heliar-1901.100mm), scaled \
                     (`catalogue::heliar_scaled`); patent glasses modelled from nD/Vd, not presets \
                     (indices verified against the patent text: nD/nG′ 1.5638/1.5811 and \
                     1.6080/1.6217)",
    },
    CatalogueEntry {
        id: "system.telephoto-300mm",
        name: "Telephoto system, f = 300 mm (first-order)",
        kind: EntryKind::LensSystem,
        description: "Positive achromat front group plus negative singlet rear group, gap solved for a \
                      300 mm EFL. A first-order template: no aberration correction is claimed.",
        provenance: "original first-order generator (`catalogue::telephoto_system`)",
    },
    CatalogueEntry {
        id: "system.retrofocus-35mm",
        name: "Retrofocus system, f = 35 mm (first-order)",
        kind: EntryKind::LensSystem,
        description: "Negative singlet front group plus positive achromat rear group, gap solved for a \
                      35 mm EFL. A first-order template: no aberration correction is claimed.",
        provenance: "original first-order generator (`catalogue::retrofocus_system`)",
    },
    CatalogueEntry {
        id: "system.petzval-100mm",
        name: "Petzval system, f = 100 mm (first-order)",
        kind: EntryKind::LensSystem,
        description: "Two cemented achromats separated by a solved gap for a 100 mm EFL — the Petzval \
                      layout. A first-order template: no aberration correction is claimed.",
        provenance: "original first-order generator (`catalogue::petzval_system`)",
    },
    CatalogueEntry {
        id: "eyepiece.ramsden-25",
        name: "Ramsden eyepiece, f ≈ 25 mm",
        kind: EntryKind::LensSystem,
        description: "Two plano-convex N-BK7 singlets, convex faces inward, field stop between them; \
                      classic proportions for a nominal 25 mm focal length (measured EFL in the summary).",
        provenance: "original assembly of catalogue singlet generators (`catalogue::ramsden_eyepiece`)",
    },
    CatalogueEntry {
        id: "eyepiece.kellner-25",
        name: "Kellner eyepiece, f ≈ 25 mm",
        kind: EntryKind::LensSystem,
        description: "Plano-convex field singlet plus a cemented achromat eye lens, field stop between; \
                      nominal 25 mm focal length (measured EFL in the summary).",
        provenance: "original assembly of catalogue generators (`catalogue::kellner_eyepiece`)",
    },
    CatalogueEntry {
        id: "eyepiece.plossl-25",
        name: "Plössl eyepiece, f ≈ 25 mm",
        kind: EntryKind::LensSystem,
        description: "Two cemented achromats (N-BK7/N-SF11) facing each other, field stop between; \
                      nominal 25 mm focal length (measured EFL in the summary).",
        provenance: "original assembly of catalogue achromat generators (`catalogue::plossl_eyepiece`)",
    },
    CatalogueEntry {
        id: "telescope.keplerian-1000-plossl25",
        name: "Keplerian telescope, 1000 mm objective + 25 mm Plössl",
        kind: EntryKind::LensSystem,
        description: "N-BK7/N-SF11 achromat objective (f/8) with a Plössl eyepiece; inverted image, \
                      magnification from the measured focal lengths.",
        provenance: "original assembly of catalogue generators (`catalogue::keplerian_telescope`)",
    },
    CatalogueEntry {
        id: "telescope.galilean-500-neg25",
        name: "Galilean telescope, 500 mm objective + −25 mm eyepiece",
        kind: EntryKind::LensSystem,
        description: "Achromat objective (f/8) with a negative singlet eyepiece; upright image, \
                      positive magnification, no intermediate focus.",
        provenance: "original assembly of catalogue generators (`catalogue::galilean_telescope`)",
    },
    CatalogueEntry {
        id: "telescope.newtonian-1000-plossl25",
        name: "Newtonian telescope, 1000 mm paraboloid + 25 mm Plössl",
        kind: EntryKind::LensSystem,
        description: "Parabolic primary (f/8) and flat 90° fold diagonal focusing beside the tube, \
                      with a Plössl eyepiece.",
        provenance: "original assembly of catalogue generators (`catalogue::newtonian_telescope`)",
    },
    CatalogueEntry {
        id: "telescope.cassegrain-2000-plossl25",
        name: "Cassegrain telescope, 500 mm primary ×4 + 25 mm Plössl",
        kind: EntryKind::LensSystem,
        description: "Parabolic primary (f/8) with a convex hyperboloid secondary of magnification 4 \
                      (2000 mm effective), with a Plössl eyepiece.",
        provenance: "original assembly of catalogue generators (`catalogue::cassegrain_telescope`)",
    },
    CatalogueEntry {
        id: "binocular.porro-8x42",
        name: "Porro binocular, nominal 8×42",
        kind: EntryKind::LensSystem,
        description: "Achromat objective (200 mm, 42 mm clear) with a Porro-pair erector and a Plössl \
                      eyepiece; the measured magnification and exit pupil are carried by the built \
                      `Instrument` (nominal 8×, 42 mm objective).",
        provenance: "original assembly of catalogue generators (`catalogue::binocular_porro`)",
    },
    CatalogueEntry {
        id: "binocular.roof-8x42",
        name: "Roof binocular, nominal 8×42",
        kind: EntryKind::LensSystem,
        description: "The same 200 mm / 42 mm achromat objective and Plössl eyepiece as the Porro form, \
                      with a straight-through Schmidt-Pechan roof erector instead: the beam leaves \
                      parallel to its entrance direction and the image is erect in both axes.",
        provenance: "original assembly of catalogue generators (`catalogue::binocular_roof`)",
    },
    CatalogueEntry {
        id: "scope.spotting-60-schmidt-pechan",
        name: "Spotting scope, 60 mm apochromat + Schmidt-Pechan",
        kind: EntryKind::LensSystem,
        description: "Apochromatic triplet objective (400 mm, 60 mm clear) with a straight-through \
                      Schmidt-Pechan roof erector and a Plössl eyepiece — the erect-image \
                      straight-through spotting-scope form (the beam leaves parallel, as traced).",
        provenance: "original assembly of catalogue generators (`catalogue::spotting_scope`)",
    },
    CatalogueEntry {
        id: "telescope.terrestrial-1000-porro",
        name: "Terrestrial telescope, 1000 mm objective + Porro erector + Plössl",
        kind: EntryKind::LensSystem,
        description: "Achromat objective (1000 mm at f/8) with a Porro-pair erector and Plössl \
                      eyepiece: the Keplerian train made erect for land use, positive magnification.",
        provenance: "original assembly of catalogue generators (`catalogue::terrestrial_telescope`)",
    },
    CatalogueEntry {
        id: "microscope.finite-160",
        name: "Finite microscope, 160 mm tube, 10× objective",
        kind: EntryKind::LensSystem,
        description: "Achromat objective of 16 mm focal length imaging onto the 160 mm tube plane \
                      (lateral −10×), with a Plössl eyepiece; total magnification at the 250 mm near \
                      point is carried by the built `Microscope`.",
        provenance: "original assembly of catalogue generators (`catalogue::microscope_finite`)",
    },
    CatalogueEntry {
        id: "microscope.infinity-200",
        name: "Infinity microscope, 200 mm tube lens, 16 mm objective",
        kind: EntryKind::LensSystem,
        description: "Infinity-corrected achromat objective (16 mm) whose collimated output the \
                      200 mm achromat tube lens images to the eyepiece field plane (lateral −12.5×), \
                      with a Plössl eyepiece.",
        provenance: "original assembly of catalogue generators (`catalogue::microscope_infinity`)",
    },
    CatalogueEntry {
        id: "mirror.fold-90",
        name: "Fold mirror, 90° turn",
        kind: EntryKind::Mirror,
        description: "A flat mirror row turning the axis by 90°, semi-diameter 12.5 mm; \
                      the turn angle is the `fold_mirror` parameter.",
        provenance: "original generator (`lenses::fold_mirror`)",
    },
    CatalogueEntry {
        id: "mirror.concave-spherical-f100",
        name: "Concave spherical mirror, f = 100 mm",
        kind: EntryKind::Mirror,
        description: "Spherical mirror row of 200 mm radius, semi-diameter 12.5 mm.",
        provenance: "original generator (`lenses::MirrorSpec`)",
    },
    CatalogueEntry {
        id: "mirror.off-axis-parabola-f200",
        name: "Off-axis paraboloid mirror, f = 200 mm",
        kind: EntryKind::Mirror,
        description: "Paraboloid mirror row (K = −1, parent f = 200 mm) used 50 mm off axis, semi-diameter 25 mm.",
        provenance: "original generator (`lenses::off_axis_parabola`)",
    },
    CatalogueEntry {
        id: "prism.equilateral.bk7-25",
        name: "Equilateral prism, N-BK7, 25 mm side",
        kind: EntryKind::Prism,
        description: "The dispersive 60° prism section, extruded 20 mm.",
        provenance: "original (`taffeta_waveguide::PrismSection::equilateral`)",
    },
    CatalogueEntry {
        id: "prism.right-angle.bk7-25",
        name: "Right-angle prism, N-BK7, 25 mm leg",
        kind: EntryKind::Prism,
        description: "The 45–45–90 section: a 90° fold by total internal reflection at the hypotenuse.",
        provenance: "original (`taffeta_waveguide::PrismSection::right_angle`)",
    },
    CatalogueEntry {
        id: "prism.dove.bk7-40x12",
        name: "Dove prism, N-BK7, 40 × 12 mm",
        kind: EntryKind::Prism,
        description: "The Dove image-rotating section, extruded 20 mm.",
        provenance: "original (`taffeta_waveguide::PrismSection::dove`)",
    },
    CatalogueEntry {
        id: "prism.pentaprism.bk7-25",
        name: "Pentaprism, N-BK7, 25 mm face",
        kind: EntryKind::Prism,
        description: "Constant 90° deviation pentaprism with mirrored reflectors, extruded 20 mm.",
        provenance: "original (`taffeta_waveguide::PrismBuilder::pentaprism`)",
    },
    CatalogueEntry {
        id: "prism.roof-pentaprism.bk7-25",
        name: "Roof pentaprism, N-BK7, 25 mm face",
        kind: EntryKind::Prism,
        description: "The erecting roof form of the pentaprism (TIR roof, uncoated), extruded 20 mm.",
        provenance: "original (`taffeta_waveguide::roof_pentaprism`)",
    },
    CatalogueEntry {
        id: "prism.porro-pair.bk7-25x5",
        name: "Porro pair, N-BK7, 25 mm legs, 5 mm gap",
        kind: EntryKind::Prism,
        description: "Two right-angle prisms offset so the beam turns twice and leaves parallel to its \
                      entrance direction, laterally displaced — the binocular image erector. Extruded 25 mm.",
        provenance: "original assembly (`catalogue::porro_pair`)",
    },
    CatalogueEntry {
        id: "prism.wedge-pair.bk7-25",
        name: "Wedge pair, N-BK7, 25 × 2.5 mm wedges",
        kind: EntryKind::Prism,
        description: "Two identical thin wedges in series, deviations adding (oppose the second with \
                      `wedge_pair(.., opposed = true)` to cancel). Extruded 20 mm.",
        provenance: "original assembly (`catalogue::wedge_pair`)",
    },
    CatalogueEntry {
        id: "prism.amici-compound.bk7-sf11-25",
        name: "Amici compound prism, N-BK7/S-F11, 25 mm base",
        kind: EntryKind::Prism,
        description: "Direct-vision compound prism: equilateral crown cemented to a flint prism whose exit \
                      face angle is solved for zero deviation of the horizontal mean ray at the d line. Extruded 20 mm.",
        provenance: "original assembly (`catalogue::amici_compound_prism`)",
    },
    CatalogueEntry {
        id: "prism.amici-roof.bk7-25",
        name: "Amici roof prism, N-BK7, 25 mm leg",
        kind: EntryKind::Prism,
        description: "Right-angle roof (Amici) prism: turns and erects by one TIR roof, extruded 20 mm.",
        provenance: "original (`taffeta_waveguide::amici_roof`)",
    },
    CatalogueEntry {
        id: "prism.schmidt-pechan.n-bk7-30",
        name: "Schmidt-Pechan roof prism, N-BK7, 30 mm width",
        kind: EntryKind::Prism,
        description: "Straight-through roof erector: a Pechan prism bends the beam 45° by two total \
                      internal reflections, a roof prism bends it back parallel — erect in both axes. \
                      Extruded 24 mm. The binoculars' and spotting scope's erector.",
        provenance: "original assembly (`roof_systems::schmidt_pechan`); N-BK7 chosen deliberately as the modern prism glass",
    },
    CatalogueEntry {
        id: "prism.abbe-koenig.n-bk7-30",
        name: "Abbe-König roof prism, N-BK7, 30 mm face",
        kind: EntryKind::Prism,
        description: "Straight-through roof erector: a pentaprism bends the beam 90° by two reflections, \
                      a roof prism bends it back parallel — erect in both axes, longer glass path than \
                      Schmidt-Pechan. Extruded 24 mm.",
        provenance: "original assembly (`roof_systems::abbe_koenig`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "prism.pechan.n-bk7-30",
        name: "Pechan prism, N-BK7, 30 mm width",
        kind: EntryKind::Prism,
        description: "Two total-internal-reflection faces bend the beam 45° (image inverted in the \
                      bend plane); usable entrance width about 13 % of the prism width. Extruded 30 mm.",
        provenance: "original generator (`roof_systems::pechan_prism`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "prism.bauernfeind.n-bk7-25",
        name: "Bauernfeind prism, N-BK7, 25 mm width",
        kind: EntryKind::Prism,
        description: "Constant-deviation 45° prism: two mirrored reflecting faces bend the beam 45° \
                      whatever the incidence in the bend plane (the pentaprism principle at half the \
                      deviation) — the Pechan section with silvered reflectors instead of TIR. Extruded 25 mm.",
        provenance: "original generator (`prism_optics::bauernfeind_prism`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "prism.rhomboid.n-bk7-30x14",
        name: "Rhomboid prism, N-BK7, 30 × 14 mm",
        kind: EntryKind::Prism,
        description: "Beam enters an end face perpendicularly, reflects off both long faces at the \
                      magic angle (54.7° incidence) and leaves parallel, laterally displaced. Extruded 20 mm.",
        provenance: "original generator (`prism_optics::rhomboid_prism`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "prism.corner-cube.n-bk7-25",
        name: "Corner-cube retroreflector, N-BK7, 25 mm",
        kind: EntryKind::Prism,
        description: "Three mutually perpendicular polished faces in a glass tetrahedron: a ray hitting \
                      all three returns antiparallel to its entrance direction within the acceptance cone.",
        provenance: "original generator (`prism_optics::corner_cube`, half-space solid); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "optics.beamsplitter-cube.n-bk7-25",
        name: "Beamsplitter cube, N-BK7, 25 mm, 50:50",
        kind: EntryKind::Prism,
        description: "Two cemented right-angle prisms sharing one coated hypotenuse: a navette-solved \
                      detuned quarter-wave ladder targets 50 % reflectance at 587.5618 nm, 45° incidence \
                      in the glass. Cemented — one coated interface surface.",
        provenance: "original generator (`prism_optics::beamsplitter_cube`); stack solved with taffeta-coatings (navette)",
    },
    CatalogueEntry {
        id: "optics.pbs-cube.n-sf11-25",
        name: "Polarizing beamsplitter cube, N-SF11, 25 mm, MacNeille stack",
        kind: EntryKind::Prism,
        description: "Two cemented right-angle prisms (N-SF11) sharing one coated hypotenuse: a MacNeille \
                      quarter-wave stack (TiO2/SiO2)^8 solved at 587.5618 nm and 45° in the glass \
                      (67.7 nm TiO2 / 200.1 nm SiO2 per pair). The TiO2 index (2.51, a dense-film \
                      modelling constant solved from the MacNeille condition) puts every H/L interface \
                      at the p Brewster angle inside the N-SF11 cement (n = 1.785): s is reflected in \
                      the stop band, p passes. Cemented — one coated interface surface.",
        provenance: "original generator (`prism_optics::polarizing_beamsplitter_cube`); MacNeille stack solved with taffeta-coatings (navette); N-SF11 chosen deliberately for the Brewster condition",
    },
    CatalogueEntry {
        id: "illumination.homogenizer-rod.square-10x80",
        name: "Homogenizing rod, square 10×10×80 mm, N-BK7",
        kind: EntryKind::Prism,
        description: "Square light pipe: polished walls guide by total internal reflection, mixing a \
                      point source into a uniform exit distribution with length, at preserved étendue.",
        provenance: "original generator (`illumination::homogenizing_rod`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "illumination.homogenizer-rod.rectangular-16x8x80",
        name: "Homogenizing rod, rectangular 16×8×80 mm, N-BK7",
        kind: EntryKind::Prism,
        description: "Rectangular light pipe (16×8 mm section, 80 mm long): the rectangular-section \
                      form of the square homogenizing rod.",
        provenance: "original generator (`illumination::homogenizing_rod`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "illumination.homogenizer-rod.hexagonal-12x80",
        name: "Homogenizing rod, hexagonal 12 mm flats ×80 mm, N-BK7",
        kind: EntryKind::Prism,
        description: "Hexagonal light pipe (12 mm across flats, 80 mm long): the hexagonal-section \
                      form of the homogenizing rod, for round-ish beams.",
        provenance: "original generator (`illumination::homogenizing_rod`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "illumination.tapered-pipe.square-10to20x100",
        name: "Tapered light pipe, square 10→20 mm ×100 mm, N-BK7",
        kind: EntryKind::Prism,
        description: "Expanding square frustum pipe: trades beam angle for area at constant étendue \
                      (A_in·sin²θ_in ≈ A_out·sin²θ_out) under total internal reflection at the walls.",
        provenance: "original generator (`illumination::tapered_light_pipe`, half-space solid); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "illumination.mirror-tunnel.square-20x60",
        name: "Hollow mirror tunnel, square 20×60 mm, air core",
        kind: EntryKind::Prism,
        description: "Air-core square guide with ideal mirror walls: rays bounce losslessly, leave \
                      with direction preserved and displacement from the bounces. No glass path.",
        provenance: "original generator (`illumination::hollow_mirror_tunnel`, half-space solid)",
    },
    CatalogueEntry {
        id: "illumination.fly-eye-3x3",
        name: "Fly's-eye homogenizer, 3×3 lenslets + condenser, N-BK7",
        kind: EntryKind::LensSystem,
        description: "3×3 spherical plano-convex lenslet array (6 mm pitch) imaging onto its focal \
                      plane, followed by a plano-convex condenser superposing the sub-beams.",
        provenance: "original generator (`illumination::fly_eye_homogenizer`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "illumination.condenser.abbe-15x5",
        name: "Abbe condenser, f = 15 mm, N-BK7/N-SF11",
        kind: EntryKind::LensSystem,
        description: "Cemented achromat doublet condenser (15 mm focal length, 5 mm semi-diameter) — \
                      the condenser plugged into the catalogue microscopes.",
        provenance: "original generator (`illumination::abbe_condenser`); N-BK7/N-SF11 chosen deliberately",
    },
    CatalogueEntry {
        id: "illumination.condenser.aspheric-15x5",
        name: "Aspheric condenser, f = 15 mm, N-BK7",
        kind: EntryKind::LensSystem,
        description: "Single-element condenser with a paraboloid front surface (K = −1), the \
                      moulded-asphere form of the Abbe condenser.",
        provenance: "original generator (`illumination::aspheric_condenser`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "illumination.koehler",
        name: "Köhler illuminator, collector + field lens + Abbe condenser",
        kind: EntryKind::LensSystem,
        description: "First-order Köhler train: achromat collector (f = 50 mm), plano-convex field \
                      lens (f = 25 mm) at the field stop, and an Abbe condenser (f = 15 mm) imaging \
                      the field lens onto the sample plane.",
        provenance: "original assembly of catalogue generators (`illumination::koehler_illuminator`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "lens.ball.n-bk7-10",
        name: "Ball lens, Ø10 ball, N-BK7",
        kind: EntryKind::Lens,
        description: "Sphere of glass used for fibre coupling and endoscopy: both surfaces share the \
                      sphere's centre, EFL = nD/(4(n-1)) (about 7.34 mm), image plane at the paraxial back focus.",
        provenance: "original generator (`auxiliary::ball_lens`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "lens.half-ball.n-bk7-10",
        name: "Half-ball lens, Ø10 hemisphere, N-BK7",
        kind: EntryKind::Lens,
        description: "Plano-convex hemispherical lens, convex face to the incoming light, for fibre \
                      tips and detector coupling: EFL = R/(n-1) (about 9.69 mm).",
        provenance: "original generator (`auxiliary::half_ball_lens`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "expander.galilean-2x",
        name: "Galilean beam expander, 2×, 4 mm input beam",
        kind: EntryKind::LensSystem,
        description: "Negative N-BK7 singlet (f = -10 mm) followed by a positive N-BK7/N-SF11 achromat \
                      (f = 20 mm), the gap solved paraxially for zero power: collimated in, collimated out at twice the height.",
        provenance: "original generator (`auxiliary::galilean_expander`); N-BK7/N-SF11 chosen deliberately",
    },
    CatalogueEntry {
        id: "expander.galilean-5x",
        name: "Galilean beam expander, 5×, 4 mm input beam",
        kind: EntryKind::LensSystem,
        description: "Negative N-BK7 singlet (f = -10 mm) followed by a positive N-BK7/N-SF11 achromat \
                      (f = 50 mm), the gap solved paraxially for zero power: collimated in, collimated out at five times the height.",
        provenance: "original generator (`auxiliary::galilean_expander`); N-BK7/N-SF11 chosen deliberately",
    },
    CatalogueEntry {
        id: "expander.galilean-10x",
        name: "Galilean beam expander, 10×, 4 mm input beam",
        kind: EntryKind::LensSystem,
        description: "Negative N-BK7 singlet (f = -10 mm) followed by a positive N-BK7/N-SF11 achromat \
                      (f = 100 mm), the gap solved paraxially for zero power: collimated in, collimated out at ten times the height.",
        provenance: "original generator (`auxiliary::galilean_expander`); N-BK7/N-SF11 chosen deliberately",
    },
    CatalogueEntry {
        id: "lens.cylinder.plano-convex.x-f50.n-bk7",
        name: "Plano-convex cylinder lens, f_x = 50 mm, N-BK7",
        kind: EntryKind::Lens,
        description: "Cylinder singlet with power in x only (front radius 25.8 mm, flat back): a \
                      collimated beam focuses to a line parallel to y at the x focal plane.",
        provenance: "original generator (`anamorphic::plano_convex_cylinder`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "lens.cylinder.plano-concave.x-f50.n-bk7",
        name: "Plano-concave cylinder lens, f_x = −50 mm, N-BK7",
        kind: EntryKind::Lens,
        description: "Diverging cylinder singlet with power in x only (front radius −25.8 mm, flat \
                      back): the cylindrical beam expander of laser-line optics.",
        provenance: "original generator (`anamorphic::plano_concave_cylinder`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "lens.acylinder.aspheric.x.n-bk7",
        name: "Acylindrical lens, paraboloid x meridian, N-BK7",
        kind: EntryKind::Lens,
        description: "Aspheric cylinder singlet: a paraboloid (K = −1) meridian along x (R = 30 mm), \
                      flat in y — the moulded acylindrical form for line generation and diode collimation.",
        provenance: "original generator (`anamorphic::acylindrical_lens`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "optics.crossed-cylinders.n-bk7",
        name: "Crossed cylinder pair, f_x = 50 / f_y = 80 mm, N-BK7",
        kind: EntryKind::LensSystem,
        description: "Two plano-convex cylinders crossed at 90°: the classic astigmatism generator. \
                      x focuses at 50 mm, y at 80 mm — the interval between the line foci is the \
                      astigmatic difference, as in a toric ophthalmic prescription.",
        provenance: "original generator (`anamorphic::crossed_cylinders`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "lens.toric.n-bk7",
        name: "Toric lens, rotation R 50 / base R 100 mm, N-BK7",
        kind: EntryKind::Lens,
        description: "Toroidal front surface (50 mm rotation radius, 100 mm base radius) over a flat \
                      back: sagittal and tangential foci apart by design, the toric lens of \
                      ophthalmic optics.",
        provenance: "original generator (`anamorphic::toric_lens`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "anamorphic.attachment-1.33x",
        name: "Anamorphic attachment, 1.33× squeeze, N-BK7",
        kind: EntryKind::LensSystem,
        description: "Afocal cylindrical Galilean pair (plano-concave f_x = −50 mm, plano-convex \
                      f_x = 66.5 mm, gap solved for zero x power): squeezes the horizontal beam \
                      by 1/1.33 ahead of a taking lens, vertical meridian untouched.",
        provenance: "original generator (`anamorphic::anamorphic_attachment`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "anamorphic.attachment-1.5x",
        name: "Anamorphic attachment, 1.5× squeeze, N-BK7",
        kind: EntryKind::LensSystem,
        description: "Afocal cylindrical Galilean pair (plano-concave f_x = −50 mm, plano-convex \
                      f_x = 75 mm, gap solved for zero x power): squeezes the horizontal beam \
                      by 1/1.5 ahead of a taking lens, vertical meridian untouched.",
        provenance: "original generator (`anamorphic::anamorphic_attachment`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "anamorphic.attachment-2x",
        name: "Anamorphic attachment, 2× squeeze, N-BK7",
        kind: EntryKind::LensSystem,
        description: "Afocal cylindrical Galilean pair (plano-concave f_x = −50 mm, plano-convex \
                      f_x = 100 mm, gap solved for zero x power): squeezes the horizontal beam \
                      by 1/2 ahead of a taking lens, vertical meridian untouched.",
        provenance: "original generator (`anamorphic::anamorphic_attachment`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "optics.powell.n-bk7",
        name: "Powell line-generator lens, 25° roof, N-BK7",
        kind: EntryKind::Lens,
        description: "Flat entrance and an acylindrical roof exit face (cylindrical x meridian \
                      R = −25 mm, roof face normal 25° from the axis along y): from a diverging \
                      diode beam the roof splits the fan into two overlapping sub-fans, flattening \
                      the line intensity a plain cylinder leaves peaked.",
        provenance: "original generator (`anamorphic::powell_lens` over `taffeta_core::geometry::AcylindricalRoof`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "illumination.fly-eye-crossed-3x3",
        name: "Crossed-cylinder fly's-eye homogenizer, 3×3, N-BK7",
        kind: EntryKind::LensSystem,
        description: "Crossed cylindrical strip arrays (power in x crossed by power in y; combined \
                      lenslet focal length 18 mm at 6 mm pitch) with a plano-convex condenser — \
                      the moulded form of the Phase 6 spherical fly's-eye.",
        provenance: "original generator (`illumination::fly_eye_crossed_cylinders`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "optics.beam-circularizer-3x",
        name: "Beam circularizer, cylindrical telescope 3×, N-BK7",
        kind: EntryKind::LensSystem,
        description: "Afocal cylindrical Galilean telescope (plano-concave f_x = −20 mm, plano-convex \
                      f_x = 60 mm, gap solved for zero x power): expands the narrow meridian of a \
                      laser-diode beam 3× so the far field is round, other meridian untouched.",
        provenance: "original generator (`anamorphic::cylindrical_telescope`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "catadioptric.schmidt-camera.f400",
        name: "Schmidt camera, f = 400 mm at f/2, N-BK7 corrector",
        kind: EntryKind::LensSystem,
        description: "Spherical primary mirror (R = 800 mm) with a zero-power aspheric corrector \
                      plate at its centre of curvature: the corrector's fourth-order coefficient \
                      is solved on traced marginal aberration so the mirror's spherical \
                      aberration is corrected at the aperture. Wide-field camera objective.",
        provenance: "original generator (`catadioptric::schmidt_camera`); N-BK7 corrector chosen deliberately",
    },
    CatalogueEntry {
        id: "catadioptric.schmidt-cassegrain.f2000",
        name: "Schmidt-Cassegrain, f = 2000 mm at f/10, Ø200 mm",
        kind: EntryKind::LensSystem,
        description: "Spherical primary (f = 400 mm) and spherical convex secondary (magnification \
                      5×, 300 mm separation) with an aspheric corrector plate just behind the \
                      secondary; the corrector coefficient is solved on traced axial aberration.",
        provenance: "original generator (`catadioptric::schmidt_cassegrain`); N-BK7 corrector chosen deliberately",
    },
    CatalogueEntry {
        id: "catadioptric.maksutov-cassegrain.f1500",
        name: "Maksutov-Cassegrain, f = 1500 mm at f/10, Ø150 mm",
        kind: EntryKind::LensSystem,
        description: "Deep meniscus corrector (front R = 300 mm) with a spherical primary \
                      (f = 300 mm) and spherical secondary (5×): the meniscus back radius is \
                      solved on traced axial aberration and the secondary on system focal length.",
        provenance: "original generator (`catadioptric::maksutov_cassegrain`); N-BK7 meniscus chosen deliberately",
    },
    CatalogueEntry {
        id: "catadioptric.ritchey-chretien.f1600",
        name: "Ritchey-Chrétien, f = 1600 mm at f/8, Ø200 mm",
        kind: EntryKind::LensSystem,
        description: "Hyperbolic primary (f = 800 mm) and hyperbolic convex secondary (2×, 600 mm \
                      separation); both conic constants are solved by traced Newton iteration so \
                      axial spherical aberration and third-order coma vanish (aplanatic).",
        provenance: "original generator (`catadioptric::ritchey_chretien`); mirrors only, no glass to choose",
    },
    CatalogueEntry {
        id: "catadioptric.mangin-mirror.n-bk7",
        name: "Mangin mirror, R1 180 / R2 700 mm, N-BK7",
        kind: EntryKind::LensSystem,
        description: "Meniscus singlet silvered on its back surface, written as a double pass \
                      (refract in, reflect, refract out) with a negative return gap: power is \
                      the meniscus traversed twice plus the mirror power in glass. The Format 1 \
                      exporter refuses this spelling by name (negative thickness).",
        provenance: "original generator (`catadioptric::mangin_mirror`); N-BK7 chosen deliberately",
    },
    CatalogueEntry {
        id: "spectrometer.czerny-turner.f200-600lmm",
        name: "Czerny–Turner spectrometer, 600 lines/mm, f = 200 mm mirrors",
        kind: EntryKind::LensSystem,
        description: "Slit at the focus of an off-axis (8°) concave collimator, plane reflection \
                      grating at the symmetric angle (α = 9.5° at 550 nm), concave camera mirror \
                      centred on the design chief ray and a focal-plane detector: traced linear \
                      dispersion ≈ 0.122 mm/nm at 550 nm, groove-limit resolving power ≈ 2.7×10⁴ \
                      for the 44 mm illuminated grating width. Written unfolded with breaks, so \
                      the Format 1 exporter refuses it by name.",
        provenance: "original generator (`spectro::czerny_turner`); ideal grating (all power in order +1), no glass to choose",
    },
    CatalogueEntry {
        id: "spectrometer.littrow.f200-900lmm",
        name: "Littrow spectrometer, 900 lines/mm, f = 200 mm mirror",
        kind: EntryKind::LensSystem,
        description: "Autocollimation layout: one concave mirror serves as collimator and camera \
                      around a plane grating at the Littrow angle (α = 14.3° at 550 nm, symmetric \
                      incidence/diffraction), so 550 nm returns on itself to the centre of the focal \
                      plane while other wavelengths walk across it at ≈ 0.186 mm/nm; groove-limit \
                      resolving power ≈ 4.1×10⁴ for the 45 mm illuminated width. Unfolded spelling \
                      with breaks; the Format 1 exporter refuses it by name.",
        provenance: "original generator (`spectro::littrow`); ideal grating (all power in order +1), no glass to choose",
    },
    CatalogueEntry {
        id: "spectrometer.prism.f95-n-bk7",
        name: "Prism spectrometer, 60° N-BK7 at minimum deviation, f ≈ 95 mm",
        kind: EntryKind::LensSystem,
        description: "Slit, symmetric N-BK7 singlet collimator (R = 100 mm), a 60° prism at minimum \
                      deviation for 550 nm (exit face solved on traced deviation), and a matching \
                      singlet camera centred on the deviated chief ray: traced dispersion \
                      ≈ 0.0076 mm/nm at 550 nm, i.e. slit-limited R ≈ 85 for a 50 µm slit against a \
                      material limit R ≈ 1.7×10³ for the illuminated prism base.",
        provenance: "original generator (`spectro::prism_spectrometer`); N-BK7 chosen deliberately",
    },
];

/// Every catalogue entry, in listed order.
#[must_use]
pub const fn entries() -> &'static [CatalogueEntry] {
    ENTRIES
}

/// The entry with this id, if the catalogue holds it.
#[must_use]
pub fn get(id: &str) -> Option<&'static CatalogueEntry> {
    ENTRIES.iter().find(|entry| entry.id == id)
}

/// What [`build`] produced: the engine object the entry's kind builds.
#[derive(Debug)]
pub enum Built {
    /// A sequential lens or lens system.
    Sequential(SequentialSystem),
    /// A single builder row (the fold mirror) to place in a sequential system.
    Row(Row),
    /// A prism solid and its scene.
    Prism(Prism),
    /// A roof prism solid and its scene.
    RoofPrism(RoofPrism),
    /// A multi‑prism assembly in one scene (Porro pair, wedge pair, Amici compound).
    PrismAssembly(PrismAssembly),
    /// A telescope: objective and eyepiece systems with their magnification.
    Telescope(Telescope),
    /// A combined erecting instrument: objective, prism erector and eyepiece
    /// (binocular, spotting scope, terrestrial telescope).
    Instrument(Instrument),
    /// A compound microscope: objective, optional tube lens and eyepiece.
    Microscope(Microscope),
    /// A scene-based unit with no prism/sequential wrapper of its own (corner
    /// cube, tapered pipe, mirror tunnel, fly's-eye homogenizer).
    Scene(Scene),
}

impl Built {
    /// How many surfaces the built object holds: rows of a sequential system,
    /// faces plus ends of a prism scene.
    #[must_use]
    pub fn surface_count(&self) -> usize {
        match self {
            Self::Sequential(system) => system.len(),
            Self::Row(_) => 1,
            Self::Prism(prism) => prism.scene.len(),
            Self::RoofPrism(roof) => roof.scene().len(),
            Self::PrismAssembly(assembly) => assembly.scene.len(),
            Self::Telescope(telescope) => telescope.objective.len() + telescope.eyepiece.len(),
            Self::Instrument(instrument) => {
                instrument.objective.len() + instrument.eyepiece.len() + instrument.erector.surface_count()
            }
            Self::Microscope(microscope) => {
                microscope.objective.len()
                    + microscope.eyepiece.len()
                    + microscope.tube_lens.as_ref().map_or(0, SequentialSystem::len)
                    + microscope.condenser.as_ref().map_or(0, SequentialSystem::len)
            }
            Self::Scene(scene) => scene.len(),
        }
    }
}

/// Builds the default instance of the catalogue entry `id`.
///
/// # Errors
/// [`Error::InvalidParameter`] for an unknown id; otherwise the builder's own
/// errors (an unknown glass, a generator that cannot reach its focal length).
pub fn build(id: &str, catalogue: &MaterialLibrary) -> Result<Built> {
    match id {
        "lens.singlet.bk7-100" => Ok(Built::Sequential(singlet(catalogue, 100.0, "N-BK7")?)),
        "lens.achromat.bk7-sf11-100" => Ok(Built::Sequential(achromat(catalogue, 100.0, "N-BK7", "N-SF11")?)),
        "lens.doublet.air-spaced.bk7-sf11-100" => {
            let spec = AirSpacedDoubletSpec::new(100.0, "N-BK7", "N-SF11")?;
            Ok(Built::Sequential(
                AirSpacedDoublet::design(&spec, catalogue)?.build(catalogue)?,
            ))
        }
        "lens.apochromat.fpl53-f2-sf11-100" => {
            let spec = ApochromatSpec::new(100.0, ["S-FPL53", "F2", "N-SF11"])?
                .thicknesses([6.0, 4.0, 5.0])
                .semi_diameter_mm(12.5);
            Ok(Built::Sequential(
                Apochromat::design(&spec, catalogue)?.build(catalogue)?,
            ))
        }
        "lens.apochromat.cemented.fpl53-f2-sf11-100" => {
            let spec = ApochromatSpec::new(100.0, ["S-FPL53", "F2", "N-SF11"])?
                .coupling(ApochromatCoupling::Cemented)
                .thicknesses([6.0, 4.0, 7.0])
                .semi_diameter_mm(10.0);
            Ok(Built::Sequential(
                Apochromat::design(&spec, catalogue)?.build(catalogue)?,
            ))
        }
        "lens.apochromat.oil-coupled.fpl53-f2-sf11-100" => {
            let spec = ApochromatSpec::new(100.0, ["S-FPL53", "F2", "N-SF11"])?
                .coupling(ApochromatCoupling::OilCoupled)
                .gap_mm(0.1)
                .thicknesses([6.0, 4.0, 5.0])
                .semi_diameter_mm(12.5);
            Ok(Built::Sequential(
                Apochromat::design(&spec, catalogue)?.build(catalogue)?,
            ))
        }
        "lens.aspheric-singlet.bk7-100" => {
            let spec = AsphericSingletSpec::new(100.0, "N-BK7")?
                .conic_constant(-0.5)
                .even_coefficients([0.0, -2.0e-6])
                .semi_diameter_mm(12.5);
            Ok(Built::Sequential(
                AsphericSinglet::design(&spec, catalogue)?.build(catalogue)?,
            ))
        }
        "lens.plano-convex.bk7-100" => Ok(Built::Sequential(taffeta_seq::presets::plano_convex(
            catalogue, 51.68, 12.5, 4.0, "N-BK7", 95.0,
        )?)),
        "system.cooke-triplet-50mm" => Ok(Built::Sequential(taffeta_seq::presets::cooke_triplet_50mm(catalogue)?)),
        "system.double-gauss-100mm" => Ok(Built::Sequential(taffeta_seq::presets::double_gauss_100mm(catalogue)?)),
        "system.cooke-triplet-75mm" => Ok(Built::Sequential(cooke_triplet_scaled(catalogue, 75.0)?)),
        "system.double-gauss-50mm" => Ok(Built::Sequential(double_gauss_scaled(catalogue, 50.0)?)),
        "system.tessar-50mm" => Ok(Built::Sequential(tessar_scaled(catalogue, 50.0)?)),
        "system.sonnar-50mm" => Ok(Built::Sequential(sonnar_scaled(catalogue, 50.0)?)),
        "system.heliar-100mm" => Ok(Built::Sequential(heliar_scaled(catalogue, 100.0)?)),
        "system.telephoto-300mm" => Ok(Built::Sequential(telephoto_system(catalogue, 300.0)?)),
        "system.retrofocus-35mm" => Ok(Built::Sequential(retrofocus_system(catalogue, 35.0)?)),
        "system.petzval-100mm" => Ok(Built::Sequential(petzval_system(catalogue, 100.0)?)),
        "telescope.keplerian-1000-plossl25" => Ok(Built::Telescope(keplerian_telescope(catalogue, 1000.0, 25.0)?)),
        "telescope.galilean-500-neg25" => Ok(Built::Telescope(galilean_telescope(catalogue, 500.0, 25.0)?)),
        "telescope.newtonian-1000-plossl25" => Ok(Built::Telescope(newtonian_telescope(catalogue, 1000.0, 25.0)?)),
        "telescope.cassegrain-2000-plossl25" => {
            Ok(Built::Telescope(cassegrain_telescope(catalogue, 500.0, 4.0, 25.0)?))
        }
        "binocular.porro-8x42" => Ok(Built::Instrument(binocular_porro(catalogue, 200.0, 42.0, 25.0)?)),
        "binocular.roof-8x42" => Ok(Built::Instrument(binocular_roof(catalogue, 200.0, 42.0, 25.0)?)),
        "scope.spotting-60-schmidt-pechan" => Ok(Built::Instrument(spotting_scope(catalogue, 400.0, 60.0, 25.0)?)),
        "telescope.terrestrial-1000-porro" => Ok(Built::Instrument(terrestrial_telescope(catalogue, 1000.0, 25.0)?)),
        "microscope.finite-160" => Ok(Built::Microscope(microscope_finite(catalogue, 16.0, 25.0)?)),
        "microscope.infinity-200" => Ok(Built::Microscope(microscope_infinity(catalogue, 16.0, 200.0, 25.0)?)),
        "eyepiece.ramsden-25" => Ok(Built::Sequential(ramsden_eyepiece(catalogue, 25.0)?)),
        "eyepiece.kellner-25" => Ok(Built::Sequential(kellner_eyepiece(catalogue, 25.0)?)),
        "eyepiece.plossl-25" => Ok(Built::Sequential(plossl_eyepiece(catalogue, 25.0)?)),
        "mirror.fold-90" => Ok(Built::Row(fold_mirror(90.0, Some(12.5))?)),
        "mirror.concave-spherical-f100" => {
            let spec = MirrorSpec::new(100.0)?.semi_diameter_mm(12.5);
            Ok(Built::Row(mirror_row(&spec)?))
        }
        "mirror.off-axis-parabola-f200" => Ok(Built::Row(off_axis_parabola(200.0, 50.0, 25.0)?)),
        "prism.equilateral.bk7-25" => prism(catalogue, PrismSection::equilateral(25.0)?, "equilateral"),
        "prism.right-angle.bk7-25" => prism(catalogue, PrismSection::right_angle(25.0)?, "right_angle"),
        "prism.dove.bk7-40x12" => prism(catalogue, PrismSection::dove(40.0, 12.0)?, "dove"),
        "prism.pentaprism.bk7-25" => Ok(Built::Prism(
            PrismBuilder::pentaprism(glass(catalogue, "N-BK7")?, Arc::new(Vacuum), 25.0)?.build()?,
        )),
        "prism.roof-pentaprism.bk7-25" => Ok(Built::RoofPrism(roof_pentaprism(25.0)?)),
        "prism.porro-pair.bk7-25x5" => Ok(Built::PrismAssembly(porro_pair(catalogue, 25.0, 5.0)?)),
        "prism.wedge-pair.bk7-25" => Ok(Built::PrismAssembly(wedge_pair(catalogue, 25.0, 2.5, 5.0, false)?)),
        "prism.amici-compound.bk7-sf11-25" => Ok(Built::PrismAssembly(amici_compound_prism(catalogue, 25.0)?)),
        "prism.amici-roof.bk7-25" => Ok(Built::RoofPrism(amici_roof(25.0, 20.0)?)),
        "prism.schmidt-pechan.n-bk7-30" => Ok(Built::PrismAssembly(schmidt_pechan(catalogue, 30.0)?.0)),
        "prism.abbe-koenig.n-bk7-30" => Ok(Built::PrismAssembly(
            crate::roof_systems::abbe_koenig(catalogue, 30.0)?.0,
        )),
        "prism.pechan.n-bk7-30" => Ok(Built::Prism(crate::roof_systems::pechan_prism(catalogue, 30.0)?)),
        "prism.bauernfeind.n-bk7-25" => Ok(Built::Prism(crate::prism_optics::bauernfeind_prism(catalogue, 25.0)?)),
        "prism.rhomboid.n-bk7-30x14" => Ok(Built::Prism(crate::prism_optics::rhomboid_prism(
            catalogue, 30.0, 14.0, 20.0,
        )?)),
        "prism.corner-cube.n-bk7-25" => Ok(Built::Scene(crate::prism_optics::corner_cube(catalogue, 25.0)?.scene)),
        "optics.beamsplitter-cube.n-bk7-25" => Ok(Built::PrismAssembly(crate::prism_optics::beamsplitter_cube(
            catalogue, 25.0,
        )?)),
        "optics.pbs-cube.n-sf11-25" => Ok(Built::PrismAssembly(crate::prism_optics::polarizing_beamsplitter_cube(
            catalogue, 25.0,
        )?)),
        "illumination.homogenizer-rod.square-10x80" => Ok(Built::Prism(crate::illumination::homogenizing_rod(
            catalogue,
            crate::illumination::RodSection::Square { side_mm: 10.0 },
            80.0,
        )?)),
        "illumination.homogenizer-rod.rectangular-16x8x80" => Ok(Built::Prism(crate::illumination::homogenizing_rod(
            catalogue,
            crate::illumination::RodSection::Rectangular {
                width_mm: 16.0,
                height_mm: 8.0,
            },
            80.0,
        )?)),
        "illumination.homogenizer-rod.hexagonal-12x80" => Ok(Built::Prism(crate::illumination::homogenizing_rod(
            catalogue,
            crate::illumination::RodSection::Hexagonal { across_flats_mm: 12.0 },
            80.0,
        )?)),
        "illumination.tapered-pipe.square-10to20x100" => Ok(Built::Scene(
            crate::illumination::tapered_light_pipe(catalogue, 10.0, 20.0, 100.0)?.scene,
        )),
        "illumination.mirror-tunnel.square-20x60" => Ok(Built::Scene(
            crate::illumination::hollow_mirror_tunnel(20.0, 60.0)?.scene,
        )),
        "illumination.fly-eye-3x3" => Ok(Built::Scene(
            crate::illumination::fly_eye_homogenizer(catalogue, 3, 6.0)?.scene,
        )),
        "illumination.condenser.abbe-15x5" => Ok(Built::Sequential(crate::illumination::abbe_condenser(
            catalogue, 15.0, 5.0,
        )?)),
        "illumination.condenser.aspheric-15x5" => Ok(Built::Sequential(crate::illumination::aspheric_condenser(
            catalogue, 15.0, 5.0,
        )?)),
        "illumination.koehler" => Ok(Built::Sequential(crate::illumination::koehler_illuminator(
            catalogue, 50.0, 25.0, 15.0, 5.0,
        )?)),
        "lens.ball.n-bk7-10" => Ok(Built::Sequential(crate::auxiliary::ball_lens(
            catalogue, 10.0, "N-BK7",
        )?)),
        "lens.half-ball.n-bk7-10" => Ok(Built::Sequential(crate::auxiliary::half_ball_lens(
            catalogue, 10.0, "N-BK7",
        )?)),
        "expander.galilean-2x" => Ok(Built::Sequential(crate::auxiliary::galilean_expander(
            catalogue, 2.0, 2.0,
        )?)),
        "expander.galilean-5x" => Ok(Built::Sequential(crate::auxiliary::galilean_expander(
            catalogue, 5.0, 2.0,
        )?)),
        "expander.galilean-10x" => Ok(Built::Sequential(crate::auxiliary::galilean_expander(
            catalogue, 10.0, 2.0,
        )?)),
        "lens.cylinder.plano-convex.x-f50.n-bk7" => Ok(Built::Sequential(crate::anamorphic::plano_convex_cylinder(
            catalogue, 50.0, 6.0, "N-BK7", 12.0, true,
        )?)),
        "lens.cylinder.plano-concave.x-f50.n-bk7" => Ok(Built::Sequential(crate::anamorphic::plano_concave_cylinder(
            catalogue, 50.0, 6.0, "N-BK7", 12.0, true,
        )?)),
        "lens.acylinder.aspheric.x.n-bk7" => Ok(Built::Sequential(crate::anamorphic::acylindrical_lens(
            catalogue, 30.0, -1.0, 4.0, "N-BK7", 10.0,
        )?)),
        "optics.crossed-cylinders.n-bk7" => Ok(Built::Sequential(crate::anamorphic::crossed_cylinders(
            catalogue, 50.0, 80.0, 10.0, 4.0, "N-BK7", 12.0,
        )?)),
        "lens.toric.n-bk7" => Ok(Built::Sequential(crate::anamorphic::toric_lens(
            catalogue, 50.0, 100.0, 0.0, 6.0, "N-BK7", 12.0,
        )?)),
        "anamorphic.attachment-1.33x" => Ok(Built::Sequential(crate::anamorphic::anamorphic_attachment(
            catalogue, 1.33, 12.0,
        )?)),
        "anamorphic.attachment-1.5x" => Ok(Built::Sequential(crate::anamorphic::anamorphic_attachment(
            catalogue, 1.5, 12.0,
        )?)),
        "anamorphic.attachment-2x" => Ok(Built::Sequential(crate::anamorphic::anamorphic_attachment(
            catalogue, 2.0, 12.0,
        )?)),
        "optics.powell.n-bk7" => Ok(Built::Sequential(crate::anamorphic::powell_lens(
            catalogue, -25.0, 0.0, 25.0, 6.0, "N-BK7", 10.0,
        )?)),
        "illumination.fly-eye-crossed-3x3" => Ok(Built::Scene(
            crate::illumination::fly_eye_crossed_cylinders(catalogue, 3, 6.0)?.scene,
        )),
        "optics.beam-circularizer-3x" => Ok(Built::Sequential(crate::anamorphic::cylindrical_telescope(
            catalogue, 3.0, 1.5,
        )?)),
        "catadioptric.schmidt-camera.f400" => Ok(Built::Sequential(catadioptric::schmidt_camera(
            catalogue, 400.0, 100.0, 6.0, "N-BK7",
        )?)),
        "catadioptric.schmidt-cassegrain.f2000" => Ok(Built::Sequential(catadioptric::schmidt_cassegrain(
            catalogue, 2000.0, 400.0, 5.0, 300.0, 60.0, 6.0, "N-BK7", 100.0,
        )?)),
        "catadioptric.maksutov-cassegrain.f1500" => Ok(Built::Sequential(catadioptric::maksutov_cassegrain(
            catalogue, 1500.0, 300.0, 5.0, 250.0, 300.0, 25.0, "N-BK7", 75.0,
        )?)),
        "catadioptric.ritchey-chretien.f1600" => Ok(Built::Sequential(catadioptric::ritchey_chretien(
            catalogue, 1600.0, 800.0, 2.0, 600.0, 100.0,
        )?)),
        "catadioptric.mangin-mirror.n-bk7" => Ok(Built::Sequential(catadioptric::mangin_mirror(
            catalogue, 180.0, 700.0, 12.0, "N-BK7", 40.0,
        )?)),
        "spectrometer.czerny-turner.f200-600lmm" => Ok(Built::Sequential(spectro::czerny_turner(
            catalogue, 200.0, 200.0, 600.0, 1, 550.0, 22.0,
        )?)),
        "spectrometer.littrow.f200-900lmm" => Ok(Built::Sequential(spectro::littrow(
            catalogue, 200.0, 900.0, 1, 550.0, 22.0,
        )?)),
        "spectrometer.prism.f95-n-bk7" => Ok(Built::Sequential(spectro::prism_spectrometer(
            catalogue, 100.0, 10.0, 40.0, 30.0, 120.0, "N-BK7", 550.0, 15.0,
        )?)),
        other => Err(Error::InvalidParameter(format!(
            "unknown catalogue entry `{other}`; the catalogue holds {} entries",
            ENTRIES.len()
        ))),
    }
}

/// A singlet system solved for `focal_length_mm` in `glass`, with an image plane
/// at the focus: the parametric form behind `lens.singlet.*` entries.
///
/// # Errors
/// The singlet generator's errors (zero focal length, unknown glass, no edge
/// thickness at the default semi‑diameter).
pub fn singlet(catalogue: &MaterialLibrary, focal_length_mm: f64, glass: &str) -> Result<SequentialSystem> {
    let spec = SingletSpec::new(focal_length_mm, glass)?;
    Singlet::design(&spec, catalogue)?.build(catalogue)
}

/// A cemented achromat system solved for `focal_length_mm` from a `crown`/`flint`
/// pair, with an image plane at the focus: the parametric form behind
/// `lens.achromat.*` entries.
///
/// # Errors
/// The achromat generator's errors (equal Abbe numbers, unknown glass, no solution).
pub fn achromat(
    catalogue: &MaterialLibrary,
    focal_length_mm: f64,
    crown: &str,
    flint: &str,
) -> Result<SequentialSystem> {
    let spec = AchromatSpec::new(focal_length_mm, crown, flint)?;
    Achromat::design(&spec, catalogue)?.build(catalogue)
}

/// A Ramsden eyepiece of nominal focal length `nominal_f_mm`: two plano‑convex
/// N‑BK7 singlets with their convex faces inward and a field stop between them.
///
/// Classic proportions: each singlet has focal length `4F/3` and the lenses are
/// separated by `2f/3`, which puts the combined focal plane between the lenses,
/// where the stop sits. These are thin‑lens proportions carried onto real elements,
/// so the measured EFL is near — not on — the nominal; [`summaries`] reports it.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive nominal focal length, or a
/// generator error (unknown glass, edge thickness).
pub fn ramsden_eyepiece(catalogue: &MaterialLibrary, nominal_f_mm: f64) -> Result<SequentialSystem> {
    let nominal = positive_nominal(nominal_f_mm, "Ramsden eyepiece")?;
    let each = 4.0 * nominal / 3.0;
    let separation = 2.0 * each / 3.0;
    let semi = 0.32 * nominal;
    let thickness = 0.09 * each;
    // Field lens flat‑first (bending −1), eye lens flat‑last (bending +1): the two
    // convex faces face each other across the stop.
    let field = singlet_radii(catalogue, each, "N-BK7", -1.0, thickness, semi)?;
    let eye = singlet_radii(catalogue, each, "N-BK7", 1.0, thickness, semi)?;
    eyepiece_system(
        catalogue,
        vec![
            glass_row(field.0, thickness, "N-BK7", semi),
            glass_row(field.1, separation / 2.0, "air", semi),
            Row::new(0.0, separation / 2.0).dummy(),
            glass_row(eye.0, thickness, "N-BK7", semi),
            glass_row(eye.1, 0.0, "air", semi),
        ],
        2,
        semi,
    )
}

/// A Kellner eyepiece of nominal focal length `nominal_f_mm`: a plano‑convex field
/// singlet and a cemented achromat eye lens, field stop between them.
///
/// The Kellner is the Ramsden with the eye singlet replaced by an achromat; the
/// proportions and the nominal‑versus‑measured caveat are the Ramsden's.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive nominal focal length, or a
/// generator error.
pub fn kellner_eyepiece(catalogue: &MaterialLibrary, nominal_f_mm: f64) -> Result<SequentialSystem> {
    let nominal = positive_nominal(nominal_f_mm, "Kellner eyepiece")?;
    let each = 4.0 * nominal / 3.0;
    let separation = 2.0 * each / 3.0;
    let semi = 0.32 * nominal;
    let singlet_thickness = 0.09 * each;
    let doublet_thickness = 0.12 * each;
    let field = singlet_radii(catalogue, each, "N-BK7", -1.0, singlet_thickness, semi)?;
    let eye = achromat_radii(catalogue, each, "N-BK7", "N-SF11", doublet_thickness, semi)?;
    eyepiece_system(
        catalogue,
        vec![
            glass_row(field.0, singlet_thickness, "N-BK7", semi),
            glass_row(field.1, separation / 2.0, "air", semi),
            Row::new(0.0, separation / 2.0).dummy(),
            glass_row(eye[0], doublet_thickness, "N-BK7", semi),
            glass_row(eye[1], doublet_thickness, "N-SF11", semi),
            glass_row(eye[2], 0.0, "air", semi),
        ],
        2,
        semi,
    )
}

/// A Plössl eyepiece of nominal focal length `nominal_f_mm`: two cemented achromats
/// (N‑BK7/N‑SF11) facing each other, field stop between them.
///
/// Each achromat has focal length `2F` and the groups are separated by `F/10`, the
/// usual symmetric Plössl proportions; the measured EFL is near the nominal.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive nominal focal length, or a
/// generator error.
pub fn plossl_eyepiece(catalogue: &MaterialLibrary, nominal_f_mm: f64) -> Result<SequentialSystem> {
    let nominal = positive_nominal(nominal_f_mm, "Plössl eyepiece")?;
    let each = 2.0 * nominal;
    let separation = 0.1 * nominal;
    let semi = 0.4 * nominal;
    let thickness = 0.09 * each;
    let first = achromat_radii(catalogue, each, "N-BK7", "N-SF11", thickness, semi)?;
    let second = achromat_radii(catalogue, each, "N-BK7", "N-SF11", thickness, semi)?;
    eyepiece_system(
        catalogue,
        vec![
            glass_row(first[0], thickness, "N-BK7", semi),
            glass_row(first[1], thickness, "N-SF11", semi),
            glass_row(first[2], separation / 2.0, "air", semi),
            Row::new(0.0, separation / 2.0).dummy(),
            glass_row(second[0], thickness, "N-BK7", semi),
            glass_row(second[1], thickness, "N-SF11", semi),
            glass_row(second[2], 0.0, "air", semi),
        ],
        3,
        semi,
    )
}

/// A nominal eyepiece focal length must be positive and finite.
pub(crate) fn positive_nominal(nominal_f_mm: f64, what: &str) -> Result<f64> {
    if !(nominal_f_mm.is_finite() && nominal_f_mm > 0.0) {
        return Err(Error::InvalidParameter(format!(
            "a {what} needs a positive finite nominal focal length, got {nominal_f_mm} mm"
        )));
    }
    Ok(nominal_f_mm)
}

/// The radii of a solved singlet element (front, back).
fn singlet_radii(
    catalogue: &MaterialLibrary,
    focal_length_mm: f64,
    glass: &str,
    bending: f64,
    thickness_mm: f64,
    semi_diameter_mm: f64,
) -> Result<(f64, f64)> {
    let spec = SingletSpec::new(focal_length_mm, glass)?
        .bending(bending)
        .thickness_mm(thickness_mm)
        .semi_diameter_mm(semi_diameter_mm)
        .without_image_plane();
    let design = Singlet::design(&spec, catalogue)?;
    Ok((design.front_radius_mm, design.back_radius_mm))
}

/// The three radii of a solved cemented achromat element.
fn achromat_radii(
    catalogue: &MaterialLibrary,
    focal_length_mm: f64,
    crown: &str,
    flint: &str,
    element_thickness_mm: f64,
    semi_diameter_mm: f64,
) -> Result<[f64; 3]> {
    let spec = AchromatSpec::new(focal_length_mm, crown, flint)?
        .thicknesses_mm(element_thickness_mm, element_thickness_mm)
        .semi_diameter_mm(semi_diameter_mm)
        .without_image_plane();
    Ok(Achromat::design(&spec, catalogue)?.radii_mm)
}

/// A builder row for one surface: infinite radius becomes a plane, `air` stays the
/// builder's default medium.
fn glass_row(radius_mm: f64, thickness_mm: f64, glass: &str, semi_diameter_mm: f64) -> Row {
    let mut row = Row::new(if radius_mm.is_infinite() { 0.0 } else { radius_mm }, thickness_mm);
    if !glass.eq_ignore_ascii_case("air") {
        row = row.glass(glass.to_string());
    }
    row.semi_diameter(semi_diameter_mm)
}

/// Builds an eyepiece system from its rows, declares the field stop row, and appends
/// the exit plane at the measured back focal distance when it is positive.
fn eyepiece_system(
    catalogue: &MaterialLibrary,
    rows: Vec<Row>,
    stop_index: usize,
    semi_diameter_mm: f64,
) -> Result<SequentialSystem> {
    let mut builder = SystemBuilder::new().with_stop(stop_index);
    for row in rows {
        builder = builder.row(row);
    }
    let system = builder.build(catalogue)?;
    let bfl = system
        .resolve()
        .ok()
        .and_then(|resolved| ParaxialSystem::new(&resolved, 587.5618).ok())
        .and_then(|paraxial| paraxial.bfl());
    match bfl {
        Some(bfl) if bfl > 0.0 => Ok(system.with_image_plane(bfl, Some(semi_diameter_mm))?),
        _ => Ok(system),
    }
}

/// One row of a scaled template prescription, at its reference focal length.
struct TemplateRow {
    radius_mm: f64,
    thickness_mm: f64,
    glass: Option<&'static str>,
    semi_diameter_mm: f64,
}

/// Builds a template prescription scaled by `scale` (radii, thicknesses and
/// semi‑diameters alike, which keeps the f‑number and the paraxial angles).
fn scaled_template(
    catalogue: &MaterialLibrary,
    rows: &[TemplateRow],
    scale: f64,
    stop_index: Option<usize>,
) -> Result<SequentialSystem> {
    let mut builder = SystemBuilder::new();
    if let Some(stop) = stop_index {
        builder = builder.with_stop(stop);
    }
    for row in rows {
        builder = builder.row(glass_row(
            row.radius_mm * scale,
            row.thickness_mm * scale,
            row.glass.unwrap_or("air"),
            row.semi_diameter_mm * scale,
        ));
    }
    Ok(builder.build(catalogue)?)
}

/// The Cooke triplet prescription scaled to `efl_mm`: the published 50 mm design
/// (see `taffeta_seq::presets::cooke_triplet_50mm`) with every length multiplied
/// by `efl_mm / 50`, glasses unchanged. The published design's SK16 crown is
/// modelled with the current N-SK16 preset.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive target, or the builder's errors.
pub fn cooke_triplet_scaled(catalogue: &MaterialLibrary, efl_mm: f64) -> Result<SequentialSystem> {
    let scale = positive_nominal(efl_mm, "scaled Cooke triplet")? / 50.0;
    const ROWS: &[TemplateRow] = &[
        TemplateRow {
            radius_mm: 30.0189,
            thickness_mm: 4.0,
            glass: Some("n-sk16"),
            semi_diameter_mm: 6.0,
        },
        TemplateRow {
            radius_mm: -63.0945,
            thickness_mm: 4.21698,
            glass: None,
            semi_diameter_mm: 6.0,
        },
        TemplateRow {
            radius_mm: -18.2466,
            thickness_mm: 4.0,
            glass: Some("f2"),
            semi_diameter_mm: 6.0,
        },
        TemplateRow {
            radius_mm: 31.338,
            thickness_mm: 2.17393,
            glass: None,
            semi_diameter_mm: 6.0,
        },
        TemplateRow {
            radius_mm: 623.507,
            thickness_mm: 4.0,
            glass: Some("n-sk16"),
            semi_diameter_mm: 6.0,
        },
        TemplateRow {
            radius_mm: -16.4225,
            thickness_mm: 43.5928,
            glass: None,
            semi_diameter_mm: 6.0,
        },
    ];
    scaled_template(catalogue, ROWS, scale, Some(3))
}

/// The Double Gauss prescription scaled to `efl_mm`: the published 100.2 mm design
/// (see `taffeta_seq::presets::double_gauss_100mm`) scaled by `efl_mm / 100.2`.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive target, or the builder's errors.
pub fn double_gauss_scaled(catalogue: &MaterialLibrary, efl_mm: f64) -> Result<SequentialSystem> {
    let scale = positive_nominal(efl_mm, "scaled Double Gauss")? / 100.2;
    const ROWS: &[TemplateRow] = &[
        TemplateRow {
            radius_mm: 75.050,
            thickness_mm: 9.000,
            glass: Some("s-lam3"),
            semi_diameter_mm: 33.0,
        },
        TemplateRow {
            radius_mm: 270.700,
            thickness_mm: 0.100,
            glass: None,
            semi_diameter_mm: 33.0,
        },
        TemplateRow {
            radius_mm: 39.270,
            thickness_mm: 16.510,
            glass: Some("s-bah11"),
            semi_diameter_mm: 27.5,
        },
        TemplateRow {
            radius_mm: 0.0,
            thickness_mm: 0.0,
            glass: None,
            semi_diameter_mm: 27.5,
        },
        TemplateRow {
            radius_mm: 0.0,
            thickness_mm: 2.000,
            glass: Some("n-sf5"),
            semi_diameter_mm: 24.5,
        },
        TemplateRow {
            radius_mm: 25.650,
            thickness_mm: 10.990,
            glass: None,
            semi_diameter_mm: 19.5,
        },
        TemplateRow {
            radius_mm: 0.0,
            thickness_mm: 13.000,
            glass: None,
            semi_diameter_mm: 18.6,
        },
        TemplateRow {
            radius_mm: -31.870,
            thickness_mm: 7.030,
            glass: Some("n-sf5"),
            semi_diameter_mm: 18.5,
        },
        TemplateRow {
            radius_mm: 0.0,
            thickness_mm: 0.0,
            glass: None,
            semi_diameter_mm: 18.5,
        },
        TemplateRow {
            radius_mm: 0.0,
            thickness_mm: 8.980,
            glass: Some("s-lam3"),
            semi_diameter_mm: 21.0,
        },
        TemplateRow {
            radius_mm: -43.510,
            thickness_mm: 0.100,
            glass: None,
            semi_diameter_mm: 21.0,
        },
        TemplateRow {
            radius_mm: 221.140,
            thickness_mm: 7.980,
            glass: Some("s-bah11"),
            semi_diameter_mm: 23.0,
        },
        TemplateRow {
            radius_mm: -88.790,
            thickness_mm: 61.418,
            glass: None,
            semi_diameter_mm: 23.0,
        },
    ];
    scaled_template(catalogue, ROWS, scale, Some(6))
}

/// One glass of a patent prescription, specified by the patent's own index
/// and Abbe number (`n_d`, `V_d`) and modelled under its own descriptive
/// name on the normal line ([`ModelGlass`]). Patent glasses are never
/// aliases for modern catalogue glasses: a historical design keeps the
/// glass data its patent states.
struct PatentGlass(&'static str, f64, f64);

/// One row of a patent prescription, at its reference focal length. The stop
/// is its own plane row, as published; `scaled_patent_template` marks it.
struct PatentRow {
    radius_mm: f64,
    thickness_mm: f64,
    glass: Option<PatentGlass>,
    semi_diameter_mm: f64,
}

/// Builds a patent prescription scaled by `scale` (radii, thicknesses and
/// semi‑diameters alike), modelling each `n_d`/`V_d` glass into a copy of
/// the caller's catalogue under its own name, marking `stop_index`, and
/// appending the image plane at the measured back focal distance.
fn scaled_patent_template(
    catalogue: &MaterialLibrary,
    rows: &[PatentRow],
    scale: f64,
    stop_index: usize,
) -> Result<SequentialSystem> {
    let mut owned = catalogue.clone();
    for row in rows {
        if let Some(PatentGlass(name, nd, vd)) = &row.glass
            && owned.get(name).is_none()
        {
            let model = ModelGlass::new(*nd, *vd)
                .map_err(|e| Error::InvalidParameter(format!("patent glass `{name}`: {e}")))?;
            owned.insert(Arc::new(NavetteMaterial::new(*name, model)));
        }
    }
    let mut builder = SystemBuilder::new().with_stop(stop_index);
    for row in rows {
        let glass_name = match &row.glass {
            Some(PatentGlass(name, ..)) => *name,
            None => "air",
        };
        builder = builder.row(glass_row(
            row.radius_mm * scale,
            row.thickness_mm * scale,
            glass_name,
            row.semi_diameter_mm * scale,
        ));
    }
    let system = builder.build(&owned)?;
    let last_semi = rows.last().map_or(10.0, |row| row.semi_diameter_mm * scale);
    let bfl = measured_bfl(&system)?;
    Ok(system.with_image_plane(bfl, Some(last_semi))?)
}

/// The Tessar prescription scaled to `efl_mm`: Paul Rudolph's 1902 Zeiss
/// Tessar (U.S. Patent 721,240, single example at unit focal length 1:5.5,
/// scaled by 50 in the source record), four elements in three groups with a
/// cemented rear pair and the stop between the second element and the rear
/// pair. The patent gives `n_D` and `V` for its four glasses but no catalogue
/// names, so each is modelled from those numbers under its own name.
pub fn tessar_scaled(catalogue: &MaterialLibrary, efl_mm: f64) -> Result<SequentialSystem> {
    let scale = positive_nominal(efl_mm, "scaled Tessar")? / 50.0;
    const ROWS: &[PatentRow] = &[
        PatentRow {
            radius_mm: 10.75,
            thickness_mm: 1.65,
            glass: Some(PatentGlass("tessar-1902-crown-16113-587", 1.61132, 58.7)),
            semi_diameter_mm: 4.79,
        },
        PatentRow {
            radius_mm: 0.0,
            thickness_mm: 0.95,
            glass: None,
            semi_diameter_mm: 4.79,
        },
        PatentRow {
            radius_mm: -37.1,
            thickness_mm: 0.55,
            glass: Some(PatentGlass("tessar-1902-flint-16046-437", 1.60457, 43.7)),
            semi_diameter_mm: 5.33,
        },
        PatentRow {
            radius_mm: 10.4,
            thickness_mm: 1.5,
            glass: None,
            semi_diameter_mm: 5.33,
        },
        PatentRow {
            radius_mm: 0.0,
            thickness_mm: 1.5,
            glass: None,
            semi_diameter_mm: 3.996,
        },
        PatentRow {
            radius_mm: -55.65,
            thickness_mm: 0.55,
            glass: Some(PatentGlass("tessar-1902-rear-crown-15211-520", 1.5211, 52.0)),
            semi_diameter_mm: 4.2,
        },
        PatentRow {
            radius_mm: 12.6,
            thickness_mm: 1.5,
            glass: Some(PatentGlass("tessar-1902-rear-flint-16113-567", 1.61132, 56.7)),
            semi_diameter_mm: 4.2,
        },
        PatentRow {
            radius_mm: -18.35,
            thickness_mm: 0.0,
            glass: None,
            semi_diameter_mm: 4.2,
        },
    ];
    scaled_patent_template(catalogue, ROWS, scale, 4)
}

/// The Sonnar prescription scaled to `efl_mm`: Ludwig Bertele's 1931 Zeiss
/// Ikon Sonnar (U.S. Patent 1,998,704, Example I at f = 100, 1:2, scaled by
/// 0.5 in the source record), six elements in three groups with two cemented
/// pairs. All five glasses are the patent's own `n_D`/`V` values (Example I
/// table), modelled under descriptive names: the lensed corpus record this
/// geometry came from had substituted the modern N‑SK16 and N‑BAF10 glasses
/// for the patent's 1.6185/60.5 front glass and 1.6711/47.3 middle/rear
/// glass, which a 1931 patent cannot have named, so those substitutions are
/// not carried over. The patent gives no iris position, so the stop sits
/// mid‑way in the air space ahead of the rear group, as in the related
/// f/1.5 patent.
pub fn sonnar_scaled(catalogue: &MaterialLibrary, efl_mm: f64) -> Result<SequentialSystem> {
    let scale = positive_nominal(efl_mm, "scaled Sonnar")? / 50.0;
    const ROWS: &[PatentRow] = &[
        PatentRow {
            radius_mm: 28.5,
            thickness_mm: 4.0,
            glass: Some(PatentGlass("sonnar-1931-front-16185-605", 1.6185, 60.5)),
            semi_diameter_mm: 16.59,
        },
        PatentRow {
            radius_mm: 73.15,
            thickness_mm: 0.2,
            glass: None,
            semi_diameter_mm: 16.59,
        },
        PatentRow {
            radius_mm: 18.1,
            thickness_mm: 5.0,
            glass: Some(PatentGlass("sonnar-1931-middle-16711-473", 1.6711, 47.3)),
            semi_diameter_mm: 13.63,
        },
        PatentRow {
            radius_mm: 55.0,
            thickness_mm: 3.0,
            glass: Some(PatentGlass("sonnar-1931-crown-14645-657", 1.4645, 65.7)),
            semi_diameter_mm: 13.63,
        },
        PatentRow {
            radius_mm: -150.0,
            thickness_mm: 3.4,
            glass: Some(PatentGlass("sonnar-1931-flint-16890-312", 1.689, 31.2)),
            semi_diameter_mm: 14.19,
        },
        PatentRow {
            radius_mm: 11.85,
            thickness_mm: 3.75,
            glass: None,
            semi_diameter_mm: 11.49,
        },
        PatentRow {
            radius_mm: 0.0,
            thickness_mm: 3.75,
            glass: None,
            semi_diameter_mm: 7.278,
        },
        PatentRow {
            radius_mm: 100.0,
            thickness_mm: 1.0,
            glass: Some(PatentGlass("sonnar-1931-rear-15647-558", 1.5647, 55.8)),
            semi_diameter_mm: 9.49,
        },
        PatentRow {
            radius_mm: 15.35,
            thickness_mm: 6.0,
            glass: Some(PatentGlass("sonnar-1931-middle-16711-473", 1.6711, 47.3)),
            semi_diameter_mm: 9.49,
        },
        PatentRow {
            radius_mm: -76.32,
            thickness_mm: 0.0,
            glass: None,
            semi_diameter_mm: 9.49,
        },
    ];
    scaled_patent_template(catalogue, ROWS, scale, 6)
}

/// The Heliar prescription scaled to `efl_mm`: Hans Harting's 1901
/// Voigtländer Heliar (U.S. Patent 716,035, single example at f = 100,
/// 1:4), the symmetric five‑element anastigmat whose two cemented doublets
/// flank a central singlet with the stop just behind it. Its two patent
/// glasses alternate between the doublets and the centre and are modelled
/// from their `n_D`/`V` under their own names.
pub fn heliar_scaled(catalogue: &MaterialLibrary, efl_mm: f64) -> Result<SequentialSystem> {
    let scale = positive_nominal(efl_mm, "scaled Heliar")? / 100.0;
    const ROWS: &[PatentRow] = &[
        PatentRow {
            radius_mm: 41.0,
            thickness_mm: 1.6,
            glass: Some(PatentGlass("heliar-1901-flint-15638-414", 1.5638, 41.4)),
            semi_diameter_mm: 17.05,
        },
        PatentRow {
            radius_mm: 25.76,
            thickness_mm: 3.6,
            glass: Some(PatentGlass("heliar-1901-crown-16080-564", 1.608, 56.4)),
            semi_diameter_mm: 12.6,
        },
        PatentRow {
            radius_mm: -583.8,
            thickness_mm: 8.1,
            glass: None,
            semi_diameter_mm: 12.6,
        },
        PatentRow {
            radius_mm: -44.76,
            thickness_mm: 1.6,
            glass: Some(PatentGlass("heliar-1901-flint-15638-414", 1.5638, 41.4)),
            semi_diameter_mm: 11.15,
        },
        PatentRow {
            radius_mm: 44.76,
            thickness_mm: 1.3,
            glass: None,
            semi_diameter_mm: 11.15,
        },
        PatentRow {
            radius_mm: 0.0,
            thickness_mm: 6.8,
            glass: None,
            semi_diameter_mm: 10.228,
        },
        PatentRow {
            radius_mm: 583.8,
            thickness_mm: 3.6,
            glass: Some(PatentGlass("heliar-1901-crown-16080-564", 1.608, 56.4)),
            semi_diameter_mm: 11.86,
        },
        PatentRow {
            radius_mm: -25.76,
            thickness_mm: 1.6,
            glass: Some(PatentGlass("heliar-1901-flint-15638-414", 1.5638, 41.4)),
            semi_diameter_mm: 11.86,
        },
        PatentRow {
            radius_mm: -41.0,
            thickness_mm: 0.0,
            glass: None,
            semi_diameter_mm: 13.94,
        },
    ];
    scaled_patent_template(catalogue, ROWS, scale, 5)
}

/// The rows of one cemented achromat group, the last row carrying `gap_after`.
fn achromat_group_rows(
    catalogue: &MaterialLibrary,
    focal_length_mm: f64,
    thickness_each_mm: f64,
    semi_diameter_mm: f64,
    gap_after_mm: f64,
) -> Result<Vec<Row>> {
    let radii = achromat_radii(
        catalogue,
        focal_length_mm,
        "N-BK7",
        "N-SF11",
        thickness_each_mm,
        semi_diameter_mm,
    )?;
    Ok(vec![
        glass_row(radii[0], thickness_each_mm, "N-BK7", semi_diameter_mm),
        glass_row(radii[1], thickness_each_mm, "N-SF11", semi_diameter_mm),
        glass_row(radii[2], gap_after_mm, "air", semi_diameter_mm),
    ])
}

/// The rows of one singlet group, the last row carrying `gap_after`.
fn singlet_group_rows(
    catalogue: &MaterialLibrary,
    focal_length_mm: f64,
    glass: &str,
    thickness_mm: f64,
    semi_diameter_mm: f64,
    gap_after_mm: f64,
) -> Result<Vec<Row>> {
    let (front, back) = singlet_radii(catalogue, focal_length_mm, glass, 0.0, thickness_mm, semi_diameter_mm)?;
    Ok(vec![
        glass_row(front, thickness_mm, glass, semi_diameter_mm),
        glass_row(back, gap_after_mm, "air", semi_diameter_mm),
    ])
}

/// The paraxial power (1/mm) of a row stack at the d line, for gap solving.
fn stack_power(catalogue: &MaterialLibrary, rows: &[Row], stop_index: usize) -> Result<f64> {
    let mut builder = SystemBuilder::new().with_stop(stop_index);
    for row in rows {
        builder = builder.row(row.clone());
    }
    let system = builder.build(catalogue)?;
    let resolved = system.resolve()?;
    let paraxial = ParaxialSystem::new(&resolved, 587.5618)?;
    Ok(paraxial.efl().map_or(0.0, |efl| 1.0 / efl))
}

/// Solves the inter‑group gap (mm) that puts a two‑group stack's paraxial power on
/// `1 / target_efl_mm`, by bracketing and bisection on the power residual
/// (monotone in the gap for the layouts here, and continuous through afocality,
/// where a focal‑length residual would jump).
fn solve_gap<F>(catalogue: &MaterialLibrary, target_efl_mm: f64, stop_index: usize, make_rows: F) -> Result<f64>
where
    F: Fn(f64) -> Result<Vec<Row>>,
{
    let target_power = 1.0 / target_efl_mm;
    let residual =
        |gap: f64| -> Result<f64> { Ok(stack_power(catalogue, &make_rows(gap)?, stop_index)? - target_power) };
    let mut previous: Option<(f64, f64)> = None;
    let mut bracket = None;
    for fraction in [0.01, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0] {
        let gap = fraction * target_efl_mm;
        let value = residual(gap)?;
        if value == 0.0 {
            return Ok(gap);
        }
        if let Some((prev_gap, prev_value)) = previous
            && (prev_value < 0.0) != (value < 0.0)
        {
            bracket = Some((prev_gap, gap, prev_value));
            break;
        }
        previous = Some((gap, value));
    }
    let (mut lo, mut hi, mut lo_value) = bracket.ok_or_else(|| {
        Error::InvalidParameter(format!(
            "no inter-group gap reaches a {target_efl_mm} mm focal length with these group powers"
        ))
    })?;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        let value = residual(mid)?;
        if value == 0.0 || (hi - lo).abs() < 1e-9 * target_efl_mm {
            return Ok(mid);
        }
        if (value < 0.0) == (lo_value < 0.0) {
            lo = mid;
            lo_value = value;
        } else {
            hi = mid;
        }
    }
    Ok(0.5 * (lo + hi))
}

/// A telephoto system of focal length `efl_mm`: a positive achromat front group
/// (f = 0.8·EFL) and a negative singlet rear group (f = −0.5·EFL), the gap solved
/// for the target power. First‑order template — the back focal length ends up
/// short, as a telephoto's should, but no aberration correction is claimed.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive target or an unreachable gap.
pub fn telephoto_system(catalogue: &MaterialLibrary, efl_mm: f64) -> Result<SequentialSystem> {
    let efl = positive_nominal(efl_mm, "telephoto system")?;
    let semi = 0.12 * efl;
    let front_f = 0.8 * efl;
    let make_rows = |gap: f64| -> Result<Vec<Row>> {
        let mut rows = achromat_group_rows(catalogue, front_f, 0.06 * front_f, semi, gap)?;
        rows.extend(singlet_group_rows(
            catalogue,
            -0.5 * efl,
            "N-SF11",
            0.12 * 0.5 * efl,
            semi,
            0.0,
        )?);
        Ok(rows)
    };
    let gap = solve_gap(catalogue, efl, 3, make_rows)?;
    eyepiece_system(catalogue, make_rows(gap)?, 3, semi)
}

/// A retrofocus system of focal length `efl_mm`: a negative singlet front group
/// (f = −0.5·EFL) and a positive achromat rear group (f = 0.8·EFL), the gap solved
/// for the target power. First‑order template — the back focal length ends up long
/// relative to the focal length, as a retrofocus's should.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive target or an unreachable gap.
pub fn retrofocus_system(catalogue: &MaterialLibrary, efl_mm: f64) -> Result<SequentialSystem> {
    let efl = positive_nominal(efl_mm, "retrofocus system")?;
    let semi = 0.12 * efl;
    let rear_f = 0.8 * efl;
    let make_rows = |gap: f64| -> Result<Vec<Row>> {
        let mut rows = singlet_group_rows(catalogue, -0.5 * efl, "N-SF11", 0.12 * 0.5 * efl, semi, gap)?;
        rows.extend(achromat_group_rows(catalogue, rear_f, 0.06 * rear_f, semi, 0.0)?);
        Ok(rows)
    };
    let gap = solve_gap(catalogue, efl, 2, make_rows)?;
    eyepiece_system(catalogue, make_rows(gap)?, 2, semi)
}

/// A Petzval system of focal length `efl_mm`: two cemented achromats (each
/// f = 1.6·EFL) separated by a solved gap — the Petzval layout of separated
/// positive groups. First‑order template.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive target or an unreachable gap.
pub fn petzval_system(catalogue: &MaterialLibrary, efl_mm: f64) -> Result<SequentialSystem> {
    let efl = positive_nominal(efl_mm, "Petzval system")?;
    let semi = 0.12 * efl;
    let group_f = 1.6 * efl;
    let make_rows = |gap: f64| -> Result<Vec<Row>> {
        let mut rows = achromat_group_rows(catalogue, group_f, 0.06 * group_f, semi, gap)?;
        rows.extend(achromat_group_rows(catalogue, group_f, 0.06 * group_f, semi, 0.0)?);
        Ok(rows)
    };
    let gap = solve_gap(catalogue, efl, 3, make_rows)?;
    eyepiece_system(catalogue, make_rows(gap)?, 3, semi)
}

/// A telescope assembled from a catalogue objective and eyepiece: the two systems
/// are kept separate (the eyepiece is built for the eye side), with the
/// magnification and exit pupil taken from their measured focal lengths.
#[derive(Debug)]
pub struct Telescope {
    /// The objective system (its image plane is the intermediate focal plane).
    pub objective: SequentialSystem,
    /// The eyepiece system.
    pub eyepiece: SequentialSystem,
    /// Angular magnification, measured: negative for an inverting (Keplerian)
    /// eyepiece, positive for the Galilean form.
    pub magnification: f64,
    /// Measured objective effective focal length in mm.
    pub objective_efl_mm: f64,
    /// Measured eyepiece effective focal length in mm.
    pub eyepiece_efl_mm: f64,
    /// Exit pupil diameter in mm: objective clear diameter over |magnification|.
    pub exit_pupil_mm: f64,
}

/// The paraxial EFL of a built system at the d line.
///
/// # Errors
/// [`Error::InvalidParameter`] when the system is afocal or has no focal length.
fn measured_efl(system: &SequentialSystem) -> Result<f64> {
    let resolved = system.resolve()?;
    ParaxialSystem::new(&resolved, 587.5618)?
        .efl()
        .ok_or_else(|| Error::InvalidParameter("the system is afocal, so it has no focal length".to_string()))
}

/// A Keplerian telescope: an achromat objective of `objective_efl_mm` at f/8 with a
/// Plössl eyepiece of nominal focal length `eyepiece_nominal_mm`.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive focal length, or a generator error.
pub fn keplerian_telescope(
    catalogue: &MaterialLibrary,
    objective_efl_mm: f64,
    eyepiece_nominal_mm: f64,
) -> Result<Telescope> {
    let objective_efl = positive_nominal(objective_efl_mm, "Keplerian objective")?;
    let semi = objective_efl / 16.0;
    let spec = AchromatSpec::new(objective_efl, "N-BK7", "N-SF11")?.semi_diameter_mm(semi);
    let objective = Achromat::design(&spec, catalogue)?.build(catalogue)?;
    let eyepiece = plossl_eyepiece(catalogue, eyepiece_nominal_mm)?;
    telescope(objective, eyepiece, 2.0 * semi)
}

/// A Galilean telescope: an achromat objective of `objective_efl_mm` at f/8 with a
/// negative singlet eyepiece of focal length `−eyepiece_nominal_mm`. Upright,
/// positive magnification, no intermediate focus.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive focal length, or a generator error.
pub fn galilean_telescope(
    catalogue: &MaterialLibrary,
    objective_efl_mm: f64,
    eyepiece_nominal_mm: f64,
) -> Result<Telescope> {
    let objective_efl = positive_nominal(objective_efl_mm, "Galilean objective")?;
    let nominal = positive_nominal(eyepiece_nominal_mm, "Galilean eyepiece")?;
    let semi = objective_efl / 16.0;
    let spec = AchromatSpec::new(objective_efl, "N-BK7", "N-SF11")?.semi_diameter_mm(semi);
    let objective = Achromat::design(&spec, catalogue)?.build(catalogue)?;
    let eyepiece = singlet(catalogue, -nominal, "N-BK7")?;
    telescope(objective, eyepiece, 2.0 * semi)
}

/// A Newtonian telescope: a paraboloid primary of `primary_efl_mm` at f/8, a flat
/// 90° fold diagonal 80 % of the way to focus, and a Plössl eyepiece. The objective
/// system runs primary → fold → focal plane beside the tube.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive focal length, or a generator error.
pub fn newtonian_telescope(
    catalogue: &MaterialLibrary,
    primary_efl_mm: f64,
    eyepiece_nominal_mm: f64,
) -> Result<Telescope> {
    let primary_efl = positive_nominal(primary_efl_mm, "Newtonian primary")?;
    let semi = primary_efl / 16.0;
    let primary = MirrorSpec::new(primary_efl)?
        .conic_constant(-1.0)
        .semi_diameter_mm(semi);
    let separation = 0.8 * primary_efl;
    let objective = SystemBuilder::new()
        .row(mirror_row(&primary)?.thickness(separation))
        .row(fold_mirror(90.0, Some(0.7 * semi))?)
        .build(catalogue)?
        .with_image_plane(primary_efl - separation, Some(semi))?;
    let eyepiece = plossl_eyepiece(catalogue, eyepiece_nominal_mm)?;
    telescope(objective, eyepiece, 2.0 * semi)
}

/// A Cassegrain telescope: a paraboloid primary of `primary_efl_mm` at f/8 and a
/// convex hyperboloid secondary of magnification `secondary_magnification`
/// (effective focal length `m · f_primary`), 60 % of the primary focal length in
/// front of the primary, with a Plössl eyepiece. The focus falls behind the primary.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive focal length or a secondary
/// magnification at or below 1, or a generator error.
pub fn cassegrain_telescope(
    catalogue: &MaterialLibrary,
    primary_efl_mm: f64,
    secondary_magnification: f64,
    eyepiece_nominal_mm: f64,
) -> Result<Telescope> {
    let primary_efl = positive_nominal(primary_efl_mm, "Cassegrain primary")?;
    if !(secondary_magnification.is_finite() && secondary_magnification > 1.0) {
        return Err(Error::InvalidParameter(format!(
            "a Cassegrain secondary magnification must exceed 1, got {secondary_magnification}"
        )));
    }
    let semi = primary_efl / 16.0;
    let separation = 0.6 * primary_efl;
    let primary = MirrorSpec::new(primary_efl)?
        .conic_constant(-1.0)
        .semi_diameter_mm(semi);
    // The secondary's (diverging) focal magnitude from the two-mirror power
    // Φ = φ_p + φ_s − sep·φ_p·φ_s at Φ = 1/(m·f_p): f_s = (f_p − sep)·m/(m−1).
    let secondary_focal = (primary_efl - separation) * secondary_magnification / (secondary_magnification - 1.0);
    let secondary_conic = -((secondary_magnification + 1.0) / (secondary_magnification - 1.0)).powi(2);
    // The secondary is convex toward the primary: a diverging mirror, hence the
    // negative focal length (its row radius comes out positive).
    let secondary = MirrorSpec::new(-secondary_focal)?
        .conic_constant(secondary_conic)
        .semi_diameter_mm(1.3 * semi / secondary_magnification);
    let objective = SystemBuilder::new()
        .row(mirror_row(&primary)?.thickness(separation))
        .row(mirror_row(&secondary)?)
        .build(catalogue)?;
    // The focus distance past the secondary is taken from the paraxial model
    // rather than a second hand formula.
    let bfl = measured_bfl(&objective)?;
    let objective = objective.with_image_plane(bfl, Some(semi))?;
    let eyepiece = plossl_eyepiece(catalogue, eyepiece_nominal_mm)?;
    telescope(objective, eyepiece, 2.0 * semi)
}

/// The paraxial back focal distance of a built system at the d line, in mm
/// along its final leg.
///
/// # Errors
/// [`Error::InvalidParameter`] when the system has no measurable focus.
fn measured_bfl(system: &SequentialSystem) -> Result<f64> {
    let resolved = system.resolve()?;
    ParaxialSystem::new(&resolved, 587.5618)?
        .bfl()
        .filter(|bfl| bfl.is_finite() && *bfl > 0.0)
        .ok_or_else(|| Error::InvalidParameter("the system has no positive back focal distance".to_string()))
}

/// Assembles a [`Telescope`] from its parts, measuring both focal lengths.
fn telescope(objective: SequentialSystem, eyepiece: SequentialSystem, objective_diameter_mm: f64) -> Result<Telescope> {
    // A mirror objective reports a negative focal length under the sequential
    // unfolding convention; the physical focal length is its magnitude.
    let objective_efl_mm = measured_efl(&objective)?.abs();
    let eyepiece_efl_mm = measured_efl(&eyepiece)?;
    let magnification = -objective_efl_mm / eyepiece_efl_mm;
    Ok(Telescope {
        objective,
        eyepiece,
        magnification,
        objective_efl_mm,
        eyepiece_efl_mm,
        exit_pupil_mm: objective_diameter_mm / magnification.abs(),
    })
}

/// The prism erector of a combined instrument, in its own traceable scene, with
/// the central ray's glass path through it in mm (the basis of the focus shift
/// applied to the objective's image plane).
#[derive(Debug)]
pub enum Erector {
    /// A Porro pair: two right-angle prisms, beam restored parallel and displaced.
    Porro {
        /// The merged prism scene.
        assembly: PrismAssembly,
        /// Central-ray glass path through both prisms, mm.
        glass_path_mm: f64,
    },
    /// A Schmidt-Pechan system: straight-through, erect in both axes.
    SchmidtPechan {
        /// The merged prism scene.
        assembly: PrismAssembly,
        /// Central-ray glass path through both prisms, mm.
        glass_path_mm: f64,
    },
    /// An Amici roof prism: one roofed right-angle prism, 90° turn.
    AmiciRoof {
        /// The roofed prism solid.
        prism: RoofPrism,
        /// Central-ray glass path through the prism, mm.
        glass_path_mm: f64,
    },
}

impl Erector {
    /// Surfaces in the erector's scene.
    #[must_use]
    pub fn surface_count(&self) -> usize {
        match self {
            Self::Porro { assembly, .. } | Self::SchmidtPechan { assembly, .. } => assembly.scene.len(),
            Self::AmiciRoof { prism, .. } => prism.scene().len(),
        }
    }

    /// The erector's name, for reports.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Porro { .. } => "Porro pair",
            Self::SchmidtPechan { .. } => "Schmidt-Pechan",
            Self::AmiciRoof { .. } => "Amici roof",
        }
    }

    /// The central ray's glass path through the erector, in mm.
    #[must_use]
    pub const fn glass_path_mm(&self) -> f64 {
        match self {
            Self::Porro { glass_path_mm, .. }
            | Self::SchmidtPechan { glass_path_mm, .. }
            | Self::AmiciRoof { glass_path_mm, .. } => *glass_path_mm,
        }
    }
}

/// A combined erecting instrument — binocular barrel, spotting scope, terrestrial
/// telescope — assembled from a sequential objective, a prism erector in its own
/// scene, and a sequential eyepiece, as a [`Telescope`] is assembled from its two
/// lens systems. The groups are kept separate, in each engine's own frame: the
/// objective's image plane is the intermediate focus the erector hands to the
/// eyepiece, and the magnification is taken from the measured focal lengths with
/// the sign the erector gives it — positive, erect, as these instruments are used.
#[derive(Debug)]
pub struct Instrument {
    /// The objective system (its image plane is the intermediate focal plane).
    pub objective: SequentialSystem,
    /// The prism erector between objective and eyepiece.
    pub erector: Erector,
    /// The eyepiece system.
    pub eyepiece: SequentialSystem,
    /// Angular magnification, measured and positive (the image is erect).
    pub magnification: f64,
    /// Measured objective effective focal length in mm.
    pub objective_efl_mm: f64,
    /// Measured eyepiece effective focal length in mm.
    pub eyepiece_efl_mm: f64,
    /// Exit pupil diameter in mm: objective clear diameter over the magnification.
    pub exit_pupil_mm: f64,
    /// The intermediate focus shift from the erector's glass path,
    /// `t·(1 − 1/n)` in mm, already applied to the objective's image plane: the
    /// intermediate image forms this much closer than the objective's air focus,
    /// and the eyepiece is spaced to that plane.
    pub focus_shift_mm: f64,
}

/// Assembles an [`Instrument`] from its parts, measuring both focal lengths.
fn instrument(
    objective: SequentialSystem,
    erector: Erector,
    eyepiece: SequentialSystem,
    objective_diameter_mm: f64,
    focus_shift_mm: f64,
) -> Result<Instrument> {
    let objective_efl_mm = measured_efl(&objective)?.abs();
    let eyepiece_efl_mm = measured_efl(&eyepiece)?;
    // The erector turns the Keplerian inversion back upright: the magnification
    // is the objective-to-eyepiece focal ratio, positive.
    let magnification = objective_efl_mm / eyepiece_efl_mm.abs();
    Ok(Instrument {
        objective,
        erector,
        eyepiece,
        magnification,
        objective_efl_mm,
        eyepiece_efl_mm,
        exit_pupil_mm: objective_diameter_mm / magnification,
        focus_shift_mm,
    })
}

/// The focus shift a glass path of `glass_path_mm` in N-BK7 introduces:
/// `t·(1 − 1/n)` at the d line, the reduced-thickness displacement the
/// intermediate image moves toward the objective by when the erector's glass
/// sits in the converging beam.
fn focus_shift(catalogue: &MaterialLibrary, glass_path_mm: f64) -> Result<f64> {
    let n = glass(catalogue, "N-BK7")?.n(587.5618);
    Ok(glass_path_mm * (1.0 - 1.0 / n))
}

/// An achromat objective whose image plane is pulled `shift_mm` toward the
/// objective from its air focus, for the erector glass path in the beam.
fn achromat_objective_shifted(
    catalogue: &MaterialLibrary,
    focal_length_mm: f64,
    semi_diameter_mm: f64,
    shift_mm: f64,
) -> Result<SequentialSystem> {
    let spec = AchromatSpec::new(focal_length_mm, "N-BK7", "N-SF11")?
        .semi_diameter_mm(semi_diameter_mm)
        .without_image_plane();
    let design = Achromat::design(&spec, catalogue)?;
    Ok(design
        .build(catalogue)?
        .with_image_plane(design.back_focal_distance_mm - shift_mm, Some(semi_diameter_mm))?)
}

/// A Porro-pair binocular barrel: an achromat objective of `objective_efl_mm` and
/// clear diameter `objective_diameter_mm`, a Porro-pair erector (legs 60 % of the
/// objective diameter), and a Plössl eyepiece of nominal `eyepiece_nominal_mm`.
/// Erect image; magnification from the measured focal lengths.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non-positive size, or a generator/prism error.
pub fn binocular_porro(
    catalogue: &MaterialLibrary,
    objective_efl_mm: f64,
    objective_diameter_mm: f64,
    eyepiece_nominal_mm: f64,
) -> Result<Instrument> {
    let objective_efl = positive_nominal(objective_efl_mm, "binocular objective")?;
    let diameter = positive_nominal(objective_diameter_mm, "binocular objective diameter")?;
    let leg = 0.6 * diameter;
    // Central ray: one leg of glass in each Porro prism.
    let erector = Erector::Porro {
        assembly: porro_pair(catalogue, leg, 5.0)?,
        glass_path_mm: 2.0 * leg,
    };
    let shift = focus_shift(catalogue, erector.glass_path_mm())?;
    let objective = achromat_objective_shifted(catalogue, objective_efl, diameter / 2.0, shift)?;
    let eyepiece = plossl_eyepiece(catalogue, eyepiece_nominal_mm)?;
    instrument(objective, erector, eyepiece, diameter, shift)
}

/// A roof binocular barrel: the [`binocular_porro`] objective and eyepiece with
/// a straight-through Schmidt-Pechan roof erector (Pechan width 60 % of the
/// objective diameter) in place of the Porro pair. The beam leaves parallel to
/// its entrance direction, erect in both axes, as a roof binocular's must.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non-positive size, or a generator/prism error.
pub fn binocular_roof(
    catalogue: &MaterialLibrary,
    objective_efl_mm: f64,
    objective_diameter_mm: f64,
    eyepiece_nominal_mm: f64,
) -> Result<Instrument> {
    let objective_efl = positive_nominal(objective_efl_mm, "binocular objective")?;
    let diameter = positive_nominal(objective_diameter_mm, "binocular objective diameter")?;
    let (assembly, glass_path_mm) = schmidt_pechan(catalogue, 0.6 * diameter)?;
    let erector = Erector::SchmidtPechan {
        assembly,
        glass_path_mm,
    };
    let shift = focus_shift(catalogue, glass_path_mm)?;
    let objective = achromat_objective_shifted(catalogue, objective_efl, diameter / 2.0, shift)?;
    let eyepiece = plossl_eyepiece(catalogue, eyepiece_nominal_mm)?;
    instrument(objective, erector, eyepiece, diameter, shift)
}

/// A spotting scope: an apochromatic triplet objective (`S-FPL53`/`F2`/`N-SF11`,
/// `objective_efl_mm`, clear diameter `objective_diameter_mm`), a straight-through
/// Schmidt-Pechan roof erector, and a Plössl eyepiece — the erect-image
/// straight-through scope.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non-positive size, or a generator/prism error.
pub fn spotting_scope(
    catalogue: &MaterialLibrary,
    objective_efl_mm: f64,
    objective_diameter_mm: f64,
    eyepiece_nominal_mm: f64,
) -> Result<Instrument> {
    let objective_efl = positive_nominal(objective_efl_mm, "spotting-scope objective")?;
    let diameter = positive_nominal(objective_diameter_mm, "spotting-scope objective diameter")?;
    let (assembly, glass_path_mm) = schmidt_pechan(catalogue, 0.6 * diameter)?;
    let erector = Erector::SchmidtPechan {
        assembly,
        glass_path_mm,
    };
    let shift = focus_shift(catalogue, glass_path_mm)?;
    let spec = ApochromatSpec::new(objective_efl, ["S-FPL53", "F2", "N-SF11"])?
        .semi_diameter_mm(diameter / 2.0)
        .without_image_plane();
    let design = Apochromat::design(&spec, catalogue)?;
    let objective = design
        .build(catalogue)?
        .with_image_plane(design.back_focal_distance_mm - shift, Some(diameter / 2.0))?;
    let eyepiece = plossl_eyepiece(catalogue, eyepiece_nominal_mm)?;
    instrument(objective, erector, eyepiece, diameter, shift)
}

/// A terrestrial telescope: the Keplerian train (achromat objective at f/8, Plössl
/// eyepiece) with a Porro-pair erector between them, so the image is erect for
/// land use and the magnification positive.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non-positive size, or a generator/prism error.
pub fn terrestrial_telescope(
    catalogue: &MaterialLibrary,
    objective_efl_mm: f64,
    eyepiece_nominal_mm: f64,
) -> Result<Instrument> {
    let objective_efl = positive_nominal(objective_efl_mm, "terrestrial objective")?;
    let semi = objective_efl / 16.0;
    let erector = Erector::Porro {
        assembly: porro_pair(catalogue, 40.0, 5.0)?,
        glass_path_mm: 80.0,
    };
    let shift = focus_shift(catalogue, erector.glass_path_mm())?;
    let objective = achromat_objective_shifted(catalogue, objective_efl, semi, shift)?;
    let eyepiece = plossl_eyepiece(catalogue, eyepiece_nominal_mm)?;
    instrument(objective, erector, eyepiece, 2.0 * semi, shift)
}

/// A compound microscope: objective, an optional infinity tube lens, and eyepiece,
/// with the first-order magnifications. The objective's lateral magnification is
/// `−tube_length / f_objective` (the 160 mm DIN tube length for the finite form,
/// the tube lens focal length for the infinity form); the total is that times the
/// eyepiece's relaxed-eye angular magnification `250 mm / f_eyepiece`, the 250 mm
/// being the conventional near point. Both are negative: the image is inverted.
#[derive(Debug)]
pub struct Microscope {
    /// The objective system, without image plane (its conjugate is the tube
    /// length's, or infinity).
    pub objective: SequentialSystem,
    /// The tube lens system, for the infinity-corrected form; `None` when finite.
    pub tube_lens: Option<SequentialSystem>,
    /// The eyepiece system.
    pub eyepiece: SequentialSystem,
    /// The condenser system under the stage (`illumination::abbe_condenser`):
    /// every catalogue microscope carries one.
    pub condenser: Option<SequentialSystem>,
    /// Tube length in mm: 160 for the finite form, the tube lens focal length for
    /// the infinity form.
    pub tube_length_mm: f64,
    /// Measured objective effective focal length in mm.
    pub objective_efl_mm: f64,
    /// Measured eyepiece effective focal length in mm.
    pub eyepiece_efl_mm: f64,
    /// Objective lateral magnification, `−tube_length / f_objective`.
    pub lateral_magnification: f64,
    /// Total magnification at the 250 mm near point, lateral times eyepiece.
    pub total_magnification: f64,
}

/// Assembles a [`Microscope`] from its parts, measuring both focal lengths.
fn microscope(
    objective: SequentialSystem,
    tube_lens: Option<SequentialSystem>,
    eyepiece: SequentialSystem,
    condenser: Option<SequentialSystem>,
    tube_length_mm: f64,
) -> Result<Microscope> {
    let objective_efl_mm = measured_efl(&objective)?.abs();
    let eyepiece_efl_mm = measured_efl(&eyepiece)?;
    let lateral_magnification = -tube_length_mm / objective_efl_mm;
    Ok(Microscope {
        total_magnification: lateral_magnification * (250.0 / eyepiece_efl_mm.abs()),
        objective,
        tube_lens,
        eyepiece,
        condenser,
        tube_length_mm,
        objective_efl_mm,
        eyepiece_efl_mm,
        lateral_magnification,
    })
}

/// A microscope objective: a cemented achromat doublet of focal length
/// `focal_length_mm` at semi-diameter `semi_diameter_mm`, built without an image
/// plane — a finite objective images at the tube length, an infinity one at
/// infinity, and neither focus is the objective's own focal plane.
fn microscope_objective(
    catalogue: &MaterialLibrary,
    focal_length_mm: f64,
    semi_diameter_mm: f64,
) -> Result<SequentialSystem> {
    let thickness = 0.15 * focal_length_mm;
    let spec = AchromatSpec::new(focal_length_mm, "N-BK7", "N-SF11")?
        .thicknesses_mm(thickness, thickness)
        .semi_diameter_mm(semi_diameter_mm)
        .without_image_plane();
    Achromat::design(&spec, catalogue)?.build(catalogue)
}

/// A finite-tube microscope on the 160 mm DIN tube length: an achromat objective
/// of `objective_efl_mm` (lateral magnification `−160 / f`) and a Plössl eyepiece
/// of nominal `eyepiece_nominal_mm`.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non-positive size, or a generator error.
pub fn microscope_finite(
    catalogue: &MaterialLibrary,
    objective_efl_mm: f64,
    eyepiece_nominal_mm: f64,
) -> Result<Microscope> {
    let objective_efl = positive_nominal(objective_efl_mm, "microscope objective")?;
    let objective = microscope_objective(catalogue, objective_efl, 0.18 * objective_efl)?;
    let eyepiece = plossl_eyepiece(catalogue, eyepiece_nominal_mm)?;
    let condenser = crate::illumination::abbe_condenser(catalogue, 15.0, 5.0)?;
    microscope(objective, None, eyepiece, Some(condenser), 160.0)
}

/// An infinity-corrected microscope: an achromat objective of `objective_efl_mm`
/// working in collimated space, a cemented-achromat tube lens of
/// `tube_lens_efl_mm` (the lateral magnification is `−f_tube / f_objective`), and
/// a Plössl eyepiece of nominal `eyepiece_nominal_mm`.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non-positive size, or a generator error.
pub fn microscope_infinity(
    catalogue: &MaterialLibrary,
    objective_efl_mm: f64,
    tube_lens_efl_mm: f64,
    eyepiece_nominal_mm: f64,
) -> Result<Microscope> {
    let objective_efl = positive_nominal(objective_efl_mm, "microscope objective")?;
    let tube_efl = positive_nominal(tube_lens_efl_mm, "microscope tube lens")?;
    let objective = microscope_objective(catalogue, objective_efl, 0.18 * objective_efl)?;
    let tube_spec = AchromatSpec::new(tube_efl, "N-BK7", "N-SF11")?
        .semi_diameter_mm(0.0625 * tube_efl)
        .without_image_plane();
    let tube_lens = Achromat::design(&tube_spec, catalogue)?.build(catalogue)?;
    let eyepiece = plossl_eyepiece(catalogue, eyepiece_nominal_mm)?;
    let condenser = crate::illumination::abbe_condenser(catalogue, 15.0, 5.0)?;
    microscope(objective, Some(tube_lens), eyepiece, Some(condenser), tube_efl)
}

/// What one built entry measures: its surface count and, for a sequential system,
/// its paraxial effective focal length at the d line.
#[derive(Debug, Clone, PartialEq)]
pub struct EntrySummary {
    /// The entry's id.
    pub id: &'static str,
    /// The entry's kind.
    pub kind: EntryKind,
    /// Surfaces in the built object.
    pub surfaces: usize,
    /// Paraxial EFL in mm at 587.5618 nm, for sequential systems; `None` otherwise
    /// (or when the system has no focal length, e.g. an afocal row).
    pub efl_mm: Option<f64>,
}

/// Builds every entry and measures it. This is the catalogue's self‑check: an entry
/// that does not build, or whose focal length cannot be taken, fails here.
///
/// # Errors
/// The first entry build error encountered.
pub fn summaries(catalogue: &MaterialLibrary) -> Result<Vec<EntrySummary>> {
    let mut out = Vec::with_capacity(ENTRIES.len());
    for entry in ENTRIES {
        let built = build(entry.id, catalogue)?;
        let efl_mm = match &built {
            Built::Sequential(system) => system
                .resolve()
                .ok()
                .and_then(|resolved| ParaxialSystem::new(&resolved, 587.5618).ok())
                .and_then(|paraxial| paraxial.efl()),
            // A telescope's headline focal length is its objective's.
            Built::Telescope(telescope) => Some(telescope.objective_efl_mm),
            Built::Instrument(instrument) => Some(instrument.objective_efl_mm),
            Built::Microscope(microscope) => Some(microscope.objective_efl_mm),
            _ => None,
        };
        out.push(EntrySummary {
            id: entry.id,
            kind: entry.kind,
            surfaces: built.surface_count(),
            efl_mm,
        });
    }
    Ok(out)
}

/// The catalogue index as JSON: every entry's id, name, kind, description and
/// provenance, with its built summary (surface count, EFL where it has one).
///
/// # Errors
/// The first entry build error encountered, from [`summaries`].
pub fn manifest_json(catalogue: &MaterialLibrary) -> Result<String> {
    let summaries = summaries(catalogue)?;
    let by_id: std::collections::HashMap<&str, &EntrySummary> =
        summaries.iter().map(|summary| (summary.id, summary)).collect();
    let entries: Vec<Value> = ENTRIES
        .iter()
        .map(|entry| {
            let summary = by_id[entry.id];
            json!({
                "id": entry.id,
                "name": entry.name,
                "kind": entry.kind.label(),
                "description": entry.description,
                "provenance": entry.provenance,
                "surfaces": summary.surfaces,
                "efl_mm": summary.efl_mm,
            })
        })
        .collect();
    let manifest = json!({
        "format": "taffeta.catalogue/1",
        "entries": entries,
    });
    Ok(serde_json::to_string_pretty(&manifest).unwrap_or_default())
}

/// One prism solid inside a [`PrismAssembly`], with its surface ids in the
/// assembly scene.
#[derive(Debug, Clone, PartialEq)]
pub struct PrismPart {
    /// The part's name (its surfaces are named after it in the scene).
    pub name: String,
    /// Side‑face surface ids, in section edge order (a cemented shared face
    /// appears only in the part that owns the interface surface).
    pub faces: Vec<usize>,
    /// The two end surface ids (`−z`, `+z`).
    pub ends: [usize; 2],
}

/// Several prism solids built into one traceable [`Scene`]: the binocular's Porro
/// pair, a wedge pair, the cemented Amici compound.
#[derive(Debug)]
pub struct PrismAssembly {
    /// The merged scene holding every part's faces.
    pub scene: Scene,
    /// The parts, in build order.
    pub parts: Vec<PrismPart>,
}

impl PrismAssembly {
    /// The part with this name, if the assembly holds it.
    #[must_use]
    pub fn part(&self, name: &str) -> Option<&PrismPart> {
        self.parts.iter().find(|part| part.name == name)
    }
}

/// Merges finished prisms into one scene, recording each part's face ids in it.
fn merge_prisms(named: Vec<(String, Prism)>) -> PrismAssembly {
    let mut scene = Scene::new();
    let mut parts = Vec::with_capacity(named.len());
    for (name, prism) in named {
        let faces: Vec<usize> = prism
            .faces()
            .iter()
            .map(|&id| scene.push(prism.scene.surfaces()[id].clone()))
            .collect();
        let ends = prism.ends().map(|id| scene.push(prism.scene.surfaces()[id].clone()));
        parts.push(PrismPart { name, faces, ends });
    }
    PrismAssembly { scene, parts }
}

/// Merges one extruded [`Prism`] and one roofed prism into one scene, recording
/// each part's face ids in it (the roof prism's ends are its labelled
/// `end.minus`/`end.plus` faces).
///
/// # Errors
/// [`Error::InvalidParameter`] if the roofed solid carries no labelled ends.
pub(crate) fn merge_prism_and_roof(
    first_name: &str,
    first: Prism,
    second_name: &str,
    second: taffeta_waveguide::RoofPrism,
) -> Result<PrismAssembly> {
    let mut scene = Scene::new();
    let mut parts = Vec::with_capacity(2);
    let faces: Vec<usize> = first
        .faces()
        .iter()
        .map(|&id| scene.push(first.scene.surfaces()[id].clone()))
        .collect();
    let ends = first.ends().map(|id| scene.push(first.scene.surfaces()[id].clone()));
    parts.push(PrismPart {
        name: first_name.to_string(),
        faces,
        ends,
    });

    let solid = second.solid();
    let mut remap: Vec<Option<usize>> = vec![None; second.scene().len()];
    for (old, surface) in second.scene().surfaces().iter().enumerate() {
        remap[old] = Some(scene.push(surface.clone()));
    }
    let end_old = |label: &str| -> Result<usize> {
        solid
            .surface_named(label)
            .ok_or_else(|| Error::InvalidParameter(format!("the roofed solid has no `{label}` end face")))
    };
    let ends_old = [end_old("end.minus")?, end_old("end.plus")?];
    let mut ends = [0usize; 2];
    for (slot, &old) in ends_old.iter().enumerate() {
        ends[slot] = remap[old].ok_or_else(|| {
            Error::InvalidParameter("a roof surface was not remapped into the assembly scene".to_string())
        })?;
    }
    let faces: Vec<usize> = solid
        .faces()
        .iter()
        .filter(|&&id| id != ends_old[0] && id != ends_old[1])
        .filter_map(|&id| remap[id])
        .collect();
    parts.push(PrismPart {
        name: second_name.to_string(),
        faces,
        ends,
    });
    Ok(PrismAssembly { scene, parts })
}

/// A Porro pair of right‑angle prisms in N‑BK7: the beam enters the first prism's
/// leg face along +y, turns 90° by total internal reflection at its hypotenuse,
/// crosses the `gap_mm` air space, turns again at the second prism's hypotenuse
/// and leaves along +y — parallel to its entrance direction, laterally displaced
/// by `leg + gap`. The double reflection is also what erects the image in a
/// binocular. Legs are `leg_mm`, extrusion `leg_mm`.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive size, or a prism build error.
pub fn porro_pair(catalogue: &MaterialLibrary, leg_mm: f64, gap_mm: f64) -> Result<PrismAssembly> {
    let leg = positive_nominal(leg_mm, "Porro leg")?;
    if !(gap_mm.is_finite() && gap_mm >= 0.0) {
        return Err(Error::InvalidParameter(format!(
            "a Porro pair needs a non-negative gap, got {gap_mm} mm"
        )));
    }
    let glass = glass(catalogue, "N-BK7")?;
    let first = PrismBuilder::new(glass.clone(), Arc::new(Vacuum), PrismSection::right_angle(leg)?)
        .length_mm(leg)?
        .named("porro.first")
        .build()?;
    // The second prism, to the left of the first and turned so its hypotenuse is
    // parallel to the first's: vertices (top-left, bottom-right, top-right) put
    // its entry face at x = −gap, hypotenuse from (−gap, 0) to (−gap−leg, leg)
    // and its exit face along the top. Counter-clockwise winding:
    let second_section = PrismSection::new(vec![(-gap_mm - leg, leg), (-gap_mm, 0.0), (-gap_mm, leg)])?;
    let second = PrismBuilder::new(glass, Arc::new(Vacuum), second_section)
        .length_mm(leg)?
        .named("porro.second")
        .build()?;
    Ok(merge_prisms(vec![
        ("porro.first".to_string(), first),
        ("porro.second".to_string(), second),
    ]))
}

/// A thin wedge section with its base on `y = y0` from `x0` to `x0 + length` and
/// its thick end at one side: `(x0, y0 + height)` unflipped, `(x0 + length,
/// y0 + height)` flipped. The beam enters the base face along +y and leaves the
/// hypotenuse deviated by about `(n − 1)·atan(height/length)`, toward the thick
/// end (−x unflipped, +x flipped) — the two faces the beam crosses meet at the
/// wedge angle, which is what makes it a wedge.
fn wedge_section(x0: f64, y0: f64, length_mm: f64, height_mm: f64, flipped: bool) -> Result<PrismSection> {
    let thick_x = if flipped { x0 + length_mm } else { x0 };
    let mut points = vec![(x0, y0), (x0 + length_mm, y0), (thick_x, y0 + height_mm)];
    let area: f64 = points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .map(|((x1, y1), (x2, y2))| x1 * y2 - x2 * y1)
        .sum();
    if area < 0.0 {
        points.reverse();
    }
    Ok(PrismSection::new(points)?)
}

/// A pair of identical thin wedges in N‑BK7, `length_mm` long and `height_mm` at
/// the thick end (wedge angle `atan(height/length)`), separated by `separation_mm`
/// along the beam (+y, entering the base faces). With `opposed = false` the
/// deviations add; with `true` the second wedge is flipped about the beam axis
/// and the deviations cancel (the zero‑position of a Risley pair). Extruded 20 mm.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive size or a negative separation.
pub fn wedge_pair(
    catalogue: &MaterialLibrary,
    length_mm: f64,
    height_mm: f64,
    separation_mm: f64,
    opposed: bool,
) -> Result<PrismAssembly> {
    let length = positive_nominal(length_mm, "wedge length")?;
    let height = positive_nominal(height_mm, "wedge height")?;
    if !(separation_mm.is_finite() && separation_mm >= 0.0) {
        return Err(Error::InvalidParameter(format!(
            "a wedge pair needs a non-negative separation, got {separation_mm} mm"
        )));
    }
    let glass = glass(catalogue, "N-BK7")?;
    let first = PrismBuilder::new(
        glass.clone(),
        Arc::new(Vacuum),
        wedge_section(0.0, 0.0, length, height, false)?,
    )
    .named("wedge.first")
    .build()?;
    let second = PrismBuilder::new(
        glass,
        Arc::new(Vacuum),
        wedge_section(0.0, height + separation_mm, length, height, opposed)?,
    )
    .named("wedge.second")
    .build()?;
    Ok(merge_prisms(vec![
        ("wedge.first".to_string(), first),
        ("wedge.second".to_string(), second),
    ]))
}

/// A 2‑D unit vector as `(x, y)`.
type Vec2d = (f64, f64);

fn vec2d_len(v: Vec2d) -> f64 {
    v.0.hypot(v.1)
}

fn vec2d_unit(v: Vec2d) -> Vec2d {
    let len = vec2d_len(v);
    (v.0 / len, v.1 / len)
}

fn vec2d_sub(a: Vec2d, b: Vec2d) -> Vec2d {
    (a.0 - b.0, a.1 - b.1)
}

/// Vector Snell refraction in the section plane: `normal` points against the
/// incident ray (`normal · dir < 0`); `None` on total internal reflection.
fn refract2d(dir: Vec2d, normal: Vec2d, n1: f64, n2: f64) -> Option<Vec2d> {
    let eta = n1 / n2;
    let cos_i = -(dir.0 * normal.0 + dir.1 * normal.1);
    let sin2_t = eta * eta * (1.0 - cos_i * cos_i);
    if sin2_t > 1.0 {
        return None;
    }
    let coeff = eta * cos_i - (1.0 - sin2_t).sqrt();
    Some(vec2d_unit((
        eta * dir.0 + coeff * normal.0,
        eta * dir.1 + coeff * normal.1,
    )))
}

/// The outward (away from the polygon centroid) unit normal of an edge `a → b`
/// of a counter‑clockwise section: `(dy, −dx)` points outward for CCW winding
/// in this codebase's convention (see `PrismSection`).
fn outward_normal2d(a: Vec2d, b: Vec2d) -> Vec2d {
    vec2d_unit((b.1 - a.1, a.0 - b.0))
}

/// Signed angle from `from` to `to`, in radians.
fn signed_angle2d(from: Vec2d, to: Vec2d) -> f64 {
    (from.0 * to.1 - from.1 * to.0).atan2(from.0 * to.0 + from.1 * to.1)
}

/// Orders three section points counter‑clockwise.
fn counter_clockwise(mut points: [Vec2d; 3]) -> [Vec2d; 3] {
    let area = (points[1].0 - points[0].0) * (points[2].1 - points[0].1)
        - (points[2].0 - points[0].0) * (points[1].1 - points[0].1);
    if area < 0.0 {
        points.swap(1, 2);
    }
    points
}

/// An Amici direct‑vision compound prism: an equilateral crown prism (base
/// `base_mm`) cemented to a flint prism sharing the crown's right face, the
/// flint's exit‑face angle solved (by bisection on the exact 2‑D Snell chain at
/// the d line) so a horizontal mean ray leaves horizontal — undeviated but
/// dispersed. The cement interface is a
/// single scene surface with crown on the front side and flint on the back;
/// the flint's copy of that face is omitted. Extruded 20 mm.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive base, a glass the catalogue does
/// not hold, or no flint angle in range giving zero deviation.
pub fn amici_compound_prism(catalogue: &MaterialLibrary, base_mm: f64) -> Result<PrismAssembly> {
    let base = positive_nominal(base_mm, "Amici base")?;
    let crown_glass = glass(catalogue, "N-BK7")?;
    let flint_glass = glass(catalogue, "N-SF11")?;
    let n_crown = crown_glass.n(587.5618);
    let n_flint = flint_glass.n(587.5618);

    let b1 = (0.0, 0.0);
    let b2 = (base, 0.0);
    let apex = (base / 2.0, base * 3.0_f64.sqrt() / 2.0);
    // The mean ray is horizontal, entering the crown's left face at its midpoint.
    // Deviation depends only on the face orientations, so the flint is solved by
    // its exit-face angle: the internal ray directions are fixed by the crown and
    // the cement interface, and the exit face normal that returns the ray to
    // horizontal at the d line is found by bisection below.
    let entrance_mid = ((b1.0 + apex.0) / 2.0, (b1.1 + apex.1) / 2.0);
    let beam: Vec2d = (1.0, 0.0);
    let cement_edge = vec2d_sub(apex, b2);
    let cement_outward = outward_normal2d(b2, apex);
    let shared_len = vec2d_len(cement_edge);
    let cross = |a: Vec2d, b: Vec2d| a.0 * b.1 - a.1 * b.0;
    // Entrance edge in counter-clockwise order is apex→b1; its outward normal
    // points against the incident horizontal ray.
    let in_crown = refract2d(beam, outward_normal2d(apex, b1), 1.0, n_crown)
        .ok_or_else(|| Error::InvalidParameter("the mean ray cannot enter the Amici crown glass".to_string()))?;
    // Where that ray meets the cement face, and its direction inside the flint.
    let to_b2 = vec2d_sub(b2, entrance_mid);
    let denom = cross(in_crown, cement_edge);
    if denom.abs() < 1e-15 {
        return Err(Error::InvalidParameter(
            "the Amici mean ray runs parallel to the cement face".to_string(),
        ));
    }
    let t = cross(to_b2, cement_edge) / denom;
    let hit = (entrance_mid.0 + t * in_crown.0, entrance_mid.1 + t * in_crown.1);
    let in_flint = refract2d(in_crown, (-cement_outward.0, -cement_outward.1), n_crown, n_flint)
        .ok_or_else(|| Error::InvalidParameter("the mean ray cannot cross the Amici cement interface".to_string()))?;
    // Signed deviation for a candidate exit-face outward normal angle (degrees
    // from +x), following the ray from the cement hit to the exit segment
    // b2 → b2 + face_dir·shared_len.
    let deviation = |normal_deg: f64| -> Option<f64> {
        let normal = (normal_deg.to_radians().cos(), normal_deg.to_radians().sin());
        let seg = (-normal.1 * shared_len, normal.0 * shared_len);
        let denom = cross(in_flint, seg);
        if denom.abs() < 1e-15 {
            return None;
        }
        let to_b2 = vec2d_sub(b2, hit);
        let s = cross(to_b2, seg) / denom;
        let u = cross(to_b2, in_flint) / denom;
        if s <= 1e-9 || !(0.0..=1.0).contains(&u) {
            return None;
        }
        let out = refract2d(in_flint, (-normal.0, -normal.1), n_flint, 1.0)?;
        Some(signed_angle2d(beam, out))
    };
    // Scan for sign changes, then bisect each bracket until the deviation at its
    // midpoint is verified zero (the exit face can switch across a bracket, which
    // would make a naive bisection converge on the switch instead of a root).
    let mut brackets: Vec<(f64, f64)> = Vec::new();
    let mut previous: Option<(f64, f64)> = None;
    for step in 0..=32 {
        let degrees = -80.0 + 5.0 * f64::from(step);
        if let Some(value) = deviation(degrees) {
            if value == 0.0 {
                brackets.push((degrees, degrees));
            } else if let Some((prev_deg, prev_value)) = previous
                && (prev_value < 0.0) != (value < 0.0)
            {
                brackets.push((prev_deg, degrees));
            }
            previous = Some((degrees, value));
        }
    }
    let mut solved_deg = None;
    for (mut lo, mut hi) in brackets {
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            match (deviation(lo), deviation(mid)) {
                (Some(lo_value), Some(mid_value)) => {
                    if (mid_value < 0.0) == (lo_value < 0.0) {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                _ => break,
            }
        }
        let mid = 0.5 * (lo + hi);
        if deviation(mid).is_some_and(|value| value.abs() < 1e-9) {
            solved_deg = Some(mid);
            break;
        }
    }
    let solved_deg = solved_deg.ok_or_else(|| {
        Error::InvalidParameter("no exit-face angle gives a direct-vision Amici compound for these glasses".to_string())
    })?;
    // The flint's third vertex, one shared-face length along the exit face from b2.
    let exit_normal = (solved_deg.to_radians().cos(), solved_deg.to_radians().sin());
    let flint_point = (b2.0 - exit_normal.1 * shared_len, b2.1 + exit_normal.0 * shared_len);

    let crown_points = counter_clockwise([b1, b2, apex]);
    let flint_points = counter_clockwise([b2, flint_point, apex]);
    // Which edge of each section is the shared cement face (endpoints b2–apex)?
    let shared_edge = |points: [Vec2d; 3]| -> usize {
        (0..3)
            .find(|&index| {
                let (a, b) = (points[index], points[(index + 1) % 3]);
                (a == b2 && b == apex) || (a == apex && b == b2)
            })
            .unwrap_or(usize::MAX)
    };
    let crown_shared = shared_edge(crown_points);
    let flint_shared = shared_edge(flint_points);
    let crown_section = PrismSection::new(crown_points.to_vec())?;
    let flint_section = PrismSection::new(flint_points.to_vec())?;
    let crown = PrismBuilder::new(crown_glass.clone(), Arc::new(Vacuum), crown_section)
        .named("amici.crown")
        .build()?;
    let flint = PrismBuilder::new(flint_glass.clone(), Arc::new(Vacuum), flint_section)
        .named("amici.flint")
        .build()?;

    // Merge with a single cement surface: the crown's shared face with flint
    // behind it, and the flint's copy of that face dropped.
    let mut scene = Scene::new();
    let mut crown_faces = Vec::new();
    for (index, &id) in crown.faces().iter().enumerate() {
        let face = &crown.scene.surfaces()[id];
        if index == crown_shared {
            crown_faces.push(
                scene.push(
                    SceneSurface::new(face.surface.clone(), crown_glass.clone(), flint_glass.clone())
                        .with_role(face.role)
                        .named("amici.cement"),
                ),
            );
        } else {
            crown_faces.push(scene.push(face.clone()));
        }
    }
    let crown_ends = crown.ends().map(|id| scene.push(crown.scene.surfaces()[id].clone()));
    let mut flint_faces = Vec::new();
    for (index, &id) in flint.faces().iter().enumerate() {
        if index == flint_shared {
            continue;
        }
        flint_faces.push(scene.push(flint.scene.surfaces()[id].clone()));
    }
    let flint_ends = flint.ends().map(|id| scene.push(flint.scene.surfaces()[id].clone()));
    Ok(PrismAssembly {
        scene,
        parts: vec![
            PrismPart {
                name: "amici.crown".to_string(),
                faces: crown_faces,
                ends: crown_ends,
            },
            PrismPart {
                name: "amici.flint".to_string(),
                faces: flint_faces,
                ends: flint_ends,
            },
        ],
    })
}

/// The N‑BK7 prism glass of the prism entries, from the caller's catalogue.
pub(crate) fn glass(catalogue: &MaterialLibrary, name: &str) -> Result<Arc<dyn Material>> {
    catalogue.get(name).ok_or_else(|| Error::UnknownGlass {
        surface: 0,
        name: name.to_string(),
        suggestion: catalogue.closest_name(name).map(str::to_string),
    })
}

/// A polished prism of `section` in N‑BK7 in vacuum, extruded 20 mm.
fn prism(catalogue: &MaterialLibrary, section: PrismSection, name: &str) -> Result<Built> {
    Ok(Built::Prism(
        PrismBuilder::new(glass(catalogue, "N-BK7")?, Arc::new(Vacuum), section)
            .named(name)
            .build()?,
    ))
}
