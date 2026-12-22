//! The Taffeta catalogue: named optical components and systems, by generator and by preset.
//!
//! This module is an index over the builders and presets that already live in the
//! workspace — it adds no new tracing physics:
//!
//! | Entry kind | Built from |
//! |---|---|
//! | [`EntryKind::Lens`] | the parametric generators in [`crate::lenses`] (singlet, cemented and air‑spaced achromats, aspheric singlet) and the plano‑convex preset |
//! | [`EntryKind::LensSystem`] | the published prescriptions in `taffeta_seq::presets` (Cooke triplet, Double Gauss) and the eyepiece assemblies below |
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

use serde_json::{Value, json};
use taffeta_core::material::{Material, MaterialLibrary, Vacuum};
use taffeta_seq::SequentialSystem;
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_waveguide::{Prism, PrismBuilder, PrismSection, RoofPrism, amici_roof, roof_pentaprism};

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
        description: "Three-element Cooke triplet at 50 mm (SK16/F2), stop on the middle element's back surface.",
        provenance: "published prescription (Taylor's Cooke triplet via Optiland's tutorial case study)",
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
        id: "prism.amici-roof.bk7-25",
        name: "Amici roof prism, N-BK7, 25 mm leg",
        kind: EntryKind::Prism,
        description: "Right-angle roof (Amici) prism: turns and erects by one TIR roof, extruded 20 mm.",
        provenance: "original (`taffeta_waveguide::amici_roof`)",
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
    /// A telescope: objective and eyepiece systems with their magnification.
    Telescope(Telescope),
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
            Self::Telescope(telescope) => telescope.objective.len() + telescope.eyepiece.len(),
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
        "system.telephoto-300mm" => Ok(Built::Sequential(telephoto_system(catalogue, 300.0)?)),
        "system.retrofocus-35mm" => Ok(Built::Sequential(retrofocus_system(catalogue, 35.0)?)),
        "system.petzval-100mm" => Ok(Built::Sequential(petzval_system(catalogue, 100.0)?)),
        "telescope.keplerian-1000-plossl25" => Ok(Built::Telescope(keplerian_telescope(catalogue, 1000.0, 25.0)?)),
        "telescope.galilean-500-neg25" => Ok(Built::Telescope(galilean_telescope(catalogue, 500.0, 25.0)?)),
        "telescope.newtonian-1000-plossl25" => Ok(Built::Telescope(newtonian_telescope(catalogue, 1000.0, 25.0)?)),
        "telescope.cassegrain-2000-plossl25" => {
            Ok(Built::Telescope(cassegrain_telescope(catalogue, 500.0, 4.0, 25.0)?))
        }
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
        "prism.amici-roof.bk7-25" => Ok(Built::RoofPrism(amici_roof(25.0, 20.0)?)),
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
fn positive_nominal(nominal_f_mm: f64, what: &str) -> Result<f64> {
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
/// by `efl_mm / 50`, glasses unchanged.
///
/// # Errors
/// [`Error::InvalidParameter`] for a non‑positive target, or the builder's errors.
pub fn cooke_triplet_scaled(catalogue: &MaterialLibrary, efl_mm: f64) -> Result<SequentialSystem> {
    let scale = positive_nominal(efl_mm, "scaled Cooke triplet")? / 50.0;
    const ROWS: &[TemplateRow] = &[
        TemplateRow {
            radius_mm: 30.0189,
            thickness_mm: 4.0,
            glass: Some("sk16"),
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
            glass: Some("sk16"),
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

/// The N‑BK7 prism glass of the prism entries, from the caller's catalogue.
fn glass(catalogue: &MaterialLibrary, name: &str) -> Result<Arc<dyn Material>> {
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
