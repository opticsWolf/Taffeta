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
