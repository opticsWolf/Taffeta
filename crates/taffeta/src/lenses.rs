//! Lens and mirror builders: a singlet, a cemented achromat, a fold mirror.
//!
//! Each builder takes the numbers a first-order design is specified by — a
//! focal length, a bending, a glass, a thickness — and solves the radii that
//! deliver them. The solve is the **thick** one: the radii come from a
//! thin-lens shape factor and are then scaled, keeping the bending, until the
//! paraxial focal length of the real stack equals the target. A singlet or an
//! achromat therefore hits its focal length to the last bits of an `f64` solve
//! rather than to the thin-lens approximation.
//!
//! Bending is Coddington's shape factor `X = (c₁ + c₂) / (c₁ − c₂)`:
//!
//! | `X` | Shape |
//! |---|---|
//! | `0` | equiconvex |
//! | `1` | plano-convex, flat second surface |
//! | `−1` | plano-convex, flat first surface |
//! | `\|X\| > 1` | meniscus |
//!
//! The achromat is the thin-lens achromatic doublet — `φ₁/V₁ + φ₂/V₂ = 0` with
//! `φ₁ + φ₂ = 1/f` — whose three curvatures are then scaled, keeping the cement
//! interface's share of the bending, until the thickened stack has the target
//! focal length. What is left of the chromatic split is the residual the cement
//! leaves, and it is an order of magnitude smaller than a singlet's.
//!
//! Everything is in millimetres and degrees, the workspace's units.

use taffeta_core::material::{Abbe, Material, MaterialLibrary, lines};
use taffeta_core::nalgebra::Matrix2;
use taffeta_core::types::Vec3;
use taffeta_seq::SequentialSystem;
use taffeta_seq::abcd::{free_space, refracting_surface};
use taffeta_seq::builder::{Row, SystemBuilder};

use crate::error::{Error, Result};

/// The fraction of the focal length a builder gives each element when the
/// caller does not set a thickness.
const DEFAULT_THICKNESS_FRACTION: f64 = 0.04;

/// How close to the target a solved focal length has to land, relatively.
const FOCAL_LENGTH_TOLERANCE: f64 = 1e-10;

/// A singlet: one element, from focal length, bending, glass and thickness.
#[derive(Debug, Clone, PartialEq)]
pub struct SingletSpec {
    /// Focal length in mm; positive converges.
    pub focal_length_mm: f64,
    /// Coddington shape factor `(c₁ + c₂) / (c₁ − c₂)`.
    pub bending: f64,
    /// Catalogue name of the glass.
    pub glass: String,
    /// Centre thickness in mm.
    pub center_thickness_mm: f64,
    /// Clear semi-diameter in mm; `None` leaves the surfaces unbounded.
    pub semi_diameter_mm: Option<f64>,
    /// Whether to append an image plane at the paraxial focus.
    pub image_plane: bool,
}

impl SingletSpec {
    /// A singlet of `focal_length_mm` in `glass`: equiconvex, a centre
    /// thickness of 4 % of the focal length, and an image plane at the focus.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] when the focal length is zero or not finite.
    pub fn new(focal_length_mm: f64, glass: impl Into<String>) -> Result<Self> {
        if !(focal_length_mm.is_finite() && focal_length_mm != 0.0) {
            return Err(Error::InvalidParameter(format!(
                "a singlet needs a non-zero finite focal length, got {focal_length_mm}"
            )));
        }
        Ok(Self {
            focal_length_mm,
            bending: 0.0,
            glass: glass.into(),
            center_thickness_mm: DEFAULT_THICKNESS_FRACTION * focal_length_mm.abs(),
            semi_diameter_mm: None,
            image_plane: true,
        })
    }

    /// Sets the bending shape factor.
    #[must_use]
    pub fn bending(mut self, bending: f64) -> Self {
        self.bending = bending;
        self
    }

    /// Sets the centre thickness in mm.
    #[must_use]
    pub fn thickness_mm(mut self, center_thickness_mm: f64) -> Self {
        self.center_thickness_mm = center_thickness_mm;
        self
    }

    /// Sets the clear semi-diameter in mm.
    #[must_use]
    pub fn semi_diameter_mm(mut self, semi_diameter_mm: f64) -> Self {
        self.semi_diameter_mm = Some(semi_diameter_mm);
        self
    }

    /// Leaves the image plane to the caller.
    #[must_use]
    pub fn without_image_plane(mut self) -> Self {
        self.image_plane = false;
        self
    }

    /// The clear semi-diameter, when the spec pins one.
    #[must_use]
    pub fn semi_diameter(&self) -> Option<f64> {
        self.semi_diameter_mm
    }

    /// The trial design at unit curvature scale: `(curvature, gap after, index
    /// after)` per surface.
    ///
    /// The two curvatures are the thin-lens pair for this bending, so scaling
    /// both by one factor keeps the bending and moves the power.
    fn trial(&self, n: f64) -> impl Fn(f64) -> Vec<Trial> + '_ {
        move |scale| {
            vec![
                (scale * self.front_curvature(n), self.center_thickness_mm, n),
                (scale * self.back_curvature(n), 0.0, 1.0),
            ]
        }
    }

    /// The front curvature of the thin lens, `Φ/(2(n−1))·(X+1)`.
    fn front_curvature(&self, n: f64) -> f64 {
        let half = 1.0 / (2.0 * self.focal_length_mm * (n - 1.0));
        (self.bending + 1.0) * half
    }

    /// The back curvature of the thin lens, `Φ/(2(n−1))·(X−1)`.
    fn back_curvature(&self, n: f64) -> f64 {
        let half = 1.0 / (2.0 * self.focal_length_mm * (n - 1.0));
        (self.bending - 1.0) * half
    }
}

/// The radii a [`SingletSpec`] solves to.
#[derive(Debug, Clone, PartialEq)]
pub struct Singlet {
    /// The spec it was solved for.
    pub spec: SingletSpec,
    /// Front radius in mm (infinite for a flat face).
    pub front_radius_mm: f64,
    /// Back radius in mm (infinite for a flat face).
    pub back_radius_mm: f64,
    /// Distance in mm from the back vertex to the paraxial focus.
    pub back_focal_distance_mm: f64,
}

impl Singlet {
    /// Solves a spec into radii and a back focal distance.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] for a zero thickness, a focal length or
    /// bending that has no solution, or a semi-diameter that leaves no edge
    /// thickness; [`Error::UnknownGlass`] for a glass the catalogue does not
    /// hold.
    pub fn design(spec: &SingletSpec, catalogue: &MaterialLibrary) -> Result<Self> {
        if !(spec.focal_length_mm.is_finite() && spec.focal_length_mm != 0.0) {
            return Err(Error::InvalidParameter(format!(
                "a singlet needs a non-zero finite focal length, got {}",
                spec.focal_length_mm
            )));
        }
        if !(spec.center_thickness_mm.is_finite() && spec.center_thickness_mm > 0.0) {
            return Err(Error::InvalidParameter(format!(
                "a singlet needs a positive centre thickness, got {}",
                spec.center_thickness_mm
            )));
        }
        if !spec.bending.is_finite() {
            return Err(Error::InvalidParameter(
                "a singlet's bending must be finite".to_string(),
            ));
        }
        let n = index_at(catalogue, &spec.glass, lines::D)?;
        if (n - 1.0).abs() < 1e-12 {
            return Err(Error::InvalidParameter(format!(
                "the glass `{}` has index 1, so a single element cannot have power",
                spec.glass
            )));
        }
        let trial = spec.trial(n);
        let scale = solve_scale(&trial, spec.focal_length_mm)?;
        let front = scale * spec.front_curvature(n);
        let back = scale * spec.back_curvature(n);
        let back_focal_distance_mm = back_focal_distance(&[(front, spec.center_thickness_mm, n), (back, 0.0, 1.0)]);
        let singlet = Self {
            spec: spec.clone(),
            front_radius_mm: radius_of(front),
            back_radius_mm: radius_of(back),
            back_focal_distance_mm,
        };
        singlet.check_edge_thickness()?;
        Ok(singlet)
    }

    /// Builds the sequential system: the two glass surfaces and, unless the spec
    /// asks otherwise or the focus is virtual, an image plane at the paraxial
    /// focus.
    ///
    /// # Errors
    /// As [`Singlet::design`], plus the builder's own row errors.
    pub fn build(&self, catalogue: &MaterialLibrary) -> Result<SequentialSystem> {
        let spec = &self.spec;
        let system = SystemBuilder::new()
            .row(row_of(
                self.front_radius_mm,
                spec.center_thickness_mm,
                &spec.glass,
                spec.semi_diameter(),
            ))
            .row(row_of(self.back_radius_mm, 0.0, "air", spec.semi_diameter()))
            .build(catalogue)?;
        if spec.image_plane && self.back_focal_distance_mm > 0.0 {
            Ok(system.with_image_plane(self.back_focal_distance_mm, spec.semi_diameter())?)
        } else {
            // A diverging singlet's focus is virtual: it lies in front of the
            // lens, so there is no plane behind it to put the image on.
            Ok(system)
        }
    }

    /// Refuses a semi-diameter that would leave no edge thickness.
    fn check_edge_thickness(&self) -> Result<()> {
        let Some(semi_diameter_mm) = self.spec.semi_diameter() else {
            return Ok(());
        };
        let edge = self.spec.center_thickness_mm
            - sag_magnitude(self.front_radius_mm, semi_diameter_mm).unwrap_or(f64::INFINITY)
            - sag_magnitude(self.back_radius_mm, semi_diameter_mm).unwrap_or(f64::INFINITY);
        if edge.is_nan() || edge <= 0.0 {
            return Err(Error::InvalidParameter(format!(
                "a semi-diameter of {semi_diameter_mm} mm leaves an edge thickness of {edge} mm on \
                 a centre thickness of {} mm",
                self.spec.center_thickness_mm
            )));
        }
        Ok(())
    }
}

/// A cemented achromatic doublet: a crown and a flint, from focal length and
/// glass pair.
#[derive(Debug, Clone, PartialEq)]
pub struct AchromatSpec {
    /// Focal length in mm; positive converges.
    pub focal_length_mm: f64,
    /// Catalogue name of the crown, the first element.
    pub crown: String,
    /// Catalogue name of the flint, the second element.
    pub flint: String,
    /// Crown centre thickness in mm.
    pub crown_thickness_mm: f64,
    /// Flint centre thickness in mm.
    pub flint_thickness_mm: f64,
    /// Clear semi-diameter in mm; `None` leaves the surfaces unbounded.
    pub semi_diameter_mm: Option<f64>,
    /// Whether to append an image plane at the paraxial focus.
    pub image_plane: bool,
}

impl AchromatSpec {
    /// A doublet of `focal_length_mm` from a crown and a flint, each 4 % of the
    /// focal length thick, with an image plane at the focus.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] when the focal length is zero or not finite.
    pub fn new(focal_length_mm: f64, crown: impl Into<String>, flint: impl Into<String>) -> Result<Self> {
        if !(focal_length_mm.is_finite() && focal_length_mm != 0.0) {
            return Err(Error::InvalidParameter(format!(
                "an achromat needs a non-zero finite focal length, got {focal_length_mm}"
            )));
        }
        let thickness = DEFAULT_THICKNESS_FRACTION * focal_length_mm.abs();
        Ok(Self {
            focal_length_mm,
            crown: crown.into(),
            flint: flint.into(),
            crown_thickness_mm: thickness,
            flint_thickness_mm: thickness,
            semi_diameter_mm: None,
            image_plane: true,
        })
    }

    /// Sets the clear semi-diameter in mm.
    #[must_use]
    pub fn semi_diameter_mm(mut self, semi_diameter_mm: f64) -> Self {
        self.semi_diameter_mm = Some(semi_diameter_mm);
        self
    }

    /// Sets both centre thicknesses in mm.
    #[must_use]
    pub fn thicknesses_mm(mut self, crown_thickness_mm: f64, flint_thickness_mm: f64) -> Self {
        self.crown_thickness_mm = crown_thickness_mm;
        self.flint_thickness_mm = flint_thickness_mm;
        self
    }

    /// Leaves the image plane to the caller.
    #[must_use]
    pub fn without_image_plane(mut self) -> Self {
        self.image_plane = false;
        self
    }

    /// The clear semi-diameter, when the spec pins one.
    #[must_use]
    pub fn semi_diameter(&self) -> Option<f64> {
        self.semi_diameter_mm
    }
}

/// The radii an [`AchromatSpec`] solves to.
#[derive(Debug, Clone, PartialEq)]
pub struct Achromat {
    /// The spec it was solved for.
    pub spec: AchromatSpec,
    /// The three radii in mm, infinite for a flat face.
    pub radii_mm: [f64; 3],
    /// Distance in mm from the last vertex to the paraxial focus.
    pub back_focal_distance_mm: f64,
    /// The two glasses' Abbe numbers at the `d` line.
    pub abbe_numbers: [f64; 2],
}

impl Achromat {
    /// Solves a spec into radii and a back focal distance.
    ///
    /// The crown is left equiconvex — the cement curvature is the crown's front
    /// curvature mirrored — which is the canonical cemented doublet.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] for a non-positive thickness, two glasses with
    /// the same Abbe number (no achromatic split), a glass with no dispersion, a
    /// zero index step at the cement, or a focal length the thickened stack
    /// cannot reach; [`Error::UnknownGlass`] for a glass the catalogue does not
    /// hold.
    pub fn design(spec: &AchromatSpec, catalogue: &MaterialLibrary) -> Result<Self> {
        if !(spec.focal_length_mm.is_finite() && spec.focal_length_mm != 0.0) {
            return Err(Error::InvalidParameter(format!(
                "an achromat needs a non-zero finite focal length, got {}",
                spec.focal_length_mm
            )));
        }
        for (name, thickness) in [("crown", spec.crown_thickness_mm), ("flint", spec.flint_thickness_mm)] {
            if !(thickness.is_finite() && thickness > 0.0) {
                return Err(Error::InvalidParameter(format!(
                    "the {name} of an achromat needs a positive centre thickness, got {thickness}"
                )));
            }
        }
        let n1 = index_at(catalogue, &spec.crown, lines::D)?;
        let n2 = index_at(catalogue, &spec.flint, lines::D)?;
        let v1 = abbe_number(catalogue, &spec.crown)?;
        let v2 = abbe_number(catalogue, &spec.flint)?;
        if (v1 - v2).abs() < 1e-9 {
            return Err(Error::InvalidParameter(format!(
                "`{}` (V = {v1}) and `{}` (V = {v2}) have the same Abbe number, so a cemented pair \
                 cannot be achromatic",
                spec.crown, spec.flint
            )));
        }
        let power = 1.0 / spec.focal_length_mm;
        // The thin-lens achromat: φ₁/V₁ + φ₂/V₂ = 0 with φ₁ + φ₂ = Φ.
        let phi1 = power * v1 / (v1 - v2);
        let phi2 = -power * v2 / (v1 - v2);
        // Each element's power is taken against air: the crown's step is
        // `n1 − 1` and the flint's `n2 − 1`. That is what lets a pair whose two
        // indices nearly coincide be cemented — N-SK16 against F2 (the
        // published Cooke triplet's SK16 crown is modelled with the current
        // N-SK16 preset), the pair the Cooke triplet has to separate for
        // exactly that reason.
        let crown_step = n1 - 1.0;
        let flint_step = n2 - 1.0;
        if crown_step.abs() < 1e-12 || flint_step.abs() < 1e-12 {
            return Err(Error::InvalidParameter(format!(
                "`{}` (n = {n1}) and `{}` (n = {n2}) cannot form a doublet: a glass has index 1",
                spec.crown, spec.flint
            )));
        }
        // The cement curvature is the crown's front curvature mirrored, so the
        // crown comes out equiconvex.
        let cement = -0.5 * phi1 / crown_step;
        let front = -cement;
        let back = cement - phi2 / flint_step;

        let trial = move |scale: f64| {
            vec![
                (scale * front, spec.crown_thickness_mm, n1),
                (scale * cement, spec.flint_thickness_mm, n2),
                (scale * back, 0.0, 1.0),
            ]
        };
        let scale = solve_scale(&trial, spec.focal_length_mm)?;
        let (r1, r2, r3) = (scale * front, scale * cement, scale * back);
        let back_focal_distance_mm = back_focal_distance(&[
            (r1, spec.crown_thickness_mm, n1),
            (r2, spec.flint_thickness_mm, n2),
            (r3, 0.0, 1.0),
        ]);
        let achromat = Self {
            spec: spec.clone(),
            radii_mm: [radius_of(r1), radius_of(r2), radius_of(r3)],
            back_focal_distance_mm,
            abbe_numbers: [v1, v2],
        };
        achromat.check_edge_thickness()?;
        Ok(achromat)
    }

    /// Builds the sequential system: the crown, the flint and, unless the spec
    /// asks otherwise, an image plane at the paraxial focus.
    ///
    /// # Errors
    /// As [`Achromat::design`], plus the builder's own row errors.
    pub fn build(&self, catalogue: &MaterialLibrary) -> Result<SequentialSystem> {
        let spec = &self.spec;
        let system = SystemBuilder::new()
            .row(row_of(
                self.radii_mm[0],
                spec.crown_thickness_mm,
                &spec.crown,
                spec.semi_diameter(),
            ))
            .row(row_of(
                self.radii_mm[1],
                spec.flint_thickness_mm,
                &spec.flint,
                spec.semi_diameter(),
            ))
            .row(row_of(self.radii_mm[2], 0.0, "air", spec.semi_diameter()))
            .build(catalogue)?;
        if spec.image_plane && self.back_focal_distance_mm > 0.0 {
            Ok(system.with_image_plane(self.back_focal_distance_mm, spec.semi_diameter())?)
        } else {
            // A diverging doublet's focus is virtual: it lies in front of the
            // crown, so there is no plane behind the flint to put the image on.
            Ok(system)
        }
    }

    /// Refuses a semi-diameter that would leave an element with no edge
    /// thickness.
    fn check_edge_thickness(&self) -> Result<()> {
        let Some(semi_diameter_mm) = self.spec.semi_diameter() else {
            return Ok(());
        };
        let [r1, r2, r3] = self.radii_mm;
        for (name, thickness, front, back) in [
            ("crown", self.spec.crown_thickness_mm, r1, r2),
            ("flint", self.spec.flint_thickness_mm, r2, r3),
        ] {
            let edge = thickness
                - sag_magnitude(front, semi_diameter_mm).unwrap_or(f64::INFINITY)
                - sag_magnitude(back, semi_diameter_mm).unwrap_or(f64::INFINITY);
            if edge.is_nan() || edge <= 0.0 {
                return Err(Error::InvalidParameter(format!(
                    "a semi-diameter of {semi_diameter_mm} mm leaves the {name} an edge thickness \
                     of {edge} mm on a centre thickness of {thickness} mm"
                )));
            }
        }
        Ok(())
    }
}

/// An air‑spaced achromatic doublet: a crown and a flint separated by an air gap,
/// from focal length and glass pair.
#[derive(Debug, Clone, PartialEq)]
pub struct AirSpacedDoubletSpec {
    /// Focal length in mm; positive converges.
    pub focal_length_mm: f64,
    /// Catalogue name of the crown, the first element.
    pub crown: String,
    /// Catalogue name of the flint, the second element.
    pub flint: String,
    /// Crown centre thickness in mm.
    pub crown_thickness_mm: f64,
    /// Flint centre thickness in mm.
    pub flint_thickness_mm: f64,
    /// Air gap between the elements in mm.
    pub air_gap_mm: f64,
    /// Clear semi‑diameter in mm; `None` leaves the surfaces unbounded.
    pub semi_diameter_mm: Option<f64>,
    /// Whether to append an image plane at the paraxial focus.
    pub image_plane: bool,
}

impl AirSpacedDoubletSpec {
    /// An air‑spaced doublet of `focal_length_mm` from a crown and a flint, each
    /// element 4 % of the focal length thick and the gap 2 %, with an image plane.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] when the focal length is zero or not finite.
    pub fn new(focal_length_mm: f64, crown: impl Into<String>, flint: impl Into<String>) -> Result<Self> {
        if !(focal_length_mm.is_finite() && focal_length_mm != 0.0) {
            return Err(Error::InvalidParameter(format!(
                "an air-spaced doublet needs a non-zero finite focal length, got {focal_length_mm}"
            )));
        }
        let thickness = DEFAULT_THICKNESS_FRACTION * focal_length_mm.abs();
        Ok(Self {
            focal_length_mm,
            crown: crown.into(),
            flint: flint.into(),
            crown_thickness_mm: thickness,
            flint_thickness_mm: thickness,
            air_gap_mm: 0.02 * focal_length_mm.abs(),
            semi_diameter_mm: None,
            image_plane: true,
        })
    }

    /// Sets the clear semi‑diameter in mm.
    #[must_use]
    pub fn semi_diameter_mm(mut self, semi_diameter_mm: f64) -> Self {
        self.semi_diameter_mm = Some(semi_diameter_mm);
        self
    }

    /// Sets both centre thicknesses in mm.
    #[must_use]
    pub fn thicknesses_mm(mut self, crown_thickness_mm: f64, flint_thickness_mm: f64) -> Self {
        self.crown_thickness_mm = crown_thickness_mm;
        self.flint_thickness_mm = flint_thickness_mm;
        self
    }

    /// Sets the air gap between the elements in mm.
    #[must_use]
    pub fn gap_mm(mut self, air_gap_mm: f64) -> Self {
        self.air_gap_mm = air_gap_mm;
        self
    }

    /// Leaves the image plane to the caller.
    #[must_use]
    pub fn without_image_plane(mut self) -> Self {
        self.image_plane = false;
        self
    }

    /// The clear semi‑diameter, when the spec pins one.
    #[must_use]
    pub fn semi_diameter(&self) -> Option<f64> {
        self.semi_diameter_mm
    }
}

/// The radii an [`AirSpacedDoubletSpec`] solves to.
#[derive(Debug, Clone, PartialEq)]
pub struct AirSpacedDoublet {
    /// The spec it was solved for.
    pub spec: AirSpacedDoubletSpec,
    /// The four radii in mm, infinite for a flat face (crown front/back, flint front/back).
    pub radii_mm: [f64; 4],
    /// Distance in mm from the flint's back vertex to the paraxial focus.
    pub back_focal_distance_mm: f64,
    /// The two glasses' Abbe numbers at the `d` line.
    pub abbe_numbers: [f64; 2],
}

impl AirSpacedDoublet {
    /// Solves a spec into radii and a back focal distance.
    ///
    /// Both elements start equiconvex (the flint, with negative power, therefore
    /// biconcave) with the thin‑lens achromatic power split `φ₁/V₁ + φ₂/V₂ = 0`, then
    /// all four curvatures are scaled together, keeping both bendings, until the
    /// thickened stack — air gap included — has the target focal length. As with the
    /// cemented achromat, the uniform scale is not exactly achromatic once the
    /// elements are thick and separated; the residual is the same order.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] for a non‑positive thickness or gap, equal Abbe
    /// numbers, no dispersion, a zero index step, or no solution;
    /// [`Error::UnknownGlass`] for a glass the catalogue does not hold.
    pub fn design(spec: &AirSpacedDoubletSpec, catalogue: &MaterialLibrary) -> Result<Self> {
        if !(spec.focal_length_mm.is_finite() && spec.focal_length_mm != 0.0) {
            return Err(Error::InvalidParameter(format!(
                "an air-spaced doublet needs a non-zero finite focal length, got {}",
                spec.focal_length_mm
            )));
        }
        for (name, thickness) in [("crown", spec.crown_thickness_mm), ("flint", spec.flint_thickness_mm)] {
            if !(thickness.is_finite() && thickness > 0.0) {
                return Err(Error::InvalidParameter(format!(
                    "the {name} of an air-spaced doublet needs a positive centre thickness, got {thickness}"
                )));
            }
        }
        if !(spec.air_gap_mm.is_finite() && spec.air_gap_mm > 0.0) {
            return Err(Error::InvalidParameter(format!(
                "an air-spaced doublet needs a positive air gap, got {} mm",
                spec.air_gap_mm
            )));
        }
        let n1 = index_at(catalogue, &spec.crown, lines::D)?;
        let n2 = index_at(catalogue, &spec.flint, lines::D)?;
        let v1 = abbe_number(catalogue, &spec.crown)?;
        let v2 = abbe_number(catalogue, &spec.flint)?;
        if (v1 - v2).abs() < 1e-9 {
            return Err(Error::InvalidParameter(format!(
                "`{}` (V = {v1}) and `{}` (V = {v2}) have the same Abbe number, so an air-spaced pair \
                 cannot be achromatic",
                spec.crown, spec.flint
            )));
        }
        let power = 1.0 / spec.focal_length_mm;
        let phi1 = power * v1 / (v1 - v2);
        let phi2 = -power * v2 / (v1 - v2);
        if (n1 - 1.0).abs() < 1e-12 || (n2 - 1.0).abs() < 1e-12 {
            return Err(Error::InvalidParameter(
                "a glass has index 1, so an air-spaced element cannot have power".to_string(),
            ));
        }
        // Equiconvex elements: front curvature +φ/(2(n−1)), back its negative.
        let (c1, c2) = (0.5 * phi1 / (n1 - 1.0), -0.5 * phi1 / (n1 - 1.0));
        let (c3, c4) = (0.5 * phi2 / (n2 - 1.0), -0.5 * phi2 / (n2 - 1.0));
        let trial = move |scale: f64| {
            vec![
                (scale * c1, spec.crown_thickness_mm, n1),
                (scale * c2, spec.air_gap_mm, 1.0),
                (scale * c3, spec.flint_thickness_mm, n2),
                (scale * c4, 0.0, 1.0),
            ]
        };
        let scale = solve_scale(&trial, spec.focal_length_mm)?;
        let radii = [
            radius_of(scale * c1),
            radius_of(scale * c2),
            radius_of(scale * c3),
            radius_of(scale * c4),
        ];
        let back_focal_distance_mm = back_focal_distance(&[
            (scale * c1, spec.crown_thickness_mm, n1),
            (scale * c2, spec.air_gap_mm, 1.0),
            (scale * c3, spec.flint_thickness_mm, n2),
            (scale * c4, 0.0, 1.0),
        ]);
        let doublet = Self {
            spec: spec.clone(),
            radii_mm: radii,
            back_focal_distance_mm,
            abbe_numbers: [v1, v2],
        };
        doublet.check_edge_thickness()?;
        Ok(doublet)
    }

    /// Builds the sequential system: crown, air gap, flint and, unless the spec
    /// asks otherwise, an image plane at the paraxial focus.
    ///
    /// # Errors
    /// As [`AirSpacedDoublet::design`], plus the builder's own row errors.
    pub fn build(&self, catalogue: &MaterialLibrary) -> Result<SequentialSystem> {
        let spec = &self.spec;
        let semi = spec.semi_diameter();
        let system = SystemBuilder::new()
            .row(row_of(self.radii_mm[0], spec.crown_thickness_mm, &spec.crown, semi))
            .row(row_of(self.radii_mm[1], spec.air_gap_mm, "air", semi))
            .row(row_of(self.radii_mm[2], spec.flint_thickness_mm, &spec.flint, semi))
            .row(row_of(self.radii_mm[3], 0.0, "air", semi))
            .build(catalogue)?;
        if spec.image_plane && self.back_focal_distance_mm > 0.0 {
            Ok(system.with_image_plane(self.back_focal_distance_mm, semi)?)
        } else {
            Ok(system)
        }
    }

    /// Refuses a semi‑diameter that would leave either element edgeless.
    fn check_edge_thickness(&self) -> Result<()> {
        let Some(semi_diameter_mm) = self.spec.semi_diameter() else {
            return Ok(());
        };
        for (name, thickness, front, back) in [
            (
                "crown",
                self.spec.crown_thickness_mm,
                self.radii_mm[0],
                self.radii_mm[1],
            ),
            (
                "flint",
                self.spec.flint_thickness_mm,
                self.radii_mm[2],
                self.radii_mm[3],
            ),
        ] {
            let edge = thickness
                - sag_magnitude(front, semi_diameter_mm).unwrap_or(f64::INFINITY)
                - sag_magnitude(back, semi_diameter_mm).unwrap_or(f64::INFINITY);
            if edge.is_nan() || edge <= 0.0 {
                return Err(Error::InvalidParameter(format!(
                    "a semi-diameter of {semi_diameter_mm} mm leaves the {name} an edge thickness \
                     of {edge} mm on a centre thickness of {thickness} mm"
                )));
            }
        }
        Ok(())
    }
}

/// How an apochromat's three elements are coupled to each other.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ApochromatCoupling {
    /// Separate elements with air gaps: every surface is independent.
    #[default]
    AirSpaced,
    /// Elements cemented (glued) face to face: neighbouring elements share one
    /// interface surface, so the stack has four surfaces, not six.
    Cemented,
    /// Separate elements with the gaps filled with coupling oil of
    /// [`ApochromatSpec::oil_index`]: optically the interfaces into the oil carry
    /// power, mechanically the elements stay apart (the fluorite‑triplet form,
    /// where cementing fights thermal‑expansion mismatch).
    OilCoupled,
}

/// An apochromatic triplet: three elements — air‑spaced, oil‑coupled or cemented,
/// see [`ApochromatCoupling`] — whose thin‑lens powers bring the `g`, `F` and `C`
/// foci together, from focal length and three glasses.
///
/// The power split solves, per glass `i` with Abbe number `Vᵢ` and relative partial
/// dispersion `Pᵢ = P_{g,F}`:
///
/// ```text
/// Σφᵢ = Φ,   Σφᵢ/Vᵢ = 0,   Σφᵢ·Pᵢ/Vᵢ = 0
/// ```
///
/// The third equation is the apochromatic one, and it has a sane solution only when
/// the three glasses' `(1/V, P/V)` points are not collinear — normal glasses lie on
/// one glass line and give absurd powers (tens of times the total), so at least one
/// glass must be of anomalous partial dispersion (S‑FPL53, CaF₂, N‑FK51A class).
/// [`Apochromat::design`] refuses a split whose largest power exceeds ten times the
/// total power rather than solving thick radii nobody could make.
#[derive(Debug, Clone, PartialEq)]
pub struct ApochromatSpec {
    /// Focal length in mm; positive converges.
    pub focal_length_mm: f64,
    /// Catalogue names of the three glasses, in order along the axis.
    pub glasses: [String; 3],
    /// Centre thicknesses in mm, per element.
    pub thicknesses_mm: [f64; 3],
    /// Air gap between consecutive elements in mm (both gaps equal); ignored when
    /// cemented. For oil‑coupled elements this is the oil layer thickness.
    pub air_gap_mm: f64,
    /// How the elements are coupled.
    pub coupling: ApochromatCoupling,
    /// Index of the coupling oil, for [`ApochromatCoupling::OilCoupled`]; modelled
    /// as dispersionless. The default 1.515 is a typical coupling‑oil index.
    pub oil_index: f64,
    /// Clear semi‑diameter in mm; `None` leaves the surfaces unbounded.
    pub semi_diameter_mm: Option<f64>,
    /// Whether to append an image plane at the paraxial focus.
    pub image_plane: bool,
}

impl ApochromatSpec {
    /// An air‑spaced apochromat of `focal_length_mm` from `glasses`, each element
    /// 4 % of the focal length thick and the gaps 2 %, with an image plane.
    /// Use [`ApochromatSpec::coupling`] for the cemented and oil‑coupled forms.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] when the focal length is zero or not finite.
    pub fn new(focal_length_mm: f64, glasses: [&str; 3]) -> Result<Self> {
        if !(focal_length_mm.is_finite() && focal_length_mm != 0.0) {
            return Err(Error::InvalidParameter(format!(
                "an apochromat needs a non-zero finite focal length, got {focal_length_mm}"
            )));
        }
        let thickness = DEFAULT_THICKNESS_FRACTION * focal_length_mm.abs();
        Ok(Self {
            focal_length_mm,
            glasses: [glasses[0].to_string(), glasses[1].to_string(), glasses[2].to_string()],
            thicknesses_mm: [thickness, thickness, thickness],
            air_gap_mm: 0.02 * focal_length_mm.abs(),
            coupling: ApochromatCoupling::AirSpaced,
            oil_index: 1.515,
            semi_diameter_mm: None,
            image_plane: true,
        })
    }

    /// Sets how the elements are coupled (air‑spaced, cemented or oil‑coupled).
    #[must_use]
    pub fn coupling(mut self, coupling: ApochromatCoupling) -> Self {
        self.coupling = coupling;
        self
    }

    /// Sets the coupling‑oil index for [`ApochromatCoupling::OilCoupled`].
    #[must_use]
    pub fn oil_index(mut self, oil_index: f64) -> Self {
        self.oil_index = oil_index;
        self
    }

    /// Sets the three centre thicknesses in mm.
    #[must_use]
    pub fn thicknesses(mut self, thicknesses_mm: [f64; 3]) -> Self {
        self.thicknesses_mm = thicknesses_mm;
        self
    }

    /// Sets the air gap between consecutive elements in mm.
    #[must_use]
    pub fn gap_mm(mut self, air_gap_mm: f64) -> Self {
        self.air_gap_mm = air_gap_mm;
        self
    }

    /// Sets the clear semi‑diameter in mm.
    #[must_use]
    pub fn semi_diameter_mm(mut self, semi_diameter_mm: f64) -> Self {
        self.semi_diameter_mm = Some(semi_diameter_mm);
        self
    }

    /// Leaves the image plane to the caller.
    #[must_use]
    pub fn without_image_plane(mut self) -> Self {
        self.image_plane = false;
        self
    }

    /// The clear semi‑diameter, when the spec pins one.
    #[must_use]
    pub fn semi_diameter(&self) -> Option<f64> {
        self.semi_diameter_mm
    }
}

/// The radii an [`ApochromatSpec`] solves to.
#[derive(Debug, Clone, PartialEq)]
pub struct Apochromat {
    /// The spec it was solved for.
    pub spec: ApochromatSpec,
    /// The radii in mm, infinite for a flat face: six for air‑spaced/oil‑coupled
    /// (two per element), four for cemented (the two outer faces and the two
    /// shared cement interfaces).
    pub radii_mm: Vec<f64>,
    /// Distance in mm from the last vertex to the paraxial focus.
    pub back_focal_distance_mm: f64,
    /// The thin‑lens powers the split solved for, in 1/mm.
    pub powers: [f64; 3],
    /// The three glasses' Abbe numbers at the `d` line.
    pub abbe_numbers: [f64; 3],
    /// The three glasses' relative partial dispersions `P_{g,F}`.
    pub partial_dispersions: [f64; 3],
}

impl Apochromat {
    /// Solves a spec into radii and a back focal distance.
    ///
    /// Each element starts equiconvex (a negative‑power element therefore
    /// biconcave) at its solved thin‑lens power. Then the thick stack is re‑solved
    /// by Newton iteration on the paraxial matrix — the `d`‑line power on target,
    /// the `g`/`F` and `F`/`C` powers equal — with three free curvatures: each
    /// element's curvature pair scaled by its own factor when air‑spaced or
    /// oil‑coupled, or the two outer faces and the second cement interface when
    /// cemented (the first cement interface is held at the power‑preserving
    /// estimate, which fixes the cemented family's one spare degree of freedom).
    /// The finished stack is apochromatic to paraxial accuracy, not just to
    /// thin‑lens accuracy.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] for a non‑positive thickness or gap, a glass with
    /// no dispersion, a near‑collinear glass set (no sane apochromatic split), or no
    /// focal‑length solution; [`Error::UnknownGlass`] for a glass the catalogue does
    /// not hold.
    pub fn design(spec: &ApochromatSpec, catalogue: &MaterialLibrary) -> Result<Self> {
        if !(spec.focal_length_mm.is_finite() && spec.focal_length_mm != 0.0) {
            return Err(Error::InvalidParameter(format!(
                "an apochromat needs a non-zero finite focal length, got {}",
                spec.focal_length_mm
            )));
        }
        for (index, thickness) in spec.thicknesses_mm.iter().enumerate() {
            if !(*thickness > 0.0 && thickness.is_finite()) {
                return Err(Error::InvalidParameter(format!(
                    "element {} of an apochromat needs a positive centre thickness, got {thickness}",
                    index + 1
                )));
            }
        }
        if spec.coupling != ApochromatCoupling::Cemented && !(spec.air_gap_mm.is_finite() && spec.air_gap_mm > 0.0) {
            return Err(Error::InvalidParameter(format!(
                "an air-spaced or oil-coupled apochromat needs a positive gap, got {} mm",
                spec.air_gap_mm
            )));
        }
        if spec.coupling == ApochromatCoupling::OilCoupled && !(spec.oil_index.is_finite() && spec.oil_index > 1.0) {
            return Err(Error::InvalidParameter(format!(
                "an oil-coupled apochromat needs an oil index above 1, got {}",
                spec.oil_index
            )));
        }
        let mut indices = [0.0; 3];
        let mut abbe_numbers = [0.0; 3];
        let mut partial_dispersions = [0.0; 3];
        let mut materials: Vec<std::sync::Arc<dyn Material>> = Vec::with_capacity(3);
        for (index, name) in spec.glasses.iter().enumerate() {
            let material: std::sync::Arc<dyn Material> = catalogue.get(name).ok_or_else(|| Error::UnknownGlass {
                surface: 0,
                name: name.clone(),
                suggestion: catalogue.closest_name(name).map(str::to_string),
            })?;
            let abbe = Abbe::of(&*material);
            materials.push(material);
            indices[index] = abbe.n_d;
            abbe_numbers[index] = abbe.vd();
            partial_dispersions[index] = abbe.partial_dispersion_gf();
            if !abbe_numbers[index].is_finite() || abbe_numbers[index] <= 0.0 || !partial_dispersions[index].is_finite()
            {
                return Err(Error::InvalidParameter(format!(
                    "the glass `{name}` has no usable dispersion (V = {}, P = {}), so it cannot take \
                     part in an apochromatic split",
                    abbe_numbers[index], partial_dispersions[index]
                )));
            }
            if (indices[index] - 1.0).abs() < 1e-12 {
                return Err(Error::InvalidParameter(format!(
                    "the glass `{name}` has index 1, so its element cannot have power"
                )));
            }
        }
        let total = 1.0 / spec.focal_length_mm;
        let matrix = [
            [1.0, 1.0, 1.0],
            [1.0 / abbe_numbers[0], 1.0 / abbe_numbers[1], 1.0 / abbe_numbers[2]],
            [
                partial_dispersions[0] / abbe_numbers[0],
                partial_dispersions[1] / abbe_numbers[1],
                partial_dispersions[2] / abbe_numbers[2],
            ],
        ];
        let powers = solve_three(matrix, [total, 0.0, 0.0]).ok_or_else(|| {
            Error::InvalidParameter(
                "the three glasses are collinear in partial dispersion, so no apochromatic split exists; \
                 include an anomalous‑dispersion glass (S‑FPL53, CaF₂, N‑FK51A class)"
                    .to_string(),
            )
        })?;
        if powers.iter().any(|phi| phi.abs() > 10.0 * total.abs()) {
            return Err(Error::InvalidParameter(format!(
                "the apochromatic split of {:?} needs powers {powers:?} against a total of {total} 1/mm — \
                 the glasses are too nearly collinear in partial dispersion (normal glasses on one glass \
                 line); include an anomalous‑dispersion glass (S‑FPL53 class)",
                spec.glasses
            )));
        }
        // Equiconvex elements at their solved thin powers: front +φ/(2(n−1)), back
        // its negative. The thin split is then corrected on the thick stack by
        // Newton iteration (three unknowns, the same three paraxial conditions at
        // every coupling): a uniform scale would keep the thin proportions but not
        // the thick achromatism, because thickness and gaps couple the elements'
        // powers chromatically.
        let thicknesses = spec.thicknesses_mm;
        let gap = spec.air_gap_mm;
        let base_curvatures: [f64; 6] = std::array::from_fn(|slot| {
            let half = 0.5 * powers[slot / 2] / (indices[slot / 2] - 1.0);
            if slot % 2 == 0 { half } else { -half }
        });
        // Newton iteration on three free parameters driving the residuals
        // [Φ_d − Φ, Φ_g − Φ_F, Φ_F − Φ_C] to zero; `trial` builds the paraxial stack
        // for a parameter vector at one wavelength.
        let newton = |trial: &dyn Fn([f64; 3], f64) -> Vec<Trial>, mut params: [f64; 3]| -> Result<[f64; 3]> {
            let residuals = |params: [f64; 3]| -> [f64; 3] {
                let power = |wavelength_nm: f64| -c_element(&trial(params, wavelength_nm), 1.0);
                let (pd, pg, pf, pc) = (power(lines::D), power(lines::G), power(lines::F), power(lines::C));
                [pd - total, pg - pf, pf - pc]
            };
            for _ in 0..200 {
                let residual = residuals(params);
                if residual.iter().all(|value| value.abs() < 1e-13) {
                    break;
                }
                let mut jacobian = [[0.0; 3]; 3];
                for column in 0..3 {
                    let step = params[column].abs() * 1e-6 + 1e-9;
                    let mut perturbed = params;
                    perturbed[column] += step;
                    let shifted = residuals(perturbed);
                    for row in 0..3 {
                        jacobian[row][column] = (shifted[row] - residual[row]) / step;
                    }
                }
                let delta = solve_three(jacobian, residual).ok_or_else(|| {
                    Error::InvalidParameter(
                        "the apochromatic Newton solve is singular for these glasses, thicknesses and gaps".to_string(),
                    )
                })?;
                // Damped step: halve until the residual actually shrinks, so a
                // thick stack whose first Newton step overshoots still converges.
                let cost = |value: [f64; 3]| value.iter().map(|component| component * component).sum::<f64>();
                let current = cost(residual);
                let mut lambda = 1.0;
                let mut accepted = None;
                for _ in 0..20 {
                    let candidate: [f64; 3] = std::array::from_fn(|index| params[index] - lambda * delta[index]);
                    if candidate.iter().all(|component| component.is_finite()) && cost(residuals(candidate)) < current {
                        accepted = Some(candidate);
                        break;
                    }
                    lambda *= 0.5;
                }
                params = accepted.unwrap_or_else(|| std::array::from_fn(|index| params[index] - lambda * delta[index]));
            }
            let final_residual = residuals(params);
            if !final_residual.iter().all(|value| value.abs() < 1e-10) {
                return Err(Error::InvalidParameter(format!(
                    "the apochromatic solve did not converge for {:?} (residuals {final_residual:?} 1/mm)",
                    spec.glasses
                )));
            }
            Ok(params)
        };
        let (radii_mm, back_focal_distance_mm, powers) = match spec.coupling {
            ApochromatCoupling::AirSpaced | ApochromatCoupling::OilCoupled => {
                let gap_index = match spec.coupling {
                    ApochromatCoupling::OilCoupled => spec.oil_index,
                    _ => 1.0,
                };
                let trial_at = |scales: [f64; 3], wavelength_nm: f64| -> Vec<Trial> {
                    let at = |index: usize| materials[index].n(wavelength_nm);
                    vec![
                        (scales[0] * base_curvatures[0], thicknesses[0], at(0)),
                        (scales[0] * base_curvatures[1], gap, gap_index),
                        (scales[1] * base_curvatures[2], thicknesses[1], at(1)),
                        (scales[1] * base_curvatures[3], gap, gap_index),
                        (scales[2] * base_curvatures[4], thicknesses[2], at(2)),
                        (scales[2] * base_curvatures[5], 0.0, 1.0),
                    ]
                };
                let scales = newton(&trial_at, [1.0; 3])?;
                let curvatures: [f64; 6] = std::array::from_fn(|slot| scales[slot / 2] * base_curvatures[slot]);
                let powers = [powers[0] * scales[0], powers[1] * scales[1], powers[2] * scales[2]];
                let bfd = back_focal_distance(&trial_at(scales, lines::D));
                (curvatures.iter().map(|c| radius_of(*c)).collect(), bfd, powers)
            }
            ApochromatCoupling::Cemented => {
                // Shared interface preserving the two air-spaced surfaces' combined
                // thin power: (n_next − n_prev)·c = (1 − n_prev)·c_back + (n_next − 1)·c_front.
                // Equal indices make the interface powerless; the geometric mean wins.
                let shared = |back: f64, front: f64, n_prev: f64, n_next: f64| -> f64 {
                    let step = n_next - n_prev;
                    if step.abs() < 1e-12 {
                        0.5 * (back + front)
                    } else {
                        ((1.0 - n_prev) * back + (n_next - 1.0) * front) / step
                    }
                };
                let cement1 = shared(base_curvatures[1], base_curvatures[2], indices[0], indices[1]);
                let cement2 = shared(base_curvatures[3], base_curvatures[4], indices[1], indices[2]);
                // Free: outer front, second cement interface, outer back (c0, c2, c3);
                // the first cement interface stays at its power-preserving estimate.
                let trial_at = |free: [f64; 3], wavelength_nm: f64| -> Vec<Trial> {
                    let at = |index: usize| materials[index].n(wavelength_nm);
                    vec![
                        (free[0], thicknesses[0], at(0)),
                        (cement1, thicknesses[1], at(1)),
                        (free[1], thicknesses[2], at(2)),
                        (free[2], 0.0, 1.0),
                    ]
                };
                let free = newton(&trial_at, [base_curvatures[0], cement2, base_curvatures[5]])?;
                let bfd = back_focal_distance(&trial_at(free, lines::D));
                (
                    vec![
                        radius_of(free[0]),
                        radius_of(cement1),
                        radius_of(free[1]),
                        radius_of(free[2]),
                    ],
                    bfd,
                    powers,
                )
            }
        };
        let triplet = Self {
            spec: spec.clone(),
            radii_mm,
            back_focal_distance_mm,
            powers,
            abbe_numbers,
            partial_dispersions,
        };
        triplet.check_edge_thickness()?;
        Ok(triplet)
    }

    /// Builds the sequential system for the spec's coupling — gaps in air or oil,
    /// or the four cemented surfaces — and, unless the spec asks otherwise, an
    /// image plane at the paraxial focus.
    ///
    /// # Errors
    /// As [`Apochromat::design`], plus the builder's own row errors.
    pub fn build(&self, catalogue: &MaterialLibrary) -> Result<SequentialSystem> {
        let spec = &self.spec;
        let semi = spec.semi_diameter();
        let r = &self.radii_mm;
        let mut builder = SystemBuilder::new();
        match spec.coupling {
            ApochromatCoupling::Cemented => {
                builder = builder
                    .row(row_of(r[0], spec.thicknesses_mm[0], &spec.glasses[0], semi))
                    .row(row_of(r[1], spec.thicknesses_mm[1], &spec.glasses[1], semi))
                    .row(row_of(r[2], spec.thicknesses_mm[2], &spec.glasses[2], semi))
                    .row(row_of(r[3], 0.0, "air", semi));
            }
            ApochromatCoupling::AirSpaced | ApochromatCoupling::OilCoupled => {
                // The gap rows carry the coupling medium after the element: air is
                // the builder's default, oil is an explicit constant index.
                let gap_row = |radius_mm: f64| {
                    let mut row = row_of(radius_mm, spec.air_gap_mm, "air", semi);
                    if spec.coupling == ApochromatCoupling::OilCoupled {
                        row = row.index(spec.oil_index);
                    }
                    row
                };
                builder = builder
                    .row(row_of(r[0], spec.thicknesses_mm[0], &spec.glasses[0], semi))
                    .row(gap_row(r[1]))
                    .row(row_of(r[2], spec.thicknesses_mm[1], &spec.glasses[1], semi))
                    .row(gap_row(r[3]))
                    .row(row_of(r[4], spec.thicknesses_mm[2], &spec.glasses[2], semi))
                    .row(row_of(r[5], 0.0, "air", semi));
            }
        }
        let system = builder.build(catalogue)?;
        if spec.image_plane && self.back_focal_distance_mm > 0.0 {
            Ok(system.with_image_plane(self.back_focal_distance_mm, semi)?)
        } else {
            Ok(system)
        }
    }

    /// Refuses a semi‑diameter that would leave any element edgeless. Element
    /// surface pairs share an index when cemented.
    fn check_edge_thickness(&self) -> Result<()> {
        let Some(semi_diameter_mm) = self.spec.semi_diameter() else {
            return Ok(());
        };
        let pairs: [(usize, usize); 3] = match self.spec.coupling {
            ApochromatCoupling::Cemented => [(0, 1), (1, 2), (2, 3)],
            _ => [(0, 1), (2, 3), (4, 5)],
        };
        for (index, &(front, back)) in pairs.iter().enumerate() {
            let edge = self.spec.thicknesses_mm[index]
                - sag_magnitude(self.radii_mm[front], semi_diameter_mm).unwrap_or(f64::INFINITY)
                - sag_magnitude(self.radii_mm[back], semi_diameter_mm).unwrap_or(f64::INFINITY);
            if edge.is_nan() || edge <= 0.0 {
                return Err(Error::InvalidParameter(format!(
                    "a semi-diameter of {semi_diameter_mm} mm leaves element {} an edge thickness \
                     of {edge} mm on a centre thickness of {} mm",
                    index + 1,
                    self.spec.thicknesses_mm[index]
                )));
            }
        }
        Ok(())
    }
}

/// Solves a 3×3 linear system by Gaussian elimination with partial pivoting;
/// `None` when a pivot vanishes (a singular matrix).
fn solve_three(matrix: [[f64; 3]; 3], rhs: [f64; 3]) -> Option<[f64; 3]> {
    let mut a = matrix;
    let mut b = rhs;
    for column in 0..3 {
        let pivot = (column..3).max_by(|&i, &j| {
            a[i][column]
                .abs()
                .partial_cmp(&a[j][column].abs())
                .unwrap_or(core::cmp::Ordering::Equal)
        })?;
        if a[pivot][column].abs() < 1e-15 {
            return None;
        }
        a.swap(column, pivot);
        b.swap(column, pivot);
        for row in (column + 1)..3 {
            let factor = a[row][column] / a[column][column];
            for k in column..3 {
                a[row][k] -= factor * a[column][k];
            }
            b[row] -= factor * b[column];
        }
    }
    let mut x = [0.0; 3];
    for i in (0..3).rev() {
        let rest: f64 = (i + 1..3).map(|j| a[i][j] * x[j]).sum();
        x[i] = (b[i] - rest) / a[i][i];
    }
    if x.iter().all(|v| v.is_finite()) { Some(x) } else { None }
}

/// An aspheric singlet: a singlet whose front surface carries a conic constant and
/// even‑asphere terms, from focal length, bending, glass and thickness.
#[derive(Debug, Clone, PartialEq)]
pub struct AsphericSingletSpec {
    /// Focal length in mm; positive converges.
    pub focal_length_mm: f64,
    /// Coddington shape factor of the base (spherical) pair.
    pub bending: f64,
    /// Catalogue name of the glass.
    pub glass: String,
    /// Centre thickness in mm.
    pub center_thickness_mm: f64,
    /// Clear semi‑diameter in mm; `None` leaves the surfaces unbounded.
    pub semi_diameter_mm: Option<f64>,
    /// Whether to append an image plane at the paraxial focus.
    pub image_plane: bool,
    /// Conic constant of the front surface (0 = sphere).
    pub conic_constant: f64,
    /// Even‑asphere coefficients of the front surface, in the ordering of
    /// [`Row::even_asphere`]: the r² term first, so a pure r⁴ term is `[0.0, a4]`.
    pub even_coefficients: Vec<f64>,
}

impl AsphericSingletSpec {
    /// An aspheric singlet of `focal_length_mm` in `glass`: equiconvex base pair,
    /// spherical front surface, 4 % centre thickness, image plane at the focus.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] when the focal length is zero or not finite.
    pub fn new(focal_length_mm: f64, glass: impl Into<String>) -> Result<Self> {
        if !(focal_length_mm.is_finite() && focal_length_mm != 0.0) {
            return Err(Error::InvalidParameter(format!(
                "an aspheric singlet needs a non-zero finite focal length, got {focal_length_mm}"
            )));
        }
        Ok(Self {
            focal_length_mm,
            bending: 0.0,
            glass: glass.into(),
            center_thickness_mm: DEFAULT_THICKNESS_FRACTION * focal_length_mm.abs(),
            semi_diameter_mm: None,
            image_plane: true,
            conic_constant: 0.0,
            even_coefficients: Vec::new(),
        })
    }

    /// Sets the bending shape factor of the base pair.
    #[must_use]
    pub fn bending(mut self, bending: f64) -> Self {
        self.bending = bending;
        self
    }

    /// Sets the centre thickness in mm.
    #[must_use]
    pub fn thickness_mm(mut self, center_thickness_mm: f64) -> Self {
        self.center_thickness_mm = center_thickness_mm;
        self
    }

    /// Sets the clear semi‑diameter in mm.
    #[must_use]
    pub fn semi_diameter_mm(mut self, semi_diameter_mm: f64) -> Self {
        self.semi_diameter_mm = Some(semi_diameter_mm);
        self
    }

    /// Leaves the image plane to the caller.
    #[must_use]
    pub fn without_image_plane(mut self) -> Self {
        self.image_plane = false;
        self
    }

    /// Sets the front surface's conic constant.
    #[must_use]
    pub fn conic_constant(mut self, conic_constant: f64) -> Self {
        self.conic_constant = conic_constant;
        self
    }

    /// Sets the front surface's even‑asphere coefficients (r² first; see the field).
    #[must_use]
    pub fn even_coefficients(mut self, even_coefficients: impl Into<Vec<f64>>) -> Self {
        self.even_coefficients = even_coefficients.into();
        self
    }
}

/// The base radii an [`AsphericSingletSpec`] solves to.
#[derive(Debug, Clone, PartialEq)]
pub struct AsphericSinglet {
    /// The spec it was solved for.
    pub spec: AsphericSingletSpec,
    /// Front (base spherical) radius in mm, infinite for a flat face.
    pub front_radius_mm: f64,
    /// Back radius in mm, infinite for a flat face.
    pub back_radius_mm: f64,
    /// Distance in mm from the back vertex to the paraxial focus.
    pub back_focal_distance_mm: f64,
}

impl AsphericSinglet {
    /// Solves a spec into base radii and a back focal distance.
    ///
    /// The paraxial power is the base pair's — a conic or even‑asphere term does not
    /// change it — so the solve is the singlet's, and the aspheric terms are carried
    /// onto the front surface unchanged. With no conic or coefficients the result is
    /// exactly the corresponding [`Singlet`].
    ///
    /// # Errors
    /// The singlet generator's errors.
    pub fn design(spec: &AsphericSingletSpec, catalogue: &MaterialLibrary) -> Result<Self> {
        if !spec.conic_constant.is_finite() || spec.even_coefficients.iter().any(|c| !c.is_finite()) {
            return Err(Error::InvalidParameter(
                "an aspheric singlet's conic constant and coefficients must be finite".to_string(),
            ));
        }
        let base_spec = SingletSpec {
            focal_length_mm: spec.focal_length_mm,
            bending: spec.bending,
            glass: spec.glass.clone(),
            center_thickness_mm: spec.center_thickness_mm,
            semi_diameter_mm: spec.semi_diameter_mm,
            image_plane: spec.image_plane,
        };
        let base = Singlet::design(&base_spec, catalogue)?;
        let singlet = Self {
            spec: spec.clone(),
            front_radius_mm: base.front_radius_mm,
            back_radius_mm: base.back_radius_mm,
            back_focal_distance_mm: base.back_focal_distance_mm,
        };
        singlet.check_edge_thickness()?;
        Ok(singlet)
    }

    /// Builds the sequential system: the aspheric front surface, the spherical back
    /// surface and, unless the spec asks otherwise, an image plane at the focus.
    ///
    /// # Errors
    /// As [`AsphericSinglet::design`], plus the builder's own row errors.
    pub fn build(&self, catalogue: &MaterialLibrary) -> Result<SequentialSystem> {
        let spec = &self.spec;
        let semi = spec.semi_diameter_mm;
        let mut front = row_of(self.front_radius_mm, spec.center_thickness_mm, &spec.glass, semi);
        if spec.conic_constant != 0.0 {
            front = front.conic(spec.conic_constant);
        }
        if !spec.even_coefficients.is_empty() {
            front = front.even_asphere(spec.even_coefficients.clone());
        }
        let system = SystemBuilder::new()
            .row(front)
            .row(row_of(self.back_radius_mm, 0.0, "air", semi))
            .build(catalogue)?;
        if spec.image_plane && self.back_focal_distance_mm > 0.0 {
            Ok(system.with_image_plane(self.back_focal_distance_mm, semi)?)
        } else {
            Ok(system)
        }
    }

    /// Refuses a semi‑diameter that would leave no edge thickness, with the front
    /// sag taken on the aspheric surface itself.
    fn check_edge_thickness(&self) -> Result<()> {
        let Some(semi_diameter_mm) = self.spec.semi_diameter_mm else {
            return Ok(());
        };
        let front_sag = aspheric_sag(
            self.front_radius_mm,
            self.spec.conic_constant,
            &self.spec.even_coefficients,
            semi_diameter_mm,
        )
        .unwrap_or(f64::INFINITY);
        let edge = self.spec.center_thickness_mm
            - front_sag.abs()
            - sag_magnitude(self.back_radius_mm, semi_diameter_mm).unwrap_or(f64::INFINITY);
        if edge.is_nan() || edge <= 0.0 {
            return Err(Error::InvalidParameter(format!(
                "a semi-diameter of {semi_diameter_mm} mm leaves an edge thickness of {edge} mm on \
                 a centre thickness of {} mm",
                self.spec.center_thickness_mm
            )));
        }
        Ok(())
    }
}

/// The sag of a conic/even‑asphere front surface at `height_mm`; `None` when the
/// surface cannot reach that height.
fn aspheric_sag(radius_mm: f64, conic_constant: f64, coefficients: &[f64], height_mm: f64) -> Option<f64> {
    let curvature = if radius_mm.is_infinite() { 0.0 } else { 1.0 / radius_mm };
    let r2 = height_mm * height_mm;
    let discriminant = 1.0 - (1.0 + conic_constant) * curvature * curvature * r2;
    if discriminant < 0.0 {
        return None;
    }
    let conic_sag = if curvature == 0.0 {
        0.0
    } else {
        curvature * r2 / (1.0 + discriminant.sqrt())
    };
    let polynomial: f64 = coefficients
        .iter()
        .enumerate()
        .map(|(index, coeff)| coeff * r2.powi(i32::try_from(index + 1).unwrap_or(i32::MAX)))
        .sum();
    Some(conic_sag + polynomial)
}

/// A mirror element: a spherical or conic mirror row from its focal length.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MirrorSpec {
    /// Focal length in mm; positive is concave (focusing). The row radius is
    /// `-2f`: under the sequential convention a concave mirror facing the beam
    /// has a negative radius and `f = -R/2`.
    pub focal_length_mm: f64,
    /// Conic constant (0 sphere, −1 paraboloid, −1 < K < 0 ellipsoid).
    pub conic_constant: f64,
    /// Clear semi‑diameter in mm; `None` leaves the surface unbounded.
    pub semi_diameter_mm: Option<f64>,
    /// Tilt about (x, y, z) in degrees at the vertex.
    pub tilt_deg: Vec3,
    /// Decenter along (x, y, z) in mm at the vertex.
    pub decenter_mm: Vec3,
}

impl MirrorSpec {
    /// A spherical mirror of `focal_length_mm`, on axis and unbounded.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] when the focal length is zero or not finite.
    pub fn new(focal_length_mm: f64) -> Result<Self> {
        if !(focal_length_mm.is_finite() && focal_length_mm != 0.0) {
            return Err(Error::InvalidParameter(format!(
                "a mirror needs a non-zero finite focal length, got {focal_length_mm}"
            )));
        }
        Ok(Self {
            focal_length_mm,
            conic_constant: 0.0,
            semi_diameter_mm: None,
            tilt_deg: Vec3::zeros(),
            decenter_mm: Vec3::zeros(),
        })
    }

    /// Sets the conic constant.
    #[must_use]
    pub fn conic_constant(mut self, conic_constant: f64) -> Self {
        self.conic_constant = conic_constant;
        self
    }

    /// Sets the clear semi‑diameter in mm.
    #[must_use]
    pub fn semi_diameter_mm(mut self, semi_diameter_mm: f64) -> Self {
        self.semi_diameter_mm = Some(semi_diameter_mm);
        self
    }

    /// Tilts the mirror by `(x, y, z)` degrees at its vertex.
    #[must_use]
    pub fn tilt_deg(mut self, tilt_deg: Vec3) -> Self {
        self.tilt_deg = tilt_deg;
        self
    }

    /// Decenters the mirror by `(x, y, z)` mm at its vertex (an off‑axis mirror is
    /// a paraboloid decentered from its vertex).
    #[must_use]
    pub fn decenter_mm(mut self, decenter_mm: Vec3) -> Self {
        self.decenter_mm = decenter_mm;
        self
    }
}

/// Builds the mirror [`Row`] a [`MirrorSpec`] describes: radius `-2f` (a concave
/// mirror's negative radius under the sequential convention), mirror interaction,
/// then conic, aperture and break as specified.
///
/// # Errors
/// [`Error::InvalidParameter`] for a zero/non‑finite focal length (as checked by
/// [`MirrorSpec::new`]).
pub fn mirror_row(spec: &MirrorSpec) -> Result<Row> {
    if !(spec.focal_length_mm.is_finite() && spec.focal_length_mm != 0.0) {
        return Err(Error::InvalidParameter(format!(
            "a mirror needs a non-zero finite focal length, got {}",
            spec.focal_length_mm
        )));
    }
    let mut row = Row::new(-2.0 * spec.focal_length_mm, 0.0).mirror();
    if spec.conic_constant != 0.0 {
        row = row.conic(spec.conic_constant);
    }
    if let Some(semi_diameter_mm) = spec.semi_diameter_mm {
        row = row.semi_diameter(semi_diameter_mm);
    }
    if spec.tilt_deg != Vec3::zeros() {
        row = row.tilt_deg(spec.tilt_deg);
    }
    if spec.decenter_mm != Vec3::zeros() {
        row = row.decenter_mm(spec.decenter_mm);
    }
    Ok(row)
}

/// An off‑axis paraboloid mirror row: parent focal length `focal_length_mm`, used
/// `offset_mm` off its axis (decentered along y), clear semi‑diameter
/// `semi_diameter_mm`.
///
/// # Errors
/// [`Error::InvalidParameter`] for a zero/non‑finite focal length or offset.
pub fn off_axis_parabola(focal_length_mm: f64, offset_mm: f64, semi_diameter_mm: f64) -> Result<Row> {
    if !offset_mm.is_finite() {
        return Err(Error::InvalidParameter(format!(
            "an off-axis parabola needs a finite offset, got {offset_mm}"
        )));
    }
    let spec = MirrorSpec::new(focal_length_mm)?
        .conic_constant(-1.0)
        .semi_diameter_mm(semi_diameter_mm)
        .decenter_mm(Vec3::new(0.0, offset_mm, 0.0));
    mirror_row(&spec)
}

/// A flat fold mirror that turns the axis by `fold_deg` about x.
///
/// `fold_deg` is the **turn**: the angle between the axis on the way in and on
/// the way out. A mirror turned into the beam by `(180 − fold)/2` produces it, so
///
/// | `fold_deg` | mirror tilt | what happens |
/// |---|---|---|
/// | `90` | `45°` | the classic fold: +z in, +y out |
/// | `45` | `67.5°` | +z in, 45° up and forward |
/// | `180` | `0°` | normal incidence, straight back along −z |
///
/// The row is a mirror, so the axis folds after it and the surfaces that follow
/// run along the folded axis. It carries no gap of its own: set the distance to
/// the next surface with [`Row::thickness`], and append the folded leg with
/// [`SystemBuilder::row`].
///
/// # Errors
/// [`Error::InvalidParameter`] when the turn is not finite or not inside
/// `[−180, 180]`, or the semi-diameter is not positive.
pub fn fold_mirror(fold_deg: f64, semi_diameter_mm: Option<f64>) -> Result<Row> {
    if !(fold_deg.is_finite() && fold_deg.abs() <= 180.0) {
        return Err(Error::InvalidParameter(format!(
            "a fold mirror needs a turn inside [−180, 180], got {fold_deg}"
        )));
    }
    if let Some(semi_diameter_mm) = semi_diameter_mm
        && !(semi_diameter_mm.is_finite() && semi_diameter_mm > 0.0)
    {
        return Err(Error::InvalidParameter(format!(
            "a fold mirror needs a positive finite semi-diameter, got {semi_diameter_mm}"
        )));
    }
    let mut row = Row::new(0.0, 0.0)
        .mirror()
        .tilt_deg(Vec3::new(90.0 - 0.5 * fold_deg, 0.0, 0.0));
    if let Some(semi_diameter_mm) = semi_diameter_mm {
        row = row.semi_diameter(semi_diameter_mm);
    }
    Ok(row)
}

/// A row for one surface of an element.
fn row_of(radius_mm: f64, thickness_mm: f64, glass: &str, semi_diameter_mm: Option<f64>) -> Row {
    let mut row = Row::new(if radius_mm.is_infinite() { 0.0 } else { radius_mm }, thickness_mm);
    if !glass.eq_ignore_ascii_case("air") {
        row = row.glass(glass);
    }
    if let Some(semi_diameter_mm) = semi_diameter_mm {
        row = row.semi_diameter(semi_diameter_mm);
    }
    row
}

/// The real index of a catalogue glass at one wavelength.
fn index_at(catalogue: &MaterialLibrary, glass: &str, wavelength_nm: f64) -> Result<f64> {
    let material = catalogue.get(glass).ok_or_else(|| Error::UnknownGlass {
        surface: 0,
        name: glass.to_string(),
        suggestion: catalogue.closest_name(glass).map(str::to_string),
    })?;
    let index = material.n(wavelength_nm);
    if !index.is_finite() {
        return Err(Error::InvalidParameter(format!(
            "the glass `{glass}` has no index at {wavelength_nm} nm"
        )));
    }
    Ok(index)
}

/// A glass's Abbe number, `(n_d − 1) / (n_F − n_C)`.
fn abbe_number(catalogue: &MaterialLibrary, glass: &str) -> Result<f64> {
    let nd = index_at(catalogue, glass, lines::D)?;
    let nf = index_at(catalogue, glass, lines::F)?;
    let nc = index_at(catalogue, glass, lines::C)?;
    let spread = nf - nc;
    if spread.abs() < 1e-12 {
        return Err(Error::InvalidParameter(format!(
            "the glass `{glass}` has no dispersion, so its Abbe number is undefined"
        )));
    }
    Ok((nd - 1.0) / spread)
}

/// One refracting surface of a trial design: its curvature in 1/mm, the gap
/// after it and the index after it.
type Trial = (f64, f64, f64);

/// The `C` element of the paraxial matrix from the first vertex to the last,
/// whose negative reciprocal is the effective focal length.
fn c_element(elements: &[Trial], n_object: f64) -> f64 {
    system_matrix(elements, n_object)[(1, 0)]
}

/// The paraxial matrix of a trial design, from the first vertex to the last.
fn system_matrix(elements: &[Trial], n_object: f64) -> Matrix2<f64> {
    let mut matrix = Matrix2::identity();
    let mut n_before = n_object;
    for (index, &(curvature, thickness_mm, n_after)) in elements.iter().enumerate() {
        matrix = refracting_surface(n_before, n_after, curvature) * matrix;
        if index + 1 < elements.len() {
            matrix = free_space(thickness_mm) * matrix;
        }
        n_before = n_after;
    }
    matrix
}

/// The scale that puts a trial design's thick focal length on target.
///
/// The first-order power of a stack is a polynomial in a uniform scale of its
/// curvatures: the `C` element of the product is quadratic for one surface,
/// cubic for three. Three samples therefore give a close seed — exact for a
/// singlet — and Newton on the real system finishes the job, so the answer is
/// the thickened stack's focal length and not a thin-lens approximation. The
/// bending is untouched, because every curvature moves by the same factor.
fn solve_scale(trial: &impl Fn(f64) -> Vec<Trial>, focal_length_mm: f64) -> Result<f64> {
    let target = -1.0 / focal_length_mm;
    let evaluate = |scale: f64| c_element(&trial(scale), 1.0) - target;

    // `a·s² + b·s + c0` through three samples seeds the solve.
    let c0 = evaluate(0.0);
    let plus = evaluate(1.0);
    let minus = evaluate(-1.0);
    let a = 0.5 * (plus + minus) - c0;
    let b = 0.5 * (plus - minus);
    let mut roots = Vec::with_capacity(2);
    if a.abs() < 1e-18 {
        if b.abs() > 1e-18 {
            roots.push(-c0 / b);
        }
    } else {
        let discriminant = b * b - 4.0 * a * c0;
        if discriminant >= 0.0 {
            let root = discriminant.sqrt();
            roots.push((-b + root) / (2.0 * a));
            roots.push((-b - root) / (2.0 * a));
        }
    }
    let mut scale = roots
        .into_iter()
        .filter(|s| s.is_finite())
        .min_by(|left, right| {
            (left - 1.0)
                .abs()
                .partial_cmp(&(right - 1.0).abs())
                .unwrap_or(core::cmp::Ordering::Equal)
        })
        .ok_or_else(|| {
            Error::InvalidParameter(format!(
                "no curvature scale gives a focal length of {focal_length_mm} mm"
            ))
        })?;

    // Newton on the real system, with a central difference for the slope.
    let tolerance = 1e-12 * target.abs();
    for _ in 0..40 {
        let residual = evaluate(scale);
        if residual.abs() <= tolerance {
            break;
        }
        let step = 1e-7 * scale.abs().max(1e-9);
        let slope = (evaluate(scale + step) - evaluate(scale - step)) / (2.0 * step);
        if !(slope.is_finite() && slope.abs() > 1e-18) {
            break;
        }
        scale -= residual / slope;
        if !scale.is_finite() {
            return Err(Error::InvalidParameter(format!(
                "the focal-length solve for {focal_length_mm} mm diverged"
            )));
        }
    }

    let achieved = -1.0 / (evaluate(scale) + target);
    if !achieved.is_finite() || ((achieved - focal_length_mm) / focal_length_mm).abs() > FOCAL_LENGTH_TOLERANCE {
        return Err(Error::InvalidParameter(format!(
            "the thickened stack reaches a focal length of {achieved} mm, not {focal_length_mm} mm; \
             the thickness is too large for this bending and glass"
        )));
    }
    Ok(scale)
}

/// The back focal distance of a trial design, from its last vertex.
fn back_focal_distance(elements: &[Trial]) -> f64 {
    let matrix = system_matrix(elements, 1.0);
    let c = matrix[(1, 0)];
    if c.abs() < 1e-15 {
        f64::INFINITY
    } else {
        -matrix[(0, 0)] / c
    }
}

/// The radius of a curvature, infinite for a flat face.
fn radius_of(curvature: f64) -> f64 {
    if curvature == 0.0 {
        f64::INFINITY
    } else {
        1.0 / curvature
    }
}

/// How far a spherical face of `radius_mm` stands off its vertex at
/// `height_mm`; `None` when the sphere cannot reach that height.
fn sag_magnitude(radius_mm: f64, height_mm: f64) -> Option<f64> {
    if radius_mm.is_infinite() {
        return Some(0.0);
    }
    let radius = radius_mm.abs();
    if radius <= height_mm {
        return None;
    }
    Some(radius - (radius * radius - height_mm * height_mm).sqrt())
}
