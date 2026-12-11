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

use taffeta_core::material::{MaterialLibrary, lines};
use taffeta_core::nalgebra::Matrix2;
use taffeta_core::types::Vec3;
use taffeta_seq::abcd::{free_space, refracting_surface};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::SequentialSystem;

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
        let back_focal_distance_mm = back_focal_distance(&[
            (front, spec.center_thickness_mm, n),
            (back, 0.0, 1.0),
        ]);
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
    pub fn new(
        focal_length_mm: f64,
        crown: impl Into<String>,
        flint: impl Into<String>,
    ) -> Result<Self> {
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
        for (name, thickness) in [
            ("crown", spec.crown_thickness_mm),
            ("flint", spec.flint_thickness_mm),
        ] {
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
        // indices nearly coincide be cemented — SK16 against F2, the pair the
        // Cooke triplet has to separate for exactly that reason.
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
fn row_of(
    radius_mm: f64,
    thickness_mm: f64,
    glass: &str,
    semi_diameter_mm: Option<f64>,
) -> Row {
    let mut row = Row::new(
        if radius_mm.is_infinite() { 0.0 } else { radius_mm },
        thickness_mm,
    );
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
fn solve_scale(
    trial: &impl Fn(f64) -> Vec<Trial>,
    focal_length_mm: f64,
) -> Result<f64> {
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
    if !achieved.is_finite()
        || ((achieved - focal_length_mm) / focal_length_mm).abs() > FOCAL_LENGTH_TOLERANCE
    {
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
    if c.abs() < 1e-15 { f64::INFINITY } else { -matrix[(0, 0)] / c }
}

/// The radius of a curvature, infinite for a flat face.
fn radius_of(curvature: f64) -> f64 {
    if curvature == 0.0 { f64::INFINITY } else { 1.0 / curvature }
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
