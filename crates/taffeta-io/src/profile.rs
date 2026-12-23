//! What the parameters of a special surface type mean.
//!
//! The reader keeps the `PARM` and `XDAT` numbers of the less common surface
//! types where the file puts them, converted to millimetres, so the writer can
//! write them back exactly. [`FormatSurface::profile`] turns them into the
//! shape, grating, ideal lens, diffractive structure or gradient index they
//! describe. A combination that has no exact equivalent is an error, never an
//! approximation.
//!
//! The layouts are those of the Zemax User's Manual (July 2011), chapter
//! "Surface types"; the type names are those of the `SURP` table in the
//! OpticStudio help.

use taffeta_core::geometry::{
    Asphere, Conic, ForbesQbfs, ForbesQcon, Fresnel, Shape, Toroidal, XyPolynomial, XyTerm, Zernike, fringe_to_noll,
};
use taffeta_core::material::{GradientForm, GradientProfile};
use taffeta_core::phase::RadialPhase;

use crate::model::{FormatDiffractionGrating, FormatSurface, SurfaceType};

/// Largest number of polynomial terms accepted, as a guard against a corrupt
/// count.
const MAX_TERMS: usize = 512;

/// The resolved meaning of a surface's parameters, in millimetres.
#[derive(Debug, Clone, PartialEq)]
pub struct SurfaceProfile {
    /// The shape of the surface.
    pub shape: Shape,
    /// Focal length in mm, when the surface is an ideal lens.
    pub thin_lens_mm: Option<f64>,
    /// The grating on the surface.
    pub grating: Option<FormatDiffractionGrating>,
    /// The diffractive lens on the surface, with the order it is used in.
    pub diffractive_lens: Option<(RadialPhase, i32)>,
    /// The gradient-index medium after the surface: its index at the vertex
    /// and the departure from it.
    pub gradient: Option<(f64, GradientProfile)>,
}

impl SurfaceProfile {
    fn new(shape: impl Into<Shape>) -> Self {
        Self {
            shape: shape.into(),
            thin_lens_mm: None,
            grating: None,
            diffractive_lens: None,
            gradient: None,
        }
    }
}

type Result<T> = core::result::Result<T, String>;

/// A core constructor's error as text.
fn built<T>(result: taffeta_core::Result<T>) -> Result<T> {
    result.map_err(|error| error.to_string())
}

/// Whether [`FormatSurface::profile`] resolves this type from its `PARM` and
/// `XDAT` numbers.
#[must_use]
pub(crate) fn is_parametric(kind: SurfaceType) -> bool {
    parameter_power(kind, 1).is_some() && !matches!(kind, SurfaceType::EvenAsphere | SurfaceType::Toroidal)
}

/// The power of length in the unit of `PARM index`, or `None` when the type
/// has no such parameter. A value `v` in a unit of `u` mm is `v·u^power`.
#[must_use]
pub(crate) fn parameter_power(kind: SurfaceType, index: usize) -> Option<i32> {
    use SurfaceType as T;
    let i = i32::try_from(index).ok()?;
    match (kind, i) {
        (T::Binary2 | T::ZernikeStandardSag | T::ZernikeFringeSag, 0) => Some(0),
        (T::ZernikeStandardSag | T::ZernikeFringeSag, 9 | 10) => Some(1),
        (
            T::EvenAsphere | T::Binary2 | T::ZernikeStandardSag | T::ZernikeFringeSag | T::Fresnel | T::ExtendedFresnel,
            1..=8,
        ) => Some(1 - 2 * i),
        (T::OddAsphere, 1..=8) => Some(1 - i),
        (T::Polynomial, 1..=4) => Some(1 - 2 * i),
        (T::Polynomial, 5..=8) => Some(1 - 2 * (i - 4)),
        (T::Toroidal, 0) => Some(0),
        (T::Toroidal, 1) => Some(1),
        (T::Toroidal, 2..=8) => Some(1 - 2 * (i - 1)),
        (T::ToroidalGrating, 1) => Some(1),
        (T::ToroidalGrating, 2 | 3) => Some(0),
        (T::Paraxial, 1) => Some(1),
        (T::Paraxial, 2) => Some(0),
        (T::Tilted, 1 | 2) => Some(0),
        // The extended polynomial and the Q-type asphere keep everything in
        // `XDAT`; an unused `PARM 1` is not an error when it is zero.
        (T::ExtendedPolynomial | T::QType, 1) => Some(0),
        (T::Gradient1 | T::Gradient2 | T::Gradient3 | T::Gradient4 | T::Gradient5, 1) => Some(1),
        (T::Gradient1 | T::Gradient2 | T::Gradient3 | T::Gradient4 | T::Gradient5, 2) => Some(0),
        (T::Gradient1, 3) => Some(-2),
        (T::Gradient1, 4) => Some(-1),
        (T::Gradient2, 3..=8) => Some(-2 * (i - 2)),
        (T::Gradient3, 3..=5) => Some(-2 * (i - 2)),
        (T::Gradient3, 6..=8) => Some(-(i - 5)),
        (T::Gradient4, 3 | 5 | 7) => Some(-1),
        (T::Gradient4, 4 | 6 | 8) => Some(-2),
        (T::Gradient5, 3 | 4) => Some(-2 * (i - 2)),
        (T::Gradient5, 5..=8) => Some(-(i - 4)),
        (T::Gradient5, 9 | 10) => Some(0),
        _ => None,
    }
}

/// The power of length in the unit of `XDAT term`, or `None` when the type has
/// no such term.
#[must_use]
pub(crate) fn extra_power(kind: SurfaceType, term: usize) -> Option<i32> {
    use SurfaceType as T;
    let i = i32::try_from(term).ok().filter(|_| term <= MAX_TERMS + 3)?;
    match (kind, i) {
        (_, 0) => None,
        // The number of terms, and the normalisation radius.
        (T::Toroidal | T::ZernikeStandardSag | T::ZernikeFringeSag | T::ExtendedPolynomial | T::Binary2, 1) => Some(0),
        (T::Toroidal | T::ZernikeStandardSag | T::ZernikeFringeSag | T::ExtendedPolynomial | T::Binary2, 2) => Some(1),
        (T::Toroidal | T::ZernikeStandardSag | T::ZernikeFringeSag | T::ExtendedPolynomial, _) => Some(1),
        (T::Binary2, _) => Some(0),
        (T::QType, 1 | 2) => Some(0),
        (T::QType, _) => Some(1),
        (T::ExtendedFresnel, 1 | 3) => Some(0),
        (T::ExtendedFresnel, 2) => Some(-1),
        (T::ExtendedFresnel, _) => Some(1 - 2 * (i - 3)),
        _ => None,
    }
}

/// Drops zero coefficients from the high-order end.
fn trimmed(mut values: Vec<f64>) -> Vec<f64> {
    while values.last().is_some_and(|value| *value == 0.0) {
        values.pop();
    }
    values
}

/// A number that has to be a whole one.
fn whole(value: f64, what: &str) -> Result<i32> {
    if value.fract() == 0.0 && value.abs() <= 1e6 {
        Ok(value as i32)
    } else {
        Err(format!("{what} must be a whole number, not {value}"))
    }
}

impl FormatSurface {
    /// `PARM index`, zero when the file gives none.
    fn parm(&self, index: usize) -> f64 {
        self.parameters.get(&index).copied().unwrap_or(0.0)
    }

    /// `XDAT term`, zero when the file gives none.
    fn extra(&self, term: usize) -> f64 {
        self.extra_data.get(&term).copied().unwrap_or(0.0)
    }

    /// `PARM first` to `PARM last`, without the zeros at the end.
    fn parms(&self, first: usize, last: usize) -> Vec<f64> {
        trimmed((first..=last).map(|index| self.parm(index)).collect())
    }

    /// The `XDAT 1` count of terms.
    fn term_count(&self) -> Result<usize> {
        let count = whole(self.extra(1), "XDAT 1, the number of terms,")?;
        usize::try_from(count)
            .ok()
            .filter(|&count| count <= MAX_TERMS)
            .ok_or_else(|| format!("XDAT 1 gives {count} terms"))
    }

    /// The `count` coefficients that start at `XDAT first`.
    fn extra_terms(&self, first: usize, count: usize) -> Vec<f64> {
        (first..first + count).map(|term| self.extra(term)).collect()
    }

    /// The `XDAT 2` normalisation radius, which must be positive.
    fn norm_radius(&self) -> Result<f64> {
        let radius = self.extra(2);
        if radius > 0.0 {
            Ok(radius)
        } else {
            Err(format!(
                "the normalisation radius in XDAT 2 must be positive, not {radius}"
            ))
        }
    }

    /// The conic with the even terms of `PARM 1` to `PARM 8`.
    fn even_base(&self) -> Result<Shape> {
        let terms = self.parms(1, 8);
        if terms.is_empty() {
            self.conic_base()
        } else {
            built(Asphere::from_curvature(
                self.curvature_per_mm,
                self.conic_constant,
                terms,
            ))
            .map(Shape::from)
        }
    }

    /// The conic of `CURV` and `CONI`.
    fn conic_base(&self) -> Result<Shape> {
        built(Conic::from_curvature(self.curvature_per_mm, self.conic_constant)).map(Shape::from)
    }

    /// Adds the Zernike terms in `XDAT` to `base`.
    fn with_zernike_terms(&self, base: Shape, fringe: bool, decenter_mm: [f64; 2]) -> Result<Shape> {
        let count = self.term_count()?;
        let mut terms = Vec::new();
        for (slot, value) in self.extra_terms(3, count).into_iter().enumerate() {
            if value == 0.0 {
                continue;
            }
            terms.push(if fringe {
                let (noll, scale) = fringe_to_noll(slot + 1)
                    .ok_or_else(|| format!("there is no Zernike Fringe term {}; the last is 37", slot + 1))?;
                (noll, value * scale)
            } else {
                (slot + 1, value)
            });
        }
        if terms.is_empty() {
            return Ok(base);
        }
        let norm_radius_mm = self.norm_radius()?;
        // `PARM 0` zero switches the terms off outside the normalisation
        // radius. That only matters when the surface is used there.
        if self.parm(0) == 0.0 && self.semi_diameter_mm > norm_radius_mm * (1.0 + 1e-9) {
            return Err(format!(
                "the Zernike terms stop at the normalisation radius {norm_radius_mm} mm, inside the clear \
                 semi-diameter {} mm; such a step is not supported",
                self.semi_diameter_mm
            ));
        }
        if let (Shape::Conic(conic), [0.0, 0.0]) = (&base, decenter_mm) {
            return built(Zernike::from_curvature(
                conic.curvature,
                conic.conic_constant,
                norm_radius_mm,
                terms,
            ))
            .map(Shape::from);
        }
        Ok(Shape::ZernikeDeparture {
            base: Box::new(base),
            departure: built(Zernike::delta(norm_radius_mm, terms))?,
            decenter_mm,
        })
    }

    /// A conic with a linear tilt term in `x` and `y`.
    fn tilted(curvature: f64, conic: f64, tan_x: f64, tan_y: f64) -> Result<Shape> {
        let terms = [(1, 0, tan_x), (0, 1, tan_y)]
            .into_iter()
            .filter(|term| term.2 != 0.0)
            .map(|(x_power, y_power, coefficient)| XyTerm {
                x_power,
                y_power,
                coefficient,
            })
            .collect();
        built(XyPolynomial::from_curvature(curvature, conic, terms)).map(Shape::from)
    }

    /// The gradient-index medium of a `GRINSUR` surface.
    fn gradient(&self) -> Result<(f64, GradientProfile)> {
        use SurfaceType as T;
        if let Some(glass) = &self.glass {
            return Err(format!(
                "the gradient-index surface names the material `{}`, whose dispersion is in a separate data file",
                glass.name
            ));
        }
        let mut profile = GradientProfile::default();
        let mut n0 = self.parm(2);
        match self.surface_type {
            T::Gradient1 => {
                profile.radial_even = self.parms(3, 3);
                profile.radial_linear = self.parm(4);
            }
            T::Gradient2 => {
                profile.form = GradientForm::IndexSquared;
                profile.radial_even = self.parms(3, 8);
                n0 = n0.max(0.0).sqrt();
            }
            T::Gradient3 => {
                profile.radial_even = self.parms(3, 5);
                profile.z = self.parms(6, 8);
            }
            T::Gradient4 => {
                profile.x = self.parms(3, 4);
                profile.y = self.parms(5, 6);
                profile.z = self.parms(7, 8);
            }
            _ => {
                profile.radial_even = self.parms(3, 4);
                profile.z = self.parms(5, 8);
            }
        }
        if n0 < 1.0 {
            return Err(format!("the base index in PARM 2 gives n = {n0}, below 1"));
        }
        Ok((n0, profile))
    }

    /// What the parameters of this surface describe.
    ///
    /// Covers every type but [`SurfaceType::CoordinateBreak`], which is a
    /// position and not a surface.
    ///
    /// # Errors
    /// A message saying which number is missing, out of range or describes
    /// something Taffeta has no exact equivalent for.
    pub fn profile(&self) -> Result<SurfaceProfile> {
        use SurfaceType as T;
        let (curvature, conic) = (self.curvature_per_mm, self.conic_constant);
        Ok(match self.surface_type {
            T::CoordinateBreak => return Err("a coordinate break is not a surface".into()),
            T::Standard => SurfaceProfile::new(self.conic_base()?),
            T::EvenAsphere => SurfaceProfile::new(self.even_base()?),
            T::ExtendedAsphere => {
                let terms = self.extended_asphere.clone().unwrap_or_default();
                let asphere = built(Asphere::from_curvature(curvature, conic, terms.even_coefficients))?;
                SurfaceProfile::new(built(asphere.with_odd_terms(terms.odd_coefficients))?)
            }
            T::OddAsphere => {
                let powers = |first: usize| trimmed((first..=8).step_by(2).map(|index| self.parm(index)).collect());
                let asphere = built(Asphere::from_curvature(curvature, conic, powers(2)))?;
                SurfaceProfile::new(built(asphere.with_odd_terms(powers(1)))?)
            }
            T::Polynomial => {
                let terms = (1..=8u32)
                    .map(|index| {
                        let (x_power, y_power) = if index <= 4 {
                            (2 * index, 0)
                        } else {
                            (0, 2 * (index - 4))
                        };
                        XyTerm {
                            x_power,
                            y_power,
                            coefficient: self.parm(index as usize),
                        }
                    })
                    .filter(|term| term.coefficient != 0.0)
                    .collect();
                SurfaceProfile::new(built(XyPolynomial::from_curvature(0.0, 0.0, terms))?)
            }
            T::ExtendedPolynomial => {
                let count = self.term_count()?;
                let coefficients = self.extra_terms(3, count);
                let mut terms = Vec::new();
                if coefficients.iter().any(|a| *a != 0.0) {
                    let radius = self.norm_radius()?;
                    // x, y, x², xy, y², x³, x²y, …
                    let powers = (1u32..).flat_map(|degree| (0..=degree).map(move |y| (degree - y, y)));
                    for ((x_power, y_power), coefficient) in powers.zip(coefficients) {
                        if coefficient != 0.0 {
                            terms.push(XyTerm {
                                x_power,
                                y_power,
                                coefficient: coefficient / radius.powi((x_power + y_power) as i32),
                            });
                        }
                    }
                }
                SurfaceProfile::new(built(XyPolynomial::from_curvature(curvature, conic, terms))?)
            }
            T::Tilted => SurfaceProfile::new(Self::tilted(0.0, 0.0, self.parm(1), self.parm(2))?),
            T::Biconic => {
                let b = self.biconic.ok_or("a biconic surface carries no resolved meridians")?;
                SurfaceProfile::new(built(taffeta_core::geometry::Biconic::from_radii(
                    b.radius_x_mm,
                    b.conic_x,
                    b.radius_y_mm,
                    b.conic_y,
                ))?)
            }
            T::Toroidal => {
                let t = self
                    .toroidal
                    .as_ref()
                    .ok_or("a toroidal surface carries no resolved sweep")?;
                let toroid = built(Toroidal::from_radii(
                    t.rotation_radius_mm,
                    t.base_radius_mm,
                    t.base_conic,
                ))?;
                let toroid = built(toroid.with_y_terms(trimmed(t.y_polynomial.clone())))?;
                SurfaceProfile::new(self.with_zernike_terms(toroid.into(), false, [0.0, 0.0])?)
            }
            T::ToroidalGrating => {
                let rotation = match self.parm(1) {
                    0.0 => f64::INFINITY,
                    radius => radius,
                };
                let lines_per_um = self.parm(2);
                if lines_per_um <= 0.0 {
                    return Err(format!(
                        "the line density in PARM 2 must be positive, not {lines_per_um}"
                    ));
                }
                let mut profile = SurfaceProfile::new(built(Toroidal::from_radii(rotation, self.radius_mm(), conic))?);
                profile.grating = Some(FormatDiffractionGrating {
                    lines_per_um,
                    order: whole(self.parm(3), "PARM 3, the diffraction order,")?,
                });
                profile
            }
            T::DiffractionGrating => {
                let mut profile = SurfaceProfile::new(self.conic_base()?);
                profile.grating = self.diffraction_grating;
                profile
            }
            T::Fresnel | T::ExtendedFresnel => {
                let extended = self.surface_type == T::ExtendedFresnel;
                let facets = if extended {
                    let count = self.term_count()?;
                    let terms = trimmed(self.extra_terms(4, count));
                    built(Asphere::from_curvature(self.extra(2), self.extra(3), terms))?
                } else {
                    built(Asphere::from_curvature(curvature, conic, self.parms(1, 8)))?
                };
                SurfaceProfile::new(if extended {
                    let substrate = built(Asphere::from_curvature(curvature, conic, self.parms(1, 8)))?;
                    Fresnel::new(substrate, facets)
                } else {
                    Fresnel::flat(facets)
                })
            }
            T::Binary2 => {
                let order = self
                    .parameters
                    .get(&0)
                    .copied()
                    .ok_or("a binary 2 surface needs PARM 0, its diffraction order")?;
                let mut profile = SurfaceProfile::new(self.even_base()?);
                let coefficients = trimmed(self.extra_terms(3, self.term_count()?));
                if !coefficients.is_empty() {
                    let phase = RadialPhase {
                        coefficients,
                        norm_radius_mm: self.norm_radius()?,
                    };
                    profile.diffractive_lens = Some((phase, whole(order, "PARM 0, the diffraction order,")?));
                }
                profile
            }
            T::Paraxial => {
                let focal_length_mm = self.parm(1);
                if focal_length_mm == 0.0 {
                    return Err("a paraxial lens needs its focal length in PARM 1".into());
                }
                let mut profile = SurfaceProfile::new(self.conic_base()?);
                profile.thin_lens_mm = Some(focal_length_mm);
                profile
            }
            T::ZernikeStandardSag | T::ZernikeFringeSag => {
                let fringe = self.surface_type == T::ZernikeFringeSag;
                let decenter_mm = [self.parm(9), self.parm(10)];
                SurfaceProfile::new(self.with_zernike_terms(self.even_base()?, fringe, decenter_mm)?)
            }
            T::QType => {
                let highest = whole(self.extra(2), "XDAT 2, the highest term,")?;
                let count = usize::try_from(highest)
                    .ok()
                    .filter(|&n| n < MAX_TERMS)
                    .ok_or_else(|| format!("XDAT 2 gives {highest} as the highest term"))?
                    + 1;
                let coefficients = trimmed(self.extra_terms(4, count));
                let radius = self.extra(3);
                if radius <= 0.0 {
                    return Err(format!(
                        "the normalisation radius in XDAT 3 must be positive, not {radius}"
                    ));
                }
                match self.extra(1) {
                    0.0 => SurfaceProfile::new(built(ForbesQbfs::from_curvature(curvature, radius, coefficients))?),
                    1.0 => SurfaceProfile::new(built(ForbesQcon::from_curvature(
                        curvature,
                        conic,
                        radius,
                        coefficients,
                    ))?),
                    other => return Err(format!("XDAT 1 must be 0 (Qbfs) or 1 (Qcon), not {other}")),
                }
            }
            T::Gradient1 | T::Gradient2 | T::Gradient3 | T::Gradient4 | T::Gradient5 => {
                let shape = if self.surface_type == T::Gradient5 && (self.parm(9) != 0.0 || self.parm(10) != 0.0) {
                    Self::tilted(curvature, conic, self.parm(9), self.parm(10))?
                } else {
                    self.conic_base()?
                };
                let mut profile = SurfaceProfile::new(shape);
                profile.gradient = Some(self.gradient()?);
                profile
            }
        })
    }
}
