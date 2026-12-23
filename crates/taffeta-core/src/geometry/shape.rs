//! One value for any built-in surface shape.
//!
//! A [`Surface`](crate::Surface) holds its geometry as a trait object, which
//! is what a trace needs. Readers, writers and builders need the prescription
//! instead: [`Shape`] names every built-in geometry with its parameters, turns
//! into the trait object with [`Shape::into_geometry`], and comes back from one
//! through [`Geometry::shape`].

use std::sync::Arc;

use super::{
    AcylindricalRoof, Asphere, Axicon, Biconic, Conic, ForbesQbfs, ForbesQcon, Fresnel, Geometry, SagDelta, Toroidal,
    XyPolynomial, Zernike,
};

/// The prescription of a built-in surface shape.
#[derive(Debug, Clone, PartialEq)]
pub enum Shape {
    /// A plane, sphere or conic.
    Conic(Conic),
    /// A conic with even and odd radial terms.
    Asphere(Asphere),
    /// Independent `x` and `y` conic meridians.
    Biconic(Biconic),
    /// A base curve swept about an axis, or a cylinder.
    Toroidal(Toroidal),
    /// The roof profile of a Powell lens.
    AcylindricalRoof(AcylindricalRoof),
    /// A conic with polynomial terms in `x` and `y`.
    XyPolynomial(XyPolynomial),
    /// A conic with Zernike terms.
    Zernike(Zernike),
    /// A conic with Forbes `Q_con` terms.
    ForbesQcon(ForbesQcon),
    /// A sphere with Forbes `Q_bfs` terms.
    ForbesQbfs(ForbesQbfs),
    /// A cone.
    Axicon(Axicon),
    /// Fresnel facets on a substrate.
    Fresnel(Fresnel),
    /// Zernike terms on any other shape.
    ZernikeDeparture {
        /// The shape the terms are added to.
        base: Box<Shape>,
        /// The terms; the curvature and conic constant are not used.
        departure: Zernike,
        /// Lateral position `[x, y]` of the Zernike centre in mm.
        decenter_mm: [f64; 2],
    },
}

impl Shape {
    /// The geometry with this prescription.
    #[must_use]
    pub fn into_geometry(self) -> Arc<dyn Geometry> {
        match self {
            Self::Conic(g) => Arc::new(g),
            Self::Asphere(g) => Arc::new(g),
            Self::Biconic(g) => Arc::new(g),
            Self::Toroidal(g) => Arc::new(g),
            Self::AcylindricalRoof(g) => Arc::new(g),
            Self::XyPolynomial(g) => Arc::new(g),
            Self::Zernike(g) => Arc::new(g),
            Self::ForbesQcon(g) => Arc::new(g),
            Self::ForbesQbfs(g) => Arc::new(g),
            Self::Axicon(g) => Arc::new(g),
            Self::Fresnel(g) => Arc::new(g),
            Self::ZernikeDeparture {
                base,
                departure,
                decenter_mm,
            } => Arc::new(SagDelta::new(base.into_geometry(), departure).with_decenter(decenter_mm)),
        }
    }
}

macro_rules! from_geometry {
    ($($geometry:ident),*) => {
        $(impl From<$geometry> for Shape {
            fn from(geometry: $geometry) -> Self {
                Self::$geometry(geometry)
            }
        })*
    };
}

from_geometry!(
    Conic,
    Asphere,
    Biconic,
    Toroidal,
    AcylindricalRoof,
    XyPolynomial,
    Zernike,
    ForbesQcon,
    ForbesQbfs,
    Axicon,
    Fresnel
);
