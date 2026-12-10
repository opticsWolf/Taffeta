// Follows Optiland, optiland/interactions/ (`BaseInteractionModel`,
// `RefractiveReflectiveModel`, `PhaseInteractionModel`, `ThinLensInteractionModel`):
// translated, not copied.
//! What happens to a ray at a surface.
//!
//! An [`Interaction`] turns one incoming ray into outgoing [`Branch`]es,
//! **primary first**. A sequential trace follows only the primary branch; a
//! waveguide or non-sequential trace may follow all of them. Branch weights
//! are fractions of the incoming power.
//!
//! Without a coating, surfaces are ideal: the primary branch carries all the
//! power and no secondary branches are produced. With a coating, the
//! primary branch carries the coating's R or T, and `branching`
//! interactions also emit the other part as a secondary branch.
//!
//! Total internal reflection is a branch, never an error.

use std::sync::Arc;

use crate::coating::Coating;
use crate::fresnel::Index;
use crate::phase::PhaseProfile;
use crate::snell::{self, Side};
use crate::types::{Hit, Vec3};

/// Everything an interaction may use, in the surface's local frame.
#[derive(Debug, Clone, Copy)]
pub struct Context<'a> {
    /// Incoming unit direction.
    pub direction: Vec3,
    /// The intersection; its normal faces the incoming ray.
    pub hit: &'a Hit,
    /// Index of the medium the ray arrives from.
    pub n1: Index,
    /// Index on the other side of the surface.
    pub n2: Index,
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// The surface's coating, if any.
    pub coating: Option<&'a dyn Coating>,
}

impl Context<'_> {
    /// Cosine of the angle of incidence (non-negative).
    #[must_use]
    pub fn cos_i(&self) -> f64 {
        (-self.direction.dot(&self.hit.normal)).clamp(0.0, 1.0)
    }

    /// Unpolarized (R, T) from the coating, or `None` when uncoated.
    #[must_use]
    pub fn coating_split(&self) -> Option<(f64, f64)> {
        self.coating.map(|c| {
            let p = c.response(self.cos_i(), self.wavelength_nm, self.n1, self.n2, self.hit.front_face);
            (p.r(), p.t())
        })
    }
}

/// How an outgoing branch was produced.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BranchKind {
    /// Refracted into the far medium.
    Refracted,
    /// Specularly reflected (mirror or partial reflection).
    Reflected,
    /// Total internal reflection.
    TotalInternalReflection,
    /// A diffraction order.
    Diffracted {
        /// Order number.
        order: i32,
        /// Transmitted or reflected order.
        side: Side,
    },
    /// Passed through unchanged, or redirected by an ideal thin lens.
    Transmitted,
}

impl BranchKind {
    /// Whether the branch ends up on the far side of the surface (in `n2`).
    #[must_use]
    pub fn crosses(&self) -> bool {
        match self {
            Self::Refracted | Self::Transmitted => true,
            Self::Diffracted { side, .. } => *side == Side::Transmit,
            Self::Reflected | Self::TotalInternalReflection => false,
        }
    }
}

/// One outgoing ray of an interaction, in the local frame.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Branch {
    /// Unit direction.
    pub direction: Vec3,
    /// Fraction of the incoming power.
    pub weight: f64,
    /// How it was produced.
    pub kind: BranchKind,
}

/// The physics of a surface.
pub trait Interaction: Send + Sync + core::fmt::Debug {
    /// Appends the outgoing branches, primary first. Appending nothing means
    /// the ray is absorbed (stops, detectors) or blocked (evanescent order).
    fn interact(&self, ctx: &Context<'_>, out: &mut Vec<Branch>);

    /// Paraxial power in 1/mm for vertex curvature `c` between indices `n1`
    /// and `n2` (Zemax convention: a mirror has power `−2·n1·c`).
    fn paraxial_power(&self, curvature: f64, n1: f64, n2: f64, wavelength_nm: f64) -> f64;

    /// Whether the primary branch is reflected.
    fn is_reflective(&self) -> bool {
        false
    }
}

/// Refraction (primary); with `branching` and a coating, also the reflected part.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Refractive {
    /// Emit the coating's reflected part as a secondary branch.
    pub branching: bool,
}

impl Interaction for Refractive {
    fn interact(&self, ctx: &Context<'_>, out: &mut Vec<Branch>) {
        let d = ctx.direction;
        let n = ctx.hit.normal;
        match snell::refract(&d, &n, ctx.n1.re, ctx.n2.re) {
            None => out.push(Branch {
                direction: snell::reflect(&d, &n),
                weight: 1.0,
                kind: BranchKind::TotalInternalReflection,
            }),
            Some(t_dir) => {
                let split = ctx.coating_split();
                let t = split.map_or(1.0, |(_, t)| t);
                out.push(Branch { direction: t_dir, weight: t, kind: BranchKind::Refracted });
                if let (true, Some((r, _))) = (self.branching, split)
                    && r > 0.0
                {
                    out.push(Branch { direction: snell::reflect(&d, &n), weight: r, kind: BranchKind::Reflected });
                }
            }
        }
    }

    fn paraxial_power(&self, curvature: f64, n1: f64, n2: f64, _wavelength_nm: f64) -> f64 {
        (n2 - n1) * curvature
    }
}

/// Reflection (primary); with `branching` and a coating, also the
/// transmitted part, which makes a partial mirror or beam splitter.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Reflective {
    /// Emit the coating's transmitted part as a secondary branch.
    pub branching: bool,
}

impl Interaction for Reflective {
    fn interact(&self, ctx: &Context<'_>, out: &mut Vec<Branch>) {
        let d = ctx.direction;
        let n = ctx.hit.normal;
        let split = ctx.coating_split();
        let r = split.map_or(1.0, |(r, _)| r);
        out.push(Branch { direction: snell::reflect(&d, &n), weight: r, kind: BranchKind::Reflected });
        if let (true, Some((_, t))) = (self.branching, split)
            && t > 0.0
            && let Some(t_dir) = snell::refract(&d, &n, ctx.n1.re, ctx.n2.re)
        {
            out.push(Branch { direction: t_dir, weight: t, kind: BranchKind::Refracted });
        }
    }

    fn paraxial_power(&self, curvature: f64, n1: f64, _n2: f64, _wavelength_nm: f64) -> f64 {
        -2.0 * n1 * curvature
    }

    fn is_reflective(&self) -> bool {
        true
    }
}

/// Diffraction efficiency per order.
pub trait OrderEfficiency: Send + Sync + core::fmt::Debug {
    /// Fraction of the incoming power that goes into `order` on `side`.
    fn efficiency(&self, order: i32, side: Side, ctx: &Context<'_>) -> f64;
}

/// Fixed efficiencies per order, independent of angle and wavelength.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct TableEfficiency {
    /// (order, efficiency) pairs; orders not listed get 0.
    pub orders: Vec<(i32, f64)>,
}

impl OrderEfficiency for TableEfficiency {
    fn efficiency(&self, order: i32, _side: Side, _ctx: &Context<'_>) -> f64 {
        self.orders.iter().find(|(m, _)| *m == order).map_or(0.0, |(_, e)| *e)
    }
}

/// A diffractive surface: grating, hologram or diffractive lens.
///
/// The primary branch is `design_order`. With an `efficiency` model, the
/// other `orders` are emitted as secondary branches. Evanescent orders are
/// never emitted, so an evanescent design order blocks the ray.
#[derive(Debug, Clone)]
pub struct Diffractive {
    /// The phase of order +1.
    pub phase: Arc<dyn PhaseProfile>,
    /// Transmission or reflection grating.
    pub side: Side,
    /// The order a sequential trace follows.
    pub design_order: i32,
    /// Further orders to emit when an efficiency model is set.
    pub orders: Vec<i32>,
    /// Efficiency per order; `None` puts all power in the design order.
    pub efficiency: Option<Arc<dyn OrderEfficiency>>,
}

impl Diffractive {
    /// An ideal grating or element sending everything into `design_order`.
    #[must_use]
    pub fn ideal(phase: Arc<dyn PhaseProfile>, side: Side, design_order: i32) -> Self {
        Self { phase, side, design_order, orders: Vec::new(), efficiency: None }
    }

    fn order_branch(&self, ctx: &Context<'_>, order: i32, weight: f64) -> Option<Branch> {
        let p = ctx.hit.point;
        let grad = self.phase.phase_gradient(p.x, p.y, ctx.wavelength_nm) * f64::from(order);
        let n_out = match self.side {
            Side::Transmit => ctx.n2.re,
            Side::Reflect => ctx.n1.re,
        };
        let dir = snell::diffract(&ctx.direction, &ctx.hit.normal, ctx.n1.re, n_out, ctx.wavelength_nm, &grad, self.side)?;
        Some(Branch { direction: dir, weight, kind: BranchKind::Diffracted { order, side: self.side } })
    }
}

impl Interaction for Diffractive {
    fn interact(&self, ctx: &Context<'_>, out: &mut Vec<Branch>) {
        let eff = |m: i32| self.efficiency.as_ref().map_or(1.0, |e| e.efficiency(m, self.side, ctx));
        if let Some(b) = self.order_branch(ctx, self.design_order, eff(self.design_order)) {
            out.push(b);
        } else {
            return;
        }
        if self.efficiency.is_some() {
            for &m in self.orders.iter().filter(|&&m| m != self.design_order) {
                let w = eff(m);
                if w > 0.0
                    && let Some(b) = self.order_branch(ctx, m, w)
                {
                    out.push(b);
                }
            }
        }
    }

    fn paraxial_power(&self, curvature: f64, n1: f64, n2: f64, wavelength_nm: f64) -> f64 {
        let surface = match self.side {
            Side::Transmit => (n2 - n1) * curvature,
            Side::Reflect => -2.0 * n1 * curvature,
        };
        surface + f64::from(self.design_order) * self.phase.paraxial_power(wavelength_nm)
    }

    fn is_reflective(&self) -> bool {
        self.side == Side::Reflect
    }
}

/// An ideal thin lens on a plane: every ray from a point in the front focal
/// plane leaves parallel, and parallel rays meet in the back focal plane.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ThinLens {
    /// Focal length in mm (negative for a diverging lens).
    pub focal_length_mm: f64,
}

impl Interaction for ThinLens {
    fn interact(&self, ctx: &Context<'_>, out: &mut Vec<Branch>) {
        let d = ctx.direction;
        if d.z.abs() < 1e-15 {
            return;
        }
        // Direction tangents measured along the travel direction s.
        let s = d.z.signum();
        let p = ctx.hit.point;
        let ux = d.x / d.z.abs() - p.x / self.focal_length_mm;
        let uy = d.y / d.z.abs() - p.y / self.focal_length_mm;
        out.push(Branch { direction: Vec3::new(ux, uy, s).normalize(), weight: 1.0, kind: BranchKind::Transmitted });
    }

    fn paraxial_power(&self, _curvature: f64, _n1: f64, _n2: f64, _wavelength_nm: f64) -> f64 {
        1.0 / self.focal_length_mm
    }
}

/// Passes rays unchanged (dummy surfaces, reference planes).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct PassThrough;

impl Interaction for PassThrough {
    fn interact(&self, ctx: &Context<'_>, out: &mut Vec<Branch>) {
        out.push(Branch { direction: ctx.direction, weight: 1.0, kind: BranchKind::Transmitted });
    }

    fn paraxial_power(&self, _curvature: f64, _n1: f64, _n2: f64, _wavelength_nm: f64) -> f64 {
        0.0
    }
}

/// Absorbs every ray (beam dumps, detectors).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Absorbing;

impl Interaction for Absorbing {
    fn interact(&self, _ctx: &Context<'_>, _out: &mut Vec<Branch>) {}

    fn paraxial_power(&self, _curvature: f64, _n1: f64, _n2: f64, _wavelength_nm: f64) -> f64 {
        0.0
    }
}
