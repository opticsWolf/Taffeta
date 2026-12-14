//! Grating regions, guided gratings and position-dependent efficiency.
//!
//! Three pieces a waveguide plate needs and neither collected source has
//! (MANIFEST §5.1, §5.2 and §5.6):
//!
//! - [`Regional`] picks a sub-[`Interaction`] by the *local hit point*, so one
//!   face carries an in-coupler, a fold and an out-coupler as footprints in
//!   its own frame, falling back to a default (a plain refractive face). Each
//!   region's interaction may carry a
//!   [`Coating`](taffeta_core::Coating) of its own — wrap it in
//!   [`Coated`](taffeta_core::interaction::Coated) — and the region set passes
//!   it to the interaction it delegates to, so an AR-coated plain face and a
//!   bare grating region can share one surface.
//! - [`GuidedGrating`] is the preset of a grating on a face a guided beam also
//!   reflects from. The physics is the core [`Diffractive`]'s: order 0
//!   continues by plain refraction or total internal reflection, every other
//!   listed order is diffracted out with its own weight, and an order that
//!   cannot propagate is dropped. That is the loop of an AR waveguide — *hit a
//!   grating region, some orders leave, order 0 stays guided, TIR on the plain
//!   faces* — and this crate only fills the core type in.
//! - [`GradedEfficiency`] scales an order's efficiency by a profile along the
//!   face, which is what makes an out-coupler uniform (MANIFEST §5.6). It
//!   implements [`OrderEfficiency`], whose `efficiency` already receives the
//!   local [`Context`], so no core change is needed.
//!
//! The algorithm follows the beam-tracing model of
//! *Optimizing the uniformity and efficiency of AR waveguide displays with an
//! open-source beam tracing method*, Opt. Express, doi 10.1364/OE.570463
//! (cited, no code taken): each guided beam is followed through every region
//! it meets, and the out-coupler weight rises along the propagation direction
//! so the delivered beams equalise.

use std::sync::Arc;

use taffeta_core::interaction::{
    Branch, Context, Diffractive, Interaction, InteractionKind, OrderEfficiency, TableEfficiency,
};
use taffeta_core::phase::PhaseProfile;
use taffeta_core::snell::Side;
use taffeta_core::{Aperture, Vec3};

use crate::error::{Error, Result};

/// An interaction chosen by the local hit point.
///
/// Regions are tested in insertion order and the first aperture that contains
/// the hit wins, so overlapping footprints resolve last-registered-first-wins
/// only if listed first; put the most specific region first. The surface's own
/// coating (if any) and the media still come from the scene: a region swaps
/// the interaction, not the physics of the faces.
#[derive(Debug, Clone)]
pub struct Regional {
    /// Interaction outside every region.
    default: Arc<dyn Interaction>,
    /// Footprints and their interactions, in local (x, y) mm.
    regions: Vec<(Aperture, Arc<dyn Interaction>)>,
}

impl Regional {
    /// A regional interaction with a default for everywhere outside.
    #[must_use]
    pub fn new(default: Arc<dyn Interaction>) -> Self {
        Self {
            default,
            regions: Vec::new(),
        }
    }

    /// Adds a footprint and the interaction inside it.
    #[must_use]
    pub fn region(mut self, footprint: Aperture, interaction: Arc<dyn Interaction>) -> Self {
        self.regions.push((footprint, interaction));
        self
    }

    /// The interaction at local (x, y) mm.
    #[must_use]
    pub fn resolve(&self, x_mm: f64, y_mm: f64) -> &Arc<dyn Interaction> {
        self.regions
            .iter()
            .find(|(aperture, _)| aperture.contains(x_mm, y_mm))
            .map_or(&self.default, |(_, interaction)| interaction)
    }

    /// Number of regions.
    #[must_use]
    pub fn len(&self) -> usize {
        self.regions.len()
    }

    /// Whether there are no regions.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.regions.is_empty()
    }
}

impl Interaction for Regional {
    fn regions(&self) -> &[(Aperture, Arc<dyn Interaction>)] {
        &self.regions
    }

    fn coating_arc(&self) -> Option<Arc<dyn taffeta_core::Coating>> {
        self.default.coating_arc()
    }

    fn interact(&self, ctx: &Context<'_>, out: &mut Vec<Branch>) {
        let p = ctx.hit.point;
        let inner = self.resolve(p.x, p.y);
        // The region is the only thing that knows which interaction a ray met,
        // so it — not the surface — resolves the coating: it hands the
        // sub-interaction a context whose coating is the region's, falling back
        // to the face's, exactly as `Surface::interact` combines the two. The
        // trait stays hit-free, and a region can be coated or left bare.
        let coating = inner.coating().or(ctx.coating);
        inner.interact(&Context { coating, ..*ctx }, out);
    }

    /// The default's paraxial power: a region set has no single paraxial
    /// behaviour, and paraxial tracing is not part of this engine.
    fn paraxial_power(&self, curvature: f64, n1: f64, n2: f64, wavelength_nm: f64) -> f64 {
        self.default.paraxial_power(curvature, n1, n2, wavelength_nm)
    }

    /// A region set decides per hit, which is what composite means.
    fn kind(&self) -> InteractionKind {
        InteractionKind::Composite
    }

    /// The kind of the region the hit fell in, which is the kind of the
    /// interaction that made its branches.
    ///
    /// A regional face is a grating over its footprint and a bare interface
    /// elsewhere, and a polarization trace has to know which: the amplitudes
    /// behind an order are the efficiencies it was emitted with, not the
    /// Fresnel reflectivity of the face it rides over
    /// ([`InteractionKind::Composite`] says only that the face is both).
    fn kind_at(&self, point: &Vec3) -> InteractionKind {
        self.resolve(point.x, point.y).kind()
    }

    fn region_at(&self, point: &Vec3) -> usize {
        self.regions
            .iter()
            .position(|(aperture, _)| aperture.contains(point.x, point.y))
            .map_or(0, |idx| idx + 1)
    }

    fn kind_and_region_at(&self, point: &Vec3) -> (InteractionKind, usize) {
        for (idx, (aperture, interaction)) in self.regions.iter().enumerate() {
            if aperture.contains(point.x, point.y) {
                return (interaction.kind(), idx + 1);
            }
        }
        (self.default.kind(), 0)
    }

    fn interact_with_region(&self, ctx: &Context<'_>, out: &mut Vec<Branch>) -> (InteractionKind, usize) {
        let p = ctx.hit.point;
        for (idx, (aperture, interaction)) in self.regions.iter().enumerate() {
            if aperture.contains(p.x, p.y) {
                let coating = interaction.coating().or(ctx.coating);
                interaction.interact(&Context { coating, ..*ctx }, out);
                return (interaction.kind(), idx + 1);
            }
        }
        let coating = self.default.coating().or(ctx.coating);
        self.default.interact(&Context { coating, ..*ctx }, out);
        (self.default.kind(), 0)
    }

    /// Whether the default folds the axis; a paraxial model needs one answer,
    /// and the default is the interaction outside every region.
    fn is_reflective(&self) -> bool {
        self.default.is_reflective()
    }
}

/// The guided-grating preset: a [`Diffractive`] whose order 0 is the guided
/// term of a face a guided beam also reflects from.
///
/// The physics is entirely the core type's. Order 0 continues by plain
/// refraction or total internal reflection, every other listed order is
/// diffracted out with its own weight, and an order whose momentum does not fit
/// is never emitted — the whole waveguide loop, expressible in core through
/// [`Diffractive::guided_order0`]. All this wrapper adds is the pair of
/// constructors that fill that flag in: order 0 carries `1 − Σ` of the
/// efficiencies of the orders that really leave, and the guided branch is
/// primary, so a trace follows it. Unwrap it with
/// [`GuidedGrating::diffractive`] to hold the core type directly.
///
/// Order numbers are taken as given and must not repeat; use `-1` on an
/// out-coupler to send the guided beam out of the plate and `+1` on an
/// in-coupler to send the incident beam into it, the usual pairing for a
/// grating vector along the propagation direction.
#[derive(Debug, Clone)]
pub struct GuidedGrating(Diffractive);

impl GuidedGrating {
    /// A transmission grating emitting `orders` with the given efficiency; the
    /// difference goes back into the guided order 0.
    #[must_use]
    pub fn new(phase: Arc<dyn PhaseProfile>, orders: Vec<i32>, efficiency: Arc<dyn OrderEfficiency>) -> Self {
        Self(Diffractive {
            phase,
            side: Side::Transmit,
            design_order: 0,
            orders,
            efficiency: Some(efficiency),
            guided_order0: true,
        })
    }

    /// A transmission grating with a fixed efficiency per order, as
    /// `(order, efficiency)` pairs.
    #[must_use]
    pub fn with_table(phase: Arc<dyn PhaseProfile>, orders: Vec<(i32, f64)>) -> Self {
        let numbers = orders.iter().map(|&(order, _)| order).collect();
        Self::new(phase, numbers, Arc::new(TableEfficiency { orders }))
    }

    /// The core interaction this preset configures.
    #[must_use]
    pub fn diffractive(&self) -> &Diffractive {
        &self.0
    }
}

impl Interaction for GuidedGrating {
    fn diffractive(&self) -> Option<&Diffractive> {
        Some(self.diffractive())
    }

    fn interact(&self, ctx: &Context<'_>, out: &mut Vec<Branch>) {
        self.0.interact(ctx, out);
    }

    fn paraxial_power(&self, curvature: f64, n1: f64, n2: f64, wavelength_nm: f64) -> f64 {
        self.0.paraxial_power(curvature, n1, n2, wavelength_nm)
    }

    fn kind(&self) -> InteractionKind {
        self.0.kind()
    }

    fn coating(&self) -> Option<&dyn taffeta_core::Coating> {
        self.0.coating()
    }

    fn coating_arc(&self) -> Option<Arc<dyn taffeta_core::Coating>> {
        self.0.coating_arc()
    }

    fn is_reflective(&self) -> bool {
        self.0.is_reflective()
    }
}

/// A position-dependent efficiency profile along a face.
///
/// The units are the face's local millimetres, and the value is an efficiency
/// (or an efficiency multiplier, see [`GradeMode`]). A 2-D profile is an
/// implementation of this trait; nothing else in the engine changes.
pub trait GradedProfile: Send + Sync + core::fmt::Debug {
    /// The profile value at local (x, y) mm.
    fn at(&self, x_mm: f64, y_mm: f64) -> f64;
}

/// A profile that is the same everywhere.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UniformProfile(pub f64);

impl GradedProfile for UniformProfile {
    fn at(&self, _x_mm: f64, _y_mm: f64) -> f64 {
        self.0
    }
}

/// A profile linear in x between two samples, clamped outside them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LinearRamp {
    /// x in mm and the profile value there, at the low end.
    pub from: (f64, f64),
    /// x in mm and the profile value there, at the high end.
    pub to: (f64, f64),
}

impl LinearRamp {
    /// A ramp from `(x0, v0)` to `(x1, v1)`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `x1 == x0` or any value is not finite.
    pub fn new(from: (f64, f64), to: (f64, f64)) -> Result<Self> {
        let ramp = Self { from, to };
        if !(from.0.is_finite() && from.1.is_finite() && to.0.is_finite() && to.1.is_finite()) {
            return Err(Error::InvalidParameter("linear ramp samples must be finite".into()));
        }
        if (to.0 - from.0).abs() < f64::EPSILON {
            return Err(Error::InvalidParameter("linear ramp ends coincide in x".into()));
        }
        Ok(ramp)
    }
}

impl GradedProfile for LinearRamp {
    fn at(&self, x_mm: f64, _y_mm: f64) -> f64 {
        let (x0, v0) = self.from;
        let (x1, v1) = self.to;
        let t = ((x_mm - x0) / (x1 - x0)).clamp(0.0, 1.0);
        v0 + (v1 - v0) * t
    }
}

/// A profile tabulated against local x, linearly interpolated, clamped outside.
///
/// This is how a measured or optimised out-coupler profile enters the engine:
/// sample the coupler at the x positions where the guided beam actually hits
/// and the map follows.
#[derive(Debug, Clone, PartialEq)]
pub struct Table1D {
    /// Sample positions in mm, strictly ascending.
    pub x_mm: Vec<f64>,
    /// Profile values at the samples.
    pub efficiency: Vec<f64>,
}

impl Table1D {
    /// A table from matching samples.
    ///
    /// # Errors
    /// [`Error::ShapeMismatch`] if the lists differ in length or are empty;
    /// [`Error::InvalidParameter`] if the positions are not strictly
    /// ascending or a value is not finite.
    pub fn new(x_mm: Vec<f64>, efficiency: Vec<f64>) -> Result<Self> {
        if x_mm.len() != efficiency.len() {
            return Err(Error::ShapeMismatch(format!(
                "{} positions against {} values",
                x_mm.len(),
                efficiency.len()
            )));
        }
        if x_mm.is_empty() {
            return Err(Error::ShapeMismatch("empty profile table".into()));
        }
        if !x_mm.iter().chain(efficiency.iter()).all(|v| v.is_finite()) {
            return Err(Error::InvalidParameter("profile samples must be finite".into()));
        }
        if x_mm.windows(2).any(|w| w[1] <= w[0]) {
            return Err(Error::InvalidParameter(
                "profile positions must be strictly ascending".into(),
            ));
        }
        Ok(Self { x_mm, efficiency })
    }
}

impl GradedProfile for Table1D {
    fn at(&self, x_mm: f64, _y_mm: f64) -> f64 {
        let n = self.x_mm.len();
        if n == 0 {
            return 0.0;
        }
        if x_mm <= self.x_mm[0] {
            return self.efficiency[0];
        }
        if x_mm >= self.x_mm[n - 1] {
            return self.efficiency[n - 1];
        }
        // `partition_point` gives the first index whose sample exceeds `x`.
        let hi = self.x_mm.partition_point(|&s| s <= x_mm);
        let lo = hi - 1;
        let (x0, x1) = (self.x_mm[lo], self.x_mm[hi]);
        let t = (x_mm - x0) / (x1 - x0);
        self.efficiency[lo] + (self.efficiency[hi] - self.efficiency[lo]) * t
    }
}

/// A profile tabulated on a regular (x, y) grid, bilinearly interpolated,
/// clamped outside the grid.
///
/// The samples are the corners of a rectangular grid: `x_mm` is strictly
/// ascending along the first axis, `y_mm` along the second, and
/// `efficiency[iy * x_mm.len() + ix]` is the value at `(x_mm[ix], y_mm[iy])`
/// (row-major, y outer). Between four samples the value is the bilinear
/// interpolant, which reproduces a plane exactly and is continuous across cell
/// boundaries.
///
/// Outside the grid the value is **clamped** to the nearest edge sample, the
/// same rule [`Table1D`] uses: a hit just past the last sample keeps the last
/// efficiency instead of dropping to zero, so a footprint slightly larger than
/// the tabulated area cannot silently switch the out-coupler off.
#[derive(Debug, Clone, PartialEq)]
pub struct Table2D {
    /// Sample positions along x in mm, strictly ascending.
    pub x_mm: Vec<f64>,
    /// Sample positions along y in mm, strictly ascending.
    pub y_mm: Vec<f64>,
    /// Profile values, row-major with `x_mm.len()` values per row.
    pub efficiency: Vec<f64>,
}

impl Table2D {
    /// A table from a rectangular grid of samples.
    ///
    /// # Errors
    /// [`Error::ShapeMismatch`] if a grid axis is empty or `efficiency` is not
    /// `x_mm.len() * y_mm.len()` long; [`Error::InvalidParameter`] if an axis
    /// is not strictly ascending or a value is not finite.
    pub fn new(x_mm: Vec<f64>, y_mm: Vec<f64>, efficiency: Vec<f64>) -> Result<Self> {
        if x_mm.is_empty() || y_mm.is_empty() {
            return Err(Error::ShapeMismatch("empty profile grid".into()));
        }
        let expected = x_mm.len() * y_mm.len();
        if efficiency.len() != expected {
            return Err(Error::ShapeMismatch(format!(
                "{} values for a {} × {} grid ({expected} expected)",
                efficiency.len(),
                x_mm.len(),
                y_mm.len()
            )));
        }
        if !x_mm
            .iter()
            .chain(y_mm.iter())
            .chain(efficiency.iter())
            .all(|v| v.is_finite())
        {
            return Err(Error::InvalidParameter("profile samples must be finite".into()));
        }
        if x_mm.windows(2).any(|w| w[1] <= w[0]) || y_mm.windows(2).any(|w| w[1] <= w[0]) {
            return Err(Error::InvalidParameter(
                "profile positions must be strictly ascending".into(),
            ));
        }
        Ok(Self { x_mm, y_mm, efficiency })
    }

    /// A profile that is `value` everywhere on a `nx × ny` grid spanning
    /// `[x0, x1] × [y0, y1]`, with the same values: the 2-D counterpart of a
    /// constant coupler.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if an axis is not finite or has no extent,
    /// or `value` is not finite; [`Error::ShapeMismatch`] if a count is below
    /// two.
    pub fn uniform(x0: f64, x1: f64, y0: f64, y1: f64, nx: usize, ny: usize, value: f64) -> Result<Self> {
        if nx < 2 || ny < 2 {
            return Err(Error::ShapeMismatch(
                "a grid needs at least two samples per axis".into(),
            ));
        }
        let xs = sample_line(x0, x1, nx, "x")?;
        let ys = sample_line(y0, y1, ny, "y")?;
        let efficiency = vec![value; nx * ny];
        Self::new(xs, ys, efficiency)
    }

    /// The value at one grid node, or `None` if the indices are out of range.
    #[must_use]
    pub fn at_node(&self, ix: usize, iy: usize) -> Option<f64> {
        if ix >= self.x_mm.len() || iy >= self.y_mm.len() {
            return None;
        }
        self.efficiency.get(iy * self.x_mm.len() + ix).copied()
    }

    /// The bracketing indices and the fraction between them for one axis.
    fn bracket(samples: &[f64], value: f64) -> (usize, usize, f64) {
        let last = samples.len() - 1;
        if value <= samples[0] {
            return (0, 0, 0.0);
        }
        if value >= samples[last] {
            return (last, last, 0.0);
        }
        // The first sample strictly beyond `value` brackets it from above.
        let hi = samples.partition_point(|&s| s <= value);
        let lo = hi - 1;
        let (a, b) = (samples[lo], samples[hi]);
        (lo, hi, (value - a) / (b - a))
    }
}

impl GradedProfile for Table2D {
    fn at(&self, x_mm: f64, y_mm: f64) -> f64 {
        let (ix0, ix1, fx) = Self::bracket(&self.x_mm, x_mm);
        let (iy0, iy1, fy) = Self::bracket(&self.y_mm, y_mm);
        let stride = self.x_mm.len();
        let v00 = self.efficiency[iy0 * stride + ix0];
        let v10 = self.efficiency[iy0 * stride + ix1];
        let v01 = self.efficiency[iy1 * stride + ix0];
        let v11 = self.efficiency[iy1 * stride + ix1];
        let low = v00 + (v10 - v00) * fx;
        let high = v01 + (v11 - v01) * fx;
        low + (high - low) * fy
    }
}

/// A regular sample line from `from` to `to` in `count` steps.
fn sample_line(from: f64, to: f64, count: usize, what: &str) -> Result<Vec<f64>> {
    if !(from.is_finite() && to.is_finite()) {
        return Err(Error::InvalidParameter(format!("profile {what} range must be finite")));
    }
    if (to - from).abs() < f64::EPSILON {
        return Err(Error::InvalidParameter(format!("profile {what} range has no extent")));
    }
    #[allow(clippy::cast_precision_loss)]
    let last = (count - 1) as f64;
    Ok((0..count)
        .map(|i| {
            #[allow(clippy::cast_precision_loss)]
            let t = i as f64 / last;
            from + (to - from) * t
        })
        .collect())
}

/// A separable profile: an x profile times a y profile.
///
/// `at(x, y)` is `x_profile.at(x, y) * y_profile.at(y, x)`: each factor is
/// queried so that its *first* argument is the coordinate it varies along, so a
/// 1-D factor ([`LinearRamp`], [`Table1D`], which read the first argument and
/// ignore the second) works on either axis. This is the cheap 2-D profile when
/// the measured or optimised out-coupler factorises, and it needs no table: a
/// linear ramp along the propagation direction already is one.
///
/// # Errors
/// None: the product of two profiles is a profile. A factor outside `[0, 1]`
/// makes the product leave the range too; [`GradedEfficiency`] clamps the
/// result it uses.
#[derive(Debug, Clone)]
pub struct SeparableProfile {
    /// Profile along x, queried as `at(x, y)`.
    pub x: Arc<dyn GradedProfile>,
    /// Profile along y, queried as `at(y, x)`.
    pub y: Arc<dyn GradedProfile>,
}

impl SeparableProfile {
    /// The product of an x profile and a y profile.
    #[must_use]
    pub fn new(x: Arc<dyn GradedProfile>, y: Arc<dyn GradedProfile>) -> Self {
        Self { x, y }
    }
}

impl GradedProfile for SeparableProfile {
    fn at(&self, x_mm: f64, y_mm: f64) -> f64 {
        self.x.at(x_mm, y_mm) * self.y.at(y_mm, x_mm)
    }
}

/// How a [`GradedEfficiency`] combines the profile with the base model.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum GradeMode {
    /// The profile *is* the efficiency of the graded order.
    #[default]
    Replace,
    /// The profile multiplies the base model's efficiency.
    Scale,
}

/// An efficiency whose value for one order follows a profile along the face.
///
/// The graded order is read from `ctx.hit.point`, i.e. in the surface's local
/// frame — the same frame the region footprints use. Other orders come from
/// the base model, or are zero when there is none.
#[derive(Debug, Clone)]
pub struct GradedEfficiency {
    /// Profile along the face, in local mm.
    pub profile: Arc<dyn GradedProfile>,
    /// The order the profile applies to.
    pub order: i32,
    /// How the profile and the base model combine.
    pub mode: GradeMode,
    /// Model for the other orders; `None` gives them zero.
    pub base: Option<Arc<dyn OrderEfficiency>>,
}

impl GradedEfficiency {
    /// A model that replaces `order`'s efficiency with `profile`.
    #[must_use]
    pub fn replacing(profile: Arc<dyn GradedProfile>, order: i32) -> Self {
        Self {
            profile,
            order,
            mode: GradeMode::Replace,
            base: None,
        }
    }

    /// A model that scales `order`'s efficiency by `profile`.
    #[must_use]
    pub fn scaling(profile: Arc<dyn GradedProfile>, order: i32, base: Arc<dyn OrderEfficiency>) -> Self {
        Self {
            profile,
            order,
            mode: GradeMode::Scale,
            base: Some(base),
        }
    }
}

impl OrderEfficiency for GradedEfficiency {
    fn efficiency(&self, order: i32, side: Side, ctx: &Context<'_>) -> f64 {
        let base = self.base.as_ref().map_or_else(
            || f64::from(i32::from(order == self.order)),
            |model| model.efficiency(order, side, ctx),
        );
        if order != self.order {
            return base.clamp(0.0, 1.0);
        }
        let p = ctx.hit.point;
        let value = match self.mode {
            GradeMode::Replace => self.profile.at(p.x, p.y),
            GradeMode::Scale => base * self.profile.at(p.x, p.y),
        };
        value.clamp(0.0, 1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use taffeta_core::coating::IdealCoating;
    use taffeta_core::fresnel::Index;
    use taffeta_core::geometry::Conic;
    use taffeta_core::interaction::{Coated, Refractive, TableEfficiency};
    use taffeta_core::nalgebra::Complex;
    use taffeta_core::phase::LinearGrating;
    use taffeta_core::{BranchKind, Hit, Ray, Surface, Vec3};

    fn re(n: f64) -> Index {
        Complex::new(n, 0.0)
    }

    fn graded_value(model: &GradedEfficiency, x: f64, order: i32) -> f64 {
        let hit = Hit {
            t: 0.0,
            point: Vec3::new(x, 0.0, 0.0),
            normal: Vec3::z(),
            front_face: true,
        };
        let ctx = Context {
            direction: Vec3::new(0.0, 0.0, 1.0),
            hit: &hit,
            n1: re(1.5),
            n2: re(1.0),
            wavelength_nm: 532.0,
            coating: None,
            answer: taffeta_core::interaction::Answer::Powers,
        };
        model.efficiency(order, Side::Transmit, &ctx)
    }

    fn outgoing(branches: &[Branch], order: i32) -> Option<&Branch> {
        branches
            .iter()
            .find(|b| matches!(b.kind, BranchKind::Diffracted { order: o, .. } if o == order))
    }

    #[test]
    fn regional_resolves_by_local_point() {
        let inner: Arc<dyn Interaction> = Arc::new(GuidedGrating::with_table(
            Arc::new(LinearGrating::along_x(380e-6)),
            vec![(-1, 0.4)],
        ));
        let default: Arc<dyn Interaction> = Arc::new(taffeta_core::interaction::Refractive::default());
        let regional = Regional::new(default).region(Aperture::rectangular(2.0, 2.0), inner.clone());
        assert!(Arc::ptr_eq(regional.resolve(1.0, 0.0), &inner));
        assert!(!Arc::ptr_eq(regional.resolve(3.0, 0.0), &inner));
        assert_eq!(regional.len(), 1);
        assert!(!regional.is_empty());
    }

    #[test]
    fn guided_grating_emits_order_minus_one_and_a_tir() {
        // A guided ray inside n = 1.8 at n sin θ = λ/Λ = 1.4 (of tangential
        // momentum) hitting a grating of the same period it was coupled in by.
        let (period_mm, lambda_mm): (f64, f64) = (380e-6, 532e-6);
        let sin_t = lambda_mm / period_mm / 1.8;
        let cos_t = (1.0 - sin_t * sin_t).sqrt();
        let d = Vec3::new(sin_t, 0.0, cos_t);
        let hit = Hit {
            t: 0.0,
            point: Vec3::zeros(),
            normal: Vec3::new(0.0, 0.0, -1.0),
            front_face: true,
        };
        let eff = Arc::new(TableEfficiency {
            orders: vec![(-1, 0.4)],
        });
        let grating = GuidedGrating::new(Arc::new(LinearGrating::along_x(period_mm)), vec![-1], eff);
        let ctx = Context {
            direction: d,
            hit: &hit,
            n1: re(1.8),
            n2: re(1.0),
            wavelength_nm: 532.0,
            coating: None,
            answer: taffeta_core::interaction::Answer::Powers,
        };
        let mut out = Vec::new();
        grating.interact(&ctx, &mut out);
        assert_eq!(out.len(), 2);
        assert_eq!(out[0].kind, BranchKind::TotalInternalReflection);
        assert!((out[0].weight - 0.6).abs() < 1e-12);
        let order = outgoing(&out, -1).map(|b| b.direction).unwrap_or_default();
        assert!((order.x).abs() < 1e-9, "out-coupled order leaves normal to the face");
        assert!((order.z - 1.0).abs() < 1e-9);
    }

    #[test]
    fn guided_grating_drops_an_evanescent_order() {
        // Period far too short for the index: the order has no direction.
        // n sin θ = 1.08 > 1, so the guided term is a TIR.
        let d = Vec3::new(0.6, 0.0, 0.8);
        let hit = Hit {
            t: 0.0,
            point: Vec3::zeros(),
            normal: Vec3::new(0.0, 0.0, -1.0),
            front_face: true,
        };
        let grating = GuidedGrating::with_table(Arc::new(LinearGrating::along_x(50e-6)), vec![(-1, 0.4)]);
        let ctx = Context {
            direction: d,
            hit: &hit,
            n1: re(1.8),
            n2: re(1.0),
            wavelength_nm: 532.0,
            coating: None,
            answer: taffeta_core::interaction::Answer::Powers,
        };
        let mut out = Vec::new();
        grating.interact(&ctx, &mut out);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].kind, BranchKind::TotalInternalReflection);
        assert!((out[0].weight - 1.0).abs() < 1e-12);
    }

    #[test]
    fn table_profile_interpolates_and_clamps() -> Result<()> {
        let table = Table1D::new(vec![0.0, 1.0, 2.0], vec![0.1, 0.5, 0.2])?;
        assert!((table.at(-5.0, 0.0) - 0.1).abs() < 1e-15);
        assert!((table.at(0.5, 0.0) - 0.3).abs() < 1e-15);
        assert!((table.at(1.0, 0.0) - 0.5).abs() < 1e-15);
        assert!((table.at(7.0, 0.0) - 0.2).abs() < 1e-15);
        assert!(Table1D::new(vec![1.0, 0.0], vec![0.0, 1.0]).is_err());
        assert!(Table1D::new(vec![0.0], vec![0.0, 1.0]).is_err());
        Ok(())
    }

    /// A 3 × 2 grid whose values are a plane, `0.1 + 0.2·x + 0.4·y`, so every
    /// bilinear interpolant is exact and the test knows the answer everywhere.
    fn plane_table() -> Result<Table2D> {
        let xs = vec![0.0, 1.0, 2.0];
        let ys = vec![0.0, 2.0];
        let mut values = Vec::new();
        for y in &ys {
            for x in &xs {
                values.push(0.1 + 0.2 * x + 0.4 * y);
            }
        }
        Table2D::new(xs, ys, values)
    }

    #[test]
    fn table_2d_is_exact_at_its_nodes() -> Result<()> {
        let table = plane_table()?;
        for (iy, y) in [0.0, 2.0].iter().enumerate() {
            for (ix, x) in [0.0, 1.0, 2.0].iter().enumerate() {
                let node = table.at_node(ix, iy).ok_or(Error::InvalidParameter("node".into()))?;
                assert!((table.at(*x, *y) - node).abs() < 1e-15, "node ({ix}, {iy})");
                assert!((node - (0.1 + 0.2 * x + 0.4 * y)).abs() < 1e-15);
            }
        }
        assert!(table.at_node(3, 0).is_none());
        assert!(table.at_node(0, 2).is_none());
        Ok(())
    }

    #[test]
    fn table_2d_interpolates_bilinearly_between_nodes() -> Result<()> {
        let table = plane_table()?;
        // Halfway in x between 0 and 1, at the y = 0 edge: 0.1 + 0.1.
        assert!((table.at(0.5, 0.0) - 0.2).abs() < 1e-15);
        // A quarter of the way across the cell in x, a quarter in y:
        // 0.1 + 0.05 + 0.2.
        assert!((table.at(0.25, 0.5) - 0.35).abs() < 1e-15);
        // And the centre of a cell is the mean of its four corners.
        let corners = [
            table.at(0.0, 0.0),
            table.at(1.0, 0.0),
            table.at(0.0, 2.0),
            table.at(1.0, 2.0),
        ];
        assert!((table.at(0.5, 1.0) - corners.iter().sum::<f64>() / 4.0).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn table_2d_clamps_outside_the_grid() -> Result<()> {
        let table = plane_table()?;
        // X below the first sample keeps the x = 0 value, y is still free.
        assert!((table.at(-4.0, 1.0) - 0.5).abs() < 1e-15);
        // Beyond both, the far corner.
        assert!((table.at(9.0, 9.0) - 1.3).abs() < 1e-15);
        assert!((table.at(-1.0, -1.0) - 0.1).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn table_2d_rejects_malformed_grids() {
        assert!(Table2D::new(vec![0.0, 1.0], vec![0.0], vec![0.0, 1.0]).is_ok());
        // The value count must be x × y.
        assert!(Table2D::new(vec![0.0, 1.0], vec![0.0, 1.0], vec![0.0, 1.0]).is_err());
        // Empty axes.
        assert!(Table2D::new(Vec::new(), vec![0.0], Vec::new()).is_err());
        assert!(Table2D::new(vec![0.0], Vec::new(), Vec::new()).is_err());
        // Not strictly ascending, and not finite.
        assert!(Table2D::new(vec![1.0, 0.0], vec![0.0], vec![0.0, 1.0]).is_err());
        assert!(Table2D::new(vec![0.0, 1.0], vec![0.0, 0.0], vec![0.1; 4]).is_err());
        assert!(Table2D::new(vec![0.0, f64::NAN], vec![0.0], vec![0.1; 2]).is_err());
        assert!(Table2D::uniform(0.0, 1.0, 0.0, 1.0, 1, 4, 0.5).is_err());
        assert!(Table2D::uniform(0.0, 0.0, 0.0, 1.0, 2, 2, 0.5).is_err());
    }

    #[test]
    fn table_2d_uniform_is_flat() -> Result<()> {
        let table = Table2D::uniform(-2.0, 3.0, -1.0, 1.0, 6, 4, 0.35)?;
        assert_eq!(table.efficiency.len(), 24);
        assert!((table.at(0.0, 0.0) - 0.35).abs() < 1e-15);
        assert!((table.at(-2.0, -1.0) - 0.35).abs() < 1e-15);
        assert!((table.at(3.0, 1.0) - 0.35).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn a_separable_profile_is_the_product_of_its_factors() -> Result<()> {
        let ramp = Arc::new(LinearRamp::new((0.0, 0.2), (10.0, 1.0))?);
        let table = Arc::new(Table1D::new(vec![-2.0, 2.0], vec![0.5, 1.0])?);
        let profile = SeparableProfile::new(ramp, table);
        // The 1-D factors read their first argument, so the ramp follows x and
        // the table follows y.
        assert!((profile.at(5.0, 0.0) - 0.6 * 0.75).abs() < 1e-15);
        assert!((profile.at(0.0, 2.0) - 0.2 * 1.0).abs() < 1e-15);
        assert!((profile.at(10.0, -2.0) - 1.0 * 0.5).abs() < 1e-15);
        // A factor that is constant along y leaves only the x ramp.
        let flat = SeparableProfile::new(
            Arc::new(LinearRamp::new((0.0, 0.2), (10.0, 1.0))?),
            Arc::new(UniformProfile(1.0)),
        );
        assert!((flat.at(5.0, -7.0) - 0.6).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn a_2d_table_reaches_a_graded_efficiency() -> Result<()> {
        // The profile is read at the hit point in the face's frame, and the 2-D
        // table varies along both axes, so the same order gets two different
        // efficiencies at two different hits.
        let table = Table2D::new(vec![0.0, 10.0], vec![0.0, 10.0], vec![0.1, 0.3, 0.5, 0.9])?;
        let graded = GradedEfficiency::replacing(Arc::new(table), -1);
        assert!((graded_value(&graded, 0.0, -1) - 0.1).abs() < 1e-15);
        assert!((graded_value(&graded, 10.0, -1) - 0.3).abs() < 1e-15);
        // Halfway along x at y = 0: the bilinear mix of 0.1 and 0.3.
        assert!((graded_value(&graded, 5.0, -1) - 0.2).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn graded_efficiency_reads_the_hit_point() -> Result<()> {
        let ramp = Arc::new(LinearRamp::new((0.0, 0.1), (10.0, 0.9))?);
        let graded = GradedEfficiency::replacing(ramp, -1);
        assert!((graded_value(&graded, 5.0, -1) - 0.5).abs() < 1e-12);
        assert!((graded_value(&graded, 2.5, -1) - 0.3).abs() < 1e-12);
        // Ungraded orders fall back to the (absent) base model.
        assert!(graded_value(&graded, 5.0, 1).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn a_region_carries_its_own_coating() -> Result<()> {
        // One face, two footprints: an AR-coated plain region and a bare
        // grating region. The power split follows the hit point because the
        // region set resolves the coating, not the surface.
        let ar: Arc<dyn Interaction> = Arc::new(Coated::new(
            Arc::new(Refractive { branching: true }),
            Arc::new(IdealCoating::splitter(0.01)),
        ));
        let grating: Arc<dyn Interaction> = Arc::new(GuidedGrating::with_table(
            Arc::new(LinearGrating::along_x(380e-6)),
            vec![(-1, 0.4)],
        ));
        let regional = Regional::new(ar).region(Aperture::rectangular(2.0, 2.0), grating);
        let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(regional));
        assert!(surface.coating.is_none(), "the split can only come from the region");
        let ray = |x: f64| Ray::new(Vec3::new(x, 0.0, -1.0), Vec3::z(), 532.0, 1.0);
        let trace_at = |x: f64| -> Result<Vec<taffeta_core::Outgoing>> {
            let mut out = Vec::new();
            surface.trace(&ray(x)?, 1e-9, re(1.0), re(1.5), &mut out)?;
            Ok(out)
        };

        // Outside the footprint: the AR coating splits the two branches.
        let plain = trace_at(5.0)?;
        assert_eq!(plain.len(), 2);
        assert_eq!(plain[0].kind, BranchKind::Refracted);
        assert!((plain[0].ray.energy - 0.99).abs() < 1e-12);
        assert_eq!(plain[1].kind, BranchKind::Reflected);
        assert!((plain[1].ray.energy - 0.01).abs() < 1e-12);

        // Inside it: the grating's own branches, no Fresnel split at all.
        let coupled = trace_at(0.0)?;
        assert_eq!(coupled.len(), 2);
        assert_eq!(coupled[0].kind, BranchKind::Refracted);
        assert!((coupled[0].ray.energy - 0.6).abs() < 1e-12);
        assert_eq!(
            coupled[1].kind,
            BranchKind::Diffracted {
                order: -1,
                side: Side::Transmit
            }
        );
        assert!((coupled[1].ray.energy - 0.4).abs() < 1e-12);

        // Without the region's coating the same plain hit splits by the bare
        // interface's Fresnel 4 %, so the 1 % above really came from the region.
        let bare: Arc<dyn Interaction> = Arc::new(Refractive { branching: true });
        let uncoated = Surface::new(
            Arc::new(Conic::plane()),
            Arc::new(Regional::new(bare).region(
                Aperture::rectangular(2.0, 2.0),
                Arc::new(GuidedGrating::with_table(
                    Arc::new(LinearGrating::along_x(380e-6)),
                    vec![(-1, 0.4)],
                )),
            )),
        );
        let mut out = Vec::new();
        uncoated.trace(&ray(5.0)?, 1e-9, re(1.0), re(1.5), &mut out)?;
        assert_eq!(out.len(), 2);
        assert!((out[0].ray.energy - 0.96).abs() < 1e-12, "{}", out[0].ray.energy);
        assert_eq!(out[1].kind, BranchKind::Reflected);
        assert!((out[1].ray.energy - 0.04).abs() < 1e-12, "{}", out[1].ray.energy);
        Ok(())
    }
}
