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
//! A refracting surface without a coating is the bare interface: its primary
//! branch carries the unpolarized Fresnel transmittance, never an ideal 1. With
//! a coating, the primary branch carries the coating's R or T. `branching`
//! interactions also emit the other part as a secondary branch. A mirror
//! without a coating is an ideal mirror (an explicit modelling choice: a mirror
//! between equal media has no Fresnel answer); diffractive orders carry their
//! efficiencies.
//!
//! Total internal reflection is a branch, never an error.
//!
//! An interaction also says *what* it does ([`Interaction::kind`]), so a
//! sequential model or a report can branch on it without tracing, and it may
//! carry its own [`Coating`], which [`Surface::interact`](crate::surface::Surface::interact)
//! prefers over the surface's. That is how one face carries regions that need
//! different coatings.
//!
//! # One interface evaluation, and what it carries
//!
//! A branch's weight *is* the interface's two channel powers averaged, so every
//! refracting or reflecting interaction evaluates its interface once
//! ([`Context::interface_into`], or [`Context::interface_power`] when only the
//! powers are wanted) and carries what it learned on the [`Branch`]'s
//! [`InterfaceAnswer`]. The amplitudes ride along when the trace will read them —
//! a polarization trace says so with [`Context::answer`] — which is what
//! lets [`branch_amplitudes`](crate::polarization::branch_amplitudes) answer
//! without asking the coating again.

use std::sync::Arc;

use crate::coating::Coating;
use crate::fresnel::{self, Index};
use crate::phase::PhaseProfile;
use crate::snell::{self, Bend, Side};
use crate::types::{Hit, Vec3};

/// What a trace reads from an interface: the powers alone, or the amplitudes too.
///
/// It is a property of the *trace*, chosen once when it starts and copied into
/// every [`Context`] it builds. A scalar trace reads only the branch weights,
/// and asking a coating with an expensive amplitude model for its field (a LUT
/// blends a second grid, a navette stack solves) would make it pay for a field
/// nobody reads. A polarization trace asks for both, and the interaction then
/// evaluates the interface once and carries the amplitudes on the branches.
///
/// Wrappers forward it for free: a regional interaction, a [`Coated`] wrapper
/// or a grating builds its inner context as `Context { coating, ..*ctx }`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum Answer {
    /// The channel powers only, which is all a scalar trace reads.
    #[default]
    Powers,
    /// The powers and the amplitudes, from one evaluation: what a polarization
    /// trace reads.
    PowersAndAmplitudes,
}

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
    /// What the trace reads from the interface; see [`Answer`].
    pub answer: Answer,
}

impl<'a> Context<'a> {
    /// A context that asks the interface for its powers only ([`Answer::Powers`]).
    #[must_use]
    #[inline]
    pub fn new(
        direction: Vec3,
        hit: &'a Hit,
        n1: Index,
        n2: Index,
        wavelength_nm: f64,
        coating: Option<&'a dyn Coating>,
    ) -> Self {
        Self {
            direction,
            hit,
            n1,
            n2,
            wavelength_nm,
            coating,
            answer: Answer::Powers,
        }
    }

    /// The same context, asking for the amplitudes too
    /// ([`Answer::PowersAndAmplitudes`]).
    #[must_use]
    #[inline]
    pub fn with_amplitudes(self) -> Self {
        Self {
            answer: Answer::PowersAndAmplitudes,
            ..self
        }
    }

    /// Whether the trace reads the amplitudes, so that a coated hit asks
    /// [`Coating::answer`] instead of [`Coating::response`].
    #[must_use]
    #[inline]
    pub fn wants_amplitudes(&self) -> bool {
        self.answer == Answer::PowersAndAmplitudes
    }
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

    /// The interface's channel powers: the coating's response when there is one,
    /// otherwise the bare interface's Fresnel split.
    ///
    /// These are the powers an interaction's branch weights are averages of, so
    /// every refracting or reflecting hit asks for them whether or not a
    /// polarization trace will; it is the door a scalar trace uses, because it
    /// returns 32 bytes rather than carrying a field.
    #[must_use]
    #[inline]
    pub fn interface_power(&self) -> fresnel::Power {
        self.coating.map_or_else(
            || fresnel::power(self.n1.re, self.n2, self.cos_i()),
            |c| c.response(self.cos_i(), self.wavelength_nm, self.n1, self.n2, self.hit.front_face),
        )
    }

    /// Unpolarized (R, T) of the interface: the coating's when there is one,
    /// otherwise the bare interface's Fresnel split. An uncoated glass face
    /// still reflects, so a refracting interaction never treats it as lossless.
    #[must_use]
    #[inline]
    pub fn interface_split(&self) -> (f64, f64) {
        let p = self.interface_power();
        (p.r(), p.t())
    }

    /// The interface's channel powers for this hit, and its amplitudes, written
    /// into `amplitudes`: **one** evaluation either way.
    ///
    /// On a bare interface the two come out of one
    /// [`fresnel::amplitudes_and_power`], which is the same work as the powers
    /// alone. On a coated one this is [`Coating::answer`], the fused door.
    /// [`Self::interface_power`] is the powers-only door a scalar trace asks
    /// instead, and the interaction chooses between them by
    /// [`Self::wants_amplitudes`].
    ///
    /// The amplitudes are an out-slot rather than half of a returned struct
    /// because the call is made through a trait object: a returned
    /// [`Amplitudes`](fresnel::Amplitudes) is 80 bytes, and 80 bytes through a
    /// vtable costs more than the second evaluation the fused door saves.
    #[inline]
    pub fn interface_into(&self, amplitudes: &mut Option<fresnel::Amplitudes>) -> fresnel::Power {
        match self.coating {
            Some(coating) => coating.answer(
                self.cos_i(),
                self.wavelength_nm,
                self.n1,
                self.n2,
                self.hit.front_face,
                amplitudes,
            ),
            None => {
                let (given, power) = fresnel::amplitudes_and_power(self.n1, self.n2, self.cos_i());
                *amplitudes = Some(given);
                power
            }
        }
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

/// What the interaction that produced a [`Branch`] already knows about its
/// interface: the power each channel carries, and the amplitude each applies
/// when the door that answered gave them.
///
/// A refracting or reflecting interaction has to evaluate the interface to have
/// a branch weight at all, because its weights *are* those two powers averaged.
/// Carrying that much lets
/// [`branch_amplitudes`](crate::polarization::branch_amplitudes) answer from it:
/// one interface evaluation per hit instead of one per branch and one per
/// coating door, which is where a polarization trace's Fresnel work went three
/// times over.
///
/// A coating is asked for its amplitudes only when the trace says it will read
/// them ([`Context::answer`]), so a `None` here means either that the trace is
/// scalar and nothing was asked, or that the coating has no amplitudes to give
/// (an idealized split, a bare power model) — which of the two
/// `branch_amplitudes` knows from the same context.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct InterfaceAnswer {
    /// This branch's two amplitudes — `(r_s, r_p)` on a reflected branch,
    /// `(t_s, t_p)` on a transmitted one — when the door that answered gave them.
    pub amplitudes: Option<(Index, Index)>,
    /// The interface's two channel powers.
    pub power: fresnel::Power,
}

impl InterfaceAnswer {
    /// The answer for one branch, from the powers the interaction was given and
    /// the amplitudes it was given with them, if any.
    #[must_use]
    #[inline]
    pub fn from_interface(power: fresnel::Power, amplitudes: Option<&fresnel::Amplitudes>, side: Side) -> Self {
        Self {
            amplitudes: amplitudes.map(|amplitudes| InterfaceAnswer::pair(amplitudes, side)),
            power,
        }
    }

    /// A powers-only answer: what a coating that was not asked for its
    /// amplitudes leaves behind.
    #[must_use]
    #[inline]
    pub fn coating(power: fresnel::Power) -> Self {
        Self {
            amplitudes: None,
            power,
        }
    }

    /// The `(s, p)` pair of `amplitudes` on `side`.
    #[must_use]
    #[inline]
    pub fn pair(amplitudes: &fresnel::Amplitudes, side: Side) -> (Index, Index) {
        match side {
            Side::Reflect => (amplitudes.rs, amplitudes.rp),
            Side::Transmit => (amplitudes.ts, amplitudes.tp),
        }
    }

    /// The power each channel carries on `side`: `(s, p)`.
    #[must_use]
    pub fn channel_powers(&self, side: Side) -> (f64, f64) {
        match side {
            Side::Reflect => (self.power.rs, self.power.rp),
            Side::Transmit => (self.power.ts, self.power.tp),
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
    /// What the interaction already knows about this branch's interface, when it
    /// had to evaluate it to make the weight; see [`InterfaceAnswer`].
    pub interface: Option<InterfaceAnswer>,
}

impl Branch {
    /// A branch with no interface behind it: a thin lens, a pass-through, an
    /// ideal mirror, a diffraction order.
    #[must_use]
    pub fn new(direction: Vec3, weight: f64, kind: BranchKind) -> Self {
        Self {
            direction,
            weight,
            kind,
            interface: None,
        }
    }
}

/// What an [`Interaction`] does with a ray.
///
/// This is the interrogable form of the trait, for models and reports that must
/// branch on a surface's physics without tracing it. [`InteractionKind::Composite`]
/// is the honest answer for a wrapper whose behaviour follows the hit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InteractionKind {
    /// Refracts into the far medium, or reflects on total internal reflection.
    Refract,
    /// Reflects specularly.
    Reflect,
    /// Diffracts into an order.
    Diffract,
    /// Acts as an ideal thin lens.
    ThinLens,
    /// Passes the ray through unchanged.
    PassThrough,
    /// Absorbs the ray.
    Absorb,
    /// Depends on the hit: a wrapper such as a regional interaction, which
    /// delegates to a different interaction per region.
    Composite,
}

/// Complete prescription of a built-in interaction supported by a batch solver.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SimpleInteraction {
    /// Snell refraction with total internal reflection.
    Refractive(Refractive),
    /// Specular reflection.
    Reflective(Reflective),
    /// Transmits the incoming direction unchanged.
    PassThrough,
    /// Removes the ray.
    Absorbing,
}

/// The physics of a surface.
pub trait Interaction: Send + Sync + core::fmt::Debug {
    /// Opts in to a batch solver with the supplied complete prescription.
    ///
    /// The description promises the built-in interaction's branch directions,
    /// ordering and weights, with an effective coating from this answer or the
    /// surface. A hit-dependent wrapper must return `None`.
    fn simple_interaction(&self) -> Option<(SimpleInteraction, Option<&dyn Coating>)> {
        None
    }

    /// Footprints and optical interactions for a surface with local regions.
    fn regions(&self) -> &[(crate::Aperture, Arc<dyn Interaction>)] {
        &[]
    }

    /// The diffraction prescription, when this interaction has one.
    fn diffractive(&self) -> Option<&Diffractive> {
        None
    }

    /// The focal length in mm when this interaction is an ideal [`ThinLens`].
    fn thin_lens_focal_length_mm(&self) -> Option<f64> {
        None
    }

    /// Appends the outgoing branches, primary first. Appending nothing means
    /// the ray is absorbed (stops, detectors) or blocked (evanescent order).
    fn interact(&self, ctx: &Context<'_>, out: &mut Vec<Branch>);

    /// Paraxial power in 1/mm for vertex curvature `c` between indices `n1`
    /// and `n2` (Zemax convention: a mirror has power `−2·n1·c`).
    fn paraxial_power(&self, curvature: f64, n1: f64, n2: f64, wavelength_nm: f64) -> f64;

    /// What this interaction does, for reports and for a model that must tell
    /// a diffractive surface from an absorber without tracing.
    ///
    /// The default is [`InteractionKind::Composite`]: an interaction that
    /// cannot answer without the hit is exactly one whose behaviour depends on
    /// it. Every interaction in this crate overrides it.
    fn kind(&self) -> InteractionKind {
        InteractionKind::Composite
    }

    /// [`Interaction::kind`] for the hit at `point`, in the surface's local
    /// frame.
    ///
    /// A [`Composite`](InteractionKind::Composite) interaction's behaviour
    /// depends on the hit, and its surface-wide [`kind`](Interaction::kind) —
    /// what a report prints without tracing — is not enough for a model that has
    /// to *apply* the hit: the amplitudes behind a branch are the amplitudes of
    /// the interaction that made it, so a regional face is diffractive over its
    /// grating footprint and a bare interface elsewhere, and a branch has to be
    /// read with the first of those where it was made. The default is the
    /// surface's answer, which is right for every interaction whose kind does not
    /// depend on the point.
    fn kind_at(&self, _point: &Vec3) -> InteractionKind {
        self.kind()
    }

    /// Region identifier at `point` in the surface's local frame.
    ///
    /// Returns `0` for non-regional interactions and for hits outside every
    /// sub-region of a [`Composite`](InteractionKind::Composite) interaction;
    /// returns `1 + region_index` inside a sub-region so path keys distinguish
    /// hits on different regions of the same surface.
    fn region_at(&self, _point: &Vec3) -> usize {
        0
    }

    /// Fused [`Interaction::kind_at`] and [`Interaction::region_at`] in a
    /// single lookup at `point`.
    fn kind_and_region_at(&self, point: &Vec3) -> (InteractionKind, usize) {
        (self.kind_at(point), self.region_at(point))
    }

    /// Evaluates [`Interaction::interact`] and returns the resolved
    /// `(InteractionKind, region_id)` at `ctx.hit.point` in a single lookup.
    ///
    /// Composite interactions such as `Regional` override this to avoid
    /// scanning their region list twice per hit.
    fn interact_with_region(&self, ctx: &Context<'_>, out: &mut Vec<Branch>) -> (InteractionKind, usize) {
        self.interact(ctx, out);
        (self.kind_at(&ctx.hit.point), self.region_at(&ctx.hit.point))
    }

    /// The coating this interaction uses instead of the surface's, if any.
    ///
    /// [`Surface::interact`](crate::surface::Surface::interact) installs
    /// `self.coating().or(surface.coating)` in the [`Context`], so the
    /// interaction wins and the surface's coating is the fallback.
    ///
    /// The trait has no hit point, so an interaction whose coating depends on
    /// *where* the ray lands resolves the region itself and passes the result
    /// in the [`Context`] it hands to the sub-interaction; `taffeta-waveguide`'s
    /// `Regional` does that.
    fn coating(&self) -> Option<&dyn Coating> {
        None
    }

    /// Owned handle to this interaction's coating, when it holds an `Arc`.
    fn coating_arc(&self) -> Option<Arc<dyn Coating>> {
        None
    }

    /// Whether the primary branch is reflected.
    ///
    /// Derived from [`Interaction::kind`], which is unambiguous for a plain
    /// mirror; an interaction whose reflectivity depends on its parameters (a
    /// reflection grating, a regional wrapper) overrides this.
    fn is_reflective(&self) -> bool {
        matches!(self.kind(), InteractionKind::Reflect)
    }
}

/// An interaction with a coating of its own, overriding the surface's.
///
/// This is what makes [`Interaction::coating`] usable: wrap any interaction to
/// give it its own power split, then put several of them on one face with a
/// regional wrapper.
#[derive(Debug, Clone)]
pub struct Coated {
    /// The physics being coated.
    pub interaction: Arc<dyn Interaction>,
    /// The coating this interaction uses instead of the surface's.
    pub coating: Arc<dyn Coating>,
}

impl Coated {
    /// Wraps `interaction` with a coating of its own.
    #[must_use]
    pub fn new(interaction: Arc<dyn Interaction>, coating: Arc<dyn Coating>) -> Self {
        Self { interaction, coating }
    }
}

impl Interaction for Coated {
    fn simple_interaction(&self) -> Option<(SimpleInteraction, Option<&dyn Coating>)> {
        let (kind, inner_coating) = self.interaction.simple_interaction()?;
        // The innermost wrapper installs its coating last.
        let coating = inner_coating.unwrap_or(&*self.coating);
        Some((kind, Some(coating)))
    }

    fn regions(&self) -> &[(crate::Aperture, Arc<dyn Interaction>)] {
        self.interaction.regions()
    }

    fn diffractive(&self) -> Option<&Diffractive> {
        self.interaction.diffractive()
    }

    fn thin_lens_focal_length_mm(&self) -> Option<f64> {
        self.interaction.thin_lens_focal_length_mm()
    }

    fn interact(&self, ctx: &Context<'_>, out: &mut Vec<Branch>) {
        // Self-contained: the coating is installed whether or not a Surface put
        // it there, so the wrapper behaves the same when called directly.
        let ctx = Context {
            coating: Some(&*self.coating),
            ..*ctx
        };
        self.interaction.interact(&ctx, out);
    }

    fn paraxial_power(&self, curvature: f64, n1: f64, n2: f64, wavelength_nm: f64) -> f64 {
        self.interaction.paraxial_power(curvature, n1, n2, wavelength_nm)
    }

    fn kind(&self) -> InteractionKind {
        self.interaction.kind()
    }

    fn kind_at(&self, point: &Vec3) -> InteractionKind {
        self.interaction.kind_at(point)
    }

    fn region_at(&self, point: &Vec3) -> usize {
        self.interaction.region_at(point)
    }

    fn kind_and_region_at(&self, point: &Vec3) -> (InteractionKind, usize) {
        self.interaction.kind_and_region_at(point)
    }

    fn interact_with_region(&self, ctx: &Context<'_>, out: &mut Vec<Branch>) -> (InteractionKind, usize) {
        let with_coating = Context {
            coating: Some(&*self.coating),
            ..*ctx
        };
        self.interaction.interact_with_region(&with_coating, out)
    }

    fn coating(&self) -> Option<&dyn Coating> {
        Some(&*self.coating)
    }

    fn coating_arc(&self) -> Option<Arc<dyn Coating>> {
        Some(Arc::clone(&self.coating))
    }

    fn is_reflective(&self) -> bool {
        self.interaction.is_reflective()
    }
}

/// Refraction (primary); with `branching`, also the reflected part.
///
/// The split is the coating's, or the bare interface's Fresnel split when the
/// surface is uncoated ([`Context::interface_split`]).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Refractive {
    /// Emit the interface's reflected part as a secondary branch.
    pub branching: bool,
}

impl Interaction for Refractive {
    fn simple_interaction(&self) -> Option<(SimpleInteraction, Option<&dyn Coating>)> {
        Some((SimpleInteraction::Refractive(*self), None))
    }

    #[inline]
    fn interact(&self, ctx: &Context<'_>, out: &mut Vec<Branch>) {
        let d = ctx.direction;
        let n = ctx.hit.normal;
        match snell::refract(&d, &n, ctx.n1.re, ctx.n2.re) {
            None => out.push(Branch {
                direction: snell::reflect(&d, &n),
                weight: 1.0,
                kind: BranchKind::TotalInternalReflection,
                interface: None,
            }),
            Some(t_dir) => {
                // One interface evaluation for the whole hit: its powers are the
                // branch weights, and what else the door gave — the amplitudes,
                // when the trace will read them — rides along on the branches,
                // so a polarization trace reads the answer instead of asking for
                // it once per branch.
                let mut amplitudes = None;
                // A bare interface gives its amplitudes with its powers whatever
                // the trace, so it always takes the fused form; a coating is
                // asked for them only when the trace will read them, because its
                // amplitudes cost it real work — a LUT blends a second grid, a
                // navette stack solves.
                let power = if ctx.coating.is_none() || ctx.wants_amplitudes() {
                    ctx.interface_into(&mut amplitudes)
                } else {
                    ctx.interface_power()
                };
                let (r, t) = (power.r(), power.t());
                let answer = |side: Side| InterfaceAnswer::from_interface(power, amplitudes.as_ref(), side);
                out.push(Branch {
                    direction: t_dir,
                    weight: t,
                    kind: BranchKind::Refracted,
                    interface: Some(answer(Side::Transmit)),
                });
                if self.branching && r > 0.0 {
                    out.push(Branch {
                        direction: snell::reflect(&d, &n),
                        weight: r,
                        kind: BranchKind::Reflected,
                        interface: Some(answer(Side::Reflect)),
                    });
                }
            }
        }
    }

    fn paraxial_power(&self, curvature: f64, n1: f64, n2: f64, _wavelength_nm: f64) -> f64 {
        (n2 - n1) * curvature
    }

    fn kind(&self) -> InteractionKind {
        InteractionKind::Refract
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
    fn simple_interaction(&self) -> Option<(SimpleInteraction, Option<&dyn Coating>)> {
        Some((SimpleInteraction::Reflective(*self), None))
    }

    #[inline]
    fn interact(&self, ctx: &Context<'_>, out: &mut Vec<Branch>) {
        let d = ctx.direction;
        let n = ctx.hit.normal;
        // A mirror without a coating is ideal, so there is no interface to
        // evaluate; with one, the answer it gives is both the weights here and
        // what a polarization trace would ask for, so it is asked for once.
        let mut amplitudes = None;
        let power = match ctx.coating {
            None => None,
            // Same rule as `Refractive`: the fused door only when the field will
            // be read, so a scalar trace asks for the powers and nothing else.
            Some(_) if ctx.wants_amplitudes() => Some(ctx.interface_into(&mut amplitudes)),
            Some(_) => Some(ctx.interface_power()),
        };
        let split = power.map(|p| (p.r(), p.t()));
        let r = split.map_or(1.0, |(r, _)| r);
        let answer = |side: Side| power.map(|power| InterfaceAnswer::from_interface(power, amplitudes.as_ref(), side));
        out.push(Branch {
            direction: snell::reflect(&d, &n),
            weight: r,
            kind: BranchKind::Reflected,
            interface: answer(Side::Reflect),
        });
        if let (true, Some((_, t))) = (self.branching, split)
            && t > 0.0
            && let Some(t_dir) = snell::refract(&d, &n, ctx.n1.re, ctx.n2.re)
        {
            out.push(Branch {
                direction: t_dir,
                weight: t,
                kind: BranchKind::Refracted,
                interface: answer(Side::Transmit),
            });
        }
    }

    fn paraxial_power(&self, curvature: f64, n1: f64, _n2: f64, _wavelength_nm: f64) -> f64 {
        -2.0 * n1 * curvature
    }

    fn kind(&self) -> InteractionKind {
        InteractionKind::Reflect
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
/// other `orders` are emitted as secondary branches, each carrying exactly the
/// efficiency the model gives it: nothing is renormalized, so efficiencies
/// that sum to less than one leave the difference behind as lost power.
/// Orders that do not propagate are never emitted, and one that does not
/// propagate is dropped without blocking the others, so a design order that is
/// evanescent still yields every other propagating order.
///
/// An order whose momentum fits the incident medium but not the exit medium
/// propagates along the interface instead: it is emitted as a
/// [`BranchKind::TotalInternalReflection`] branch. That is how a guided order 0
/// reaches the total internal reflection that carries a waveguide's beam.
///
/// With [`Diffractive::guided_order0`] the design order is order 0 of a
/// grating a guided beam travels along, and the grating is the one physical
/// element of the waveguide loop: order 0 refracts through the face or, past
/// the critical angle, reflects by total internal reflection and stays in the
/// plate, while the listed orders leave the plate. That guided term takes the
/// power the emitted orders leave — it is the one place where the split *is*
/// renormalized, because the guided beam is the one that continues.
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
    /// Make order 0 the *guided* term of a grating a guided beam travels
    /// along: it refracts through the face or reflects by total internal
    /// reflection, and carries `1 − Σ` of the efficiencies of the orders that
    /// actually propagate. Set `design_order` to 0 with this flag; order 0 is
    /// then the primary branch whatever `design_order` says, and
    /// `design_order` only enters [`Interaction::paraxial_power`].
    pub guided_order0: bool,
}

impl Diffractive {
    /// An ideal grating or element sending everything into `design_order`.
    #[must_use]
    pub fn ideal(phase: Arc<dyn PhaseProfile>, side: Side, design_order: i32) -> Self {
        Self {
            phase,
            side,
            design_order,
            orders: Vec::new(),
            efficiency: None,
            guided_order0: false,
        }
    }

    /// The branch for `order` leaving on `side`, or `None` when it does not
    /// propagate.
    ///
    /// A transmitted order that is evanescent in the far medium but not in the
    /// incident one reflects by total internal reflection.
    fn order_branch(&self, ctx: &Context<'_>, order: i32, side: Side, weight: f64) -> Option<Branch> {
        let p = ctx.hit.point;
        let grad = self.phase.phase_gradient(p.x, p.y, ctx.wavelength_nm) * f64::from(order);
        let n_out = match side {
            Side::Transmit => ctx.n2.re,
            Side::Reflect => ctx.n1.re,
        };
        let towards = |n_out: f64, side: Side| {
            snell::diffract(
                &ctx.direction,
                &ctx.hit.normal,
                ctx.n1.re,
                n_out,
                ctx.wavelength_nm,
                &grad,
                side,
            )
        };
        if let Some(direction) = towards(n_out, side) {
            return Some(Branch::new(direction, weight, BranchKind::Diffracted { order, side }));
        }
        if side == Side::Reflect {
            return None;
        }
        // Evanescent in the far medium but not in the incident one: the order
        // rides the interface and reflects by total internal reflection.
        towards(ctx.n1.re, Side::Reflect)
            .map(|direction| Branch::new(direction, weight, BranchKind::TotalInternalReflection))
    }

    /// The guided term of [`Diffractive::guided_order0`]: order 0 has no phase
    /// kick, so it is a plain refraction that reflects when total internal
    /// reflection forbids it.
    fn guided_branch(&self, ctx: &Context<'_>, weight: f64) -> Branch {
        match snell::refract_or_reflect(&ctx.direction, &ctx.hit.normal, ctx.n1.re, ctx.n2.re) {
            Bend::Refracted(direction) => Branch::new(direction, weight, BranchKind::Refracted),
            Bend::Reflected(direction) => Branch::new(direction, weight, BranchKind::TotalInternalReflection),
        }
    }

    /// The efficiency the model gives `order` on `side`.
    fn efficiency_of(&self, order: i32, side: Side, ctx: &Context<'_>) -> f64 {
        self.efficiency.as_ref().map_or(1.0, |e| e.efficiency(order, side, ctx))
    }

    /// The listed orders that propagate, with their efficiencies, in the order
    /// they are listed.
    fn listed_branches(&self, ctx: &Context<'_>, skip: i32) -> Vec<Branch> {
        let mut branches = Vec::with_capacity(self.orders.len());
        for &order in self.orders.iter().filter(|&&m| m != skip) {
            let weight = self.efficiency_of(order, self.side, ctx);
            if weight > 0.0
                && let Some(branch) = self.order_branch(ctx, order, self.side, weight)
            {
                branches.push(branch);
            }
        }
        branches
    }
}

impl Interaction for Diffractive {
    fn diffractive(&self) -> Option<&Diffractive> {
        Some(self)
    }

    fn interact(&self, ctx: &Context<'_>, out: &mut Vec<Branch>) {
        if self.efficiency.is_none() {
            // An ideal element: all the power in the primary order.
            if self.guided_order0 {
                out.push(self.guided_branch(ctx, 1.0));
            } else if let Some(branch) = self.order_branch(ctx, self.design_order, self.side, 1.0) {
                out.push(branch);
            }
            return;
        }
        let (primary, secondary) = if self.guided_order0 {
            // The guided term keeps the plate's power: it takes what the
            // orders that really leave the grating do not, and it is not
            // emitted at all when they take everything.
            let listed = self.listed_branches(ctx, 0);
            let claimed: f64 = listed.iter().map(|b| b.weight).sum();
            let guided = self.guided_branch(ctx, (1.0 - claimed).clamp(0.0, 1.0));
            (Some(guided).filter(|b| b.weight > 0.0), listed)
        } else {
            let weight = self.efficiency_of(self.design_order, self.side, ctx);
            let listed = self.listed_branches(ctx, self.design_order);
            (self.order_branch(ctx, self.design_order, self.side, weight), listed)
        };
        if let Some(branch) = primary {
            out.push(branch);
        }
        out.extend(secondary);
    }

    fn paraxial_power(&self, curvature: f64, n1: f64, n2: f64, wavelength_nm: f64) -> f64 {
        let surface = match self.side {
            Side::Transmit => (n2 - n1) * curvature,
            Side::Reflect => -2.0 * n1 * curvature,
        };
        surface + f64::from(self.design_order) * self.phase.paraxial_power(wavelength_nm)
    }

    fn kind(&self) -> InteractionKind {
        InteractionKind::Diffract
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
    fn thin_lens_focal_length_mm(&self) -> Option<f64> {
        Some(self.focal_length_mm)
    }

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
        out.push(Branch::new(
            Vec3::new(ux, uy, s).normalize(),
            1.0,
            BranchKind::Transmitted,
        ));
    }

    fn paraxial_power(&self, _curvature: f64, _n1: f64, _n2: f64, _wavelength_nm: f64) -> f64 {
        1.0 / self.focal_length_mm
    }

    fn kind(&self) -> InteractionKind {
        InteractionKind::ThinLens
    }
}

/// Passes rays unchanged (dummy surfaces, reference planes).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct PassThrough;

impl Interaction for PassThrough {
    fn simple_interaction(&self) -> Option<(SimpleInteraction, Option<&dyn Coating>)> {
        Some((SimpleInteraction::PassThrough, None))
    }

    fn interact(&self, ctx: &Context<'_>, out: &mut Vec<Branch>) {
        out.push(Branch::new(ctx.direction, 1.0, BranchKind::Transmitted));
    }

    fn paraxial_power(&self, _curvature: f64, _n1: f64, _n2: f64, _wavelength_nm: f64) -> f64 {
        0.0
    }

    fn kind(&self) -> InteractionKind {
        InteractionKind::PassThrough
    }
}

/// Absorbs every ray (beam dumps, detectors).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Absorbing;

impl Interaction for Absorbing {
    fn simple_interaction(&self) -> Option<(SimpleInteraction, Option<&dyn Coating>)> {
        Some((SimpleInteraction::Absorbing, None))
    }

    fn interact(&self, _ctx: &Context<'_>, _out: &mut Vec<Branch>) {}

    fn paraxial_power(&self, _curvature: f64, _n1: f64, _n2: f64, _wavelength_nm: f64) -> f64 {
        0.0
    }

    fn kind(&self) -> InteractionKind {
        InteractionKind::Absorb
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coating::IdealCoating;
    use crate::fresnel::Index;
    use crate::phase::LinearGrating;
    use nalgebra::Complex;

    fn re(n: f64) -> Index {
        Complex::new(n, 0.0)
    }

    /// A hit at the origin on a face whose normal faces the incoming ray.
    fn hit() -> Hit {
        Hit {
            t: 0.0,
            point: Vec3::zeros(),
            normal: Vec3::new(0.0, 0.0, -1.0),
            front_face: true,
        }
    }

    fn grating(period_mm: f64) -> Arc<dyn PhaseProfile> {
        Arc::new(LinearGrating::along_x(period_mm))
    }

    /// A guided beam inside `n = 1.8` at `n·sin θ = λ/Λ`, arriving on a face
    /// parallel to the grating it was coupled in by.
    fn guided_direction(period_mm: f64, lambda_mm: f64) -> Vec3 {
        let sin_t = lambda_mm / period_mm / 1.8;
        Vec3::new(sin_t, 0.0, (1.0 - sin_t * sin_t).sqrt())
    }

    fn orders_of(branches: &[Branch]) -> Vec<i32> {
        branches
            .iter()
            .filter_map(|b| match b.kind {
                BranchKind::Diffracted { order, .. } => Some(order),
                _ => None,
            })
            .collect()
    }

    /// An interaction that says nothing about itself: the trait's defaults,
    /// i.e. what a wrapper outside this crate would report.
    #[derive(Debug)]
    struct Unclassified(Refractive);

    impl Interaction for Unclassified {
        fn interact(&self, ctx: &Context<'_>, out: &mut Vec<Branch>) {
            self.0.interact(ctx, out);
        }

        fn paraxial_power(&self, curvature: f64, n1: f64, n2: f64, wavelength_nm: f64) -> f64 {
            self.0.paraxial_power(curvature, n1, n2, wavelength_nm)
        }
    }

    #[test]
    fn every_interaction_says_what_it_does() {
        let phase = grating(1.0e-3);
        assert_eq!(Refractive::default().kind(), InteractionKind::Refract);
        assert_eq!(Reflective::default().kind(), InteractionKind::Reflect);
        assert_eq!(
            Diffractive::ideal(Arc::clone(&phase), Side::Transmit, 1).kind(),
            InteractionKind::Diffract
        );
        assert_eq!(
            Diffractive::ideal(Arc::clone(&phase), Side::Reflect, 1).kind(),
            InteractionKind::Diffract
        );
        assert_eq!(ThinLens { focal_length_mm: 50.0 }.kind(), InteractionKind::ThinLens);
        assert_eq!(PassThrough.kind(), InteractionKind::PassThrough);
        assert_eq!(Absorbing.kind(), InteractionKind::Absorb);
        // The default is the honest answer for a wrapper.
        assert_eq!(Unclassified(Refractive::default()).kind(), InteractionKind::Composite);
    }

    #[test]
    fn reflectivity_follows_the_kind_unless_it_depends_on_a_parameter() {
        assert!(Reflective::default().is_reflective());
        assert!(!Refractive::default().is_reflective());
        assert!(!Absorbing.is_reflective());
        assert!(!Unclassified(Refractive::default()).is_reflective());
        // A grating's side decides, so it overrides the derived answer.
        let phase = grating(1.0e-3);
        assert!(Diffractive::ideal(Arc::clone(&phase), Side::Reflect, 1).is_reflective());
        assert!(!Diffractive::ideal(phase, Side::Transmit, 1).is_reflective());
    }

    #[test]
    fn a_coated_interaction_installs_its_own_coating() {
        // Branching refraction emits the coating's reflected part, so the
        // branches prove which coating was used.
        let coated = Coated::new(
            Arc::new(Refractive { branching: true }),
            Arc::new(IdealCoating::splitter(0.1)),
        );
        assert!(coated.coating().is_some());
        assert!(Refractive::default().coating().is_none());
        assert_eq!(coated.kind(), InteractionKind::Refract);
        let hit = hit();
        let ctx = Context {
            direction: Vec3::z(),
            hit: &hit,
            n1: re(1.0),
            n2: re(1.5),
            wavelength_nm: 550.0,
            coating: None,
            answer: crate::interaction::Answer::Powers,
        };
        let mut out = Vec::new();
        coated.interact(&ctx, &mut out);
        assert_eq!(out.len(), 2);
        assert!((out[0].weight - 0.9).abs() < 1e-15);
        assert!((out[1].weight - 0.1).abs() < 1e-15);
    }

    #[test]
    fn order_0_reflects_by_tir_and_the_other_order_leaves() {
        // The waveguide out-coupler: a 380 nm grating in n = 1.8, order 0 at a
        // guided angle is past the critical angle, order −1 goes out.
        let grating_mm = 380e-6;
        let direction = guided_direction(grating_mm, 532e-6);
        let hit = hit();
        let ctx = Context {
            direction,
            hit: &hit,
            n1: re(1.8),
            n2: re(1.0),
            wavelength_nm: 532.0,
            coating: None,
            answer: crate::interaction::Answer::Powers,
        };
        let diffractive = Diffractive {
            phase: grating(grating_mm),
            side: Side::Transmit,
            design_order: 0,
            orders: vec![-1],
            efficiency: Some(Arc::new(TableEfficiency {
                orders: vec![(-1, 0.4)],
            })),
            guided_order0: true,
        };
        let mut out = Vec::new();
        diffractive.interact(&ctx, &mut out);
        assert_eq!(out.len(), 2);
        // The guided term is primary and takes what order −1 leaves.
        assert_eq!(out[0].kind, BranchKind::TotalInternalReflection);
        assert!((out[0].weight - 0.6).abs() < 1e-12);
        assert!(!out[0].kind.crosses());
        assert!((out[0].direction - Vec3::new(direction.x, 0.0, -direction.z)).norm() < 1e-12);
        // Order −1 leaves the plate normal to the face.
        assert_eq!(
            out[1].kind,
            BranchKind::Diffracted {
                order: -1,
                side: Side::Transmit
            }
        );
        assert!((out[1].weight - 0.4).abs() < 1e-12);
        assert!(out[1].direction.x.abs() < 1e-9 && (out[1].direction.z - 1.0).abs() < 1e-9);
    }

    #[test]
    fn an_evanescent_design_order_still_emits_the_other_propagating_ones() {
        // 1 µm grating at 500 nm: order 3 needs n·sin θ = 1.5, which no medium
        // here can carry. Orders 0 and 1 do propagate, and each keeps exactly
        // its tabulated efficiency: nothing is renormalized over the loss.
        let hit = hit();
        let ctx = Context {
            direction: Vec3::z(),
            hit: &hit,
            n1: re(1.0),
            n2: re(1.0),
            wavelength_nm: 500.0,
            coating: None,
            answer: crate::interaction::Answer::Powers,
        };
        let diffractive = Diffractive {
            phase: grating(1.0e-3),
            side: Side::Transmit,
            design_order: 3,
            orders: vec![0, 1],
            efficiency: Some(Arc::new(TableEfficiency {
                orders: vec![(0, 0.3), (1, 0.6)],
            })),
            guided_order0: false,
        };
        let mut out = Vec::new();
        diffractive.interact(&ctx, &mut out);
        assert_eq!(
            orders_of(&out),
            vec![0, 1],
            "the design order is dropped, the others are not"
        );
        assert!((out[0].weight - 0.3).abs() < 1e-15);
        assert!((out[1].weight - 0.6).abs() < 1e-15);
        let carried: f64 = out.iter().map(|b| b.weight).sum();
        assert!(
            (carried - 0.9).abs() < 1e-15,
            "the dropped order's power is lost, not shared out"
        );
    }

    #[test]
    fn a_transmitted_order_past_the_critical_angle_reflects_by_tir() {
        // Order 0 at a guided angle in a glass-to-air face: it cannot leave,
        // so it rides the interface instead of vanishing.
        let grating_mm = 380e-6;
        let direction = guided_direction(grating_mm, 532e-6);
        let hit = hit();
        let ctx = Context {
            direction,
            hit: &hit,
            n1: re(1.8),
            n2: re(1.0),
            wavelength_nm: 532.0,
            coating: None,
            answer: crate::interaction::Answer::Powers,
        };
        let diffractive = Diffractive::ideal(grating(grating_mm), Side::Transmit, 0);
        let mut out = Vec::new();
        diffractive.interact(&ctx, &mut out);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].kind, BranchKind::TotalInternalReflection);
        assert!((out[0].weight - 1.0).abs() < 1e-15);
        assert!((out[0].direction - Vec3::new(direction.x, 0.0, -direction.z)).norm() < 1e-12);
    }
}
