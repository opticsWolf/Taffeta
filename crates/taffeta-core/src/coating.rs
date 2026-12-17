// Follows Optiland, optiland/coatings.py (`BaseCoating`, `SimpleCoating`,
// `FresnelCoating`): translated, not copied.
//! Surface coatings: how much power is reflected and transmitted.
//!
//! A coating answers for one interface at one angle and wavelength. The
//! multilayer coatings in `taffeta-coatings` implement [`Coating`] over
//! navette; [`FresnelCoating`] is the bare interface. The tracer uses the
//! power split alone, averaged over s and p where it needs one number; the
//! polarization-resolved (Jones) form of the same hit is
//! [`Coating::amplitudes`].
//!
//! # Three doors, and the one a hit uses
//!
//! [`Coating::response`] answers with a [`Power`] and cannot fail, so a
//! coating that cannot serve a query has to decide by itself how to degrade.
//! Two further doors make that visible instead of implicit:
//!
//! - [`Coating::amplitudes`] answers with the four complex amplitudes
//!   [`fresnel::Amplitudes`] carries — what a Jones or polarization
//!   ray-tracing calculation needs — or `None` for a coating that has no
//!   amplitudes to give (an idealized model, a bare split).
//! - [`Coating::try_response`] answers with the same [`Power`] as
//!   [`Coating::response`], but a coating that cannot answer says why
//!   ([`CoatingError`]) rather than falling back quietly.
//!
//! Both have defaults: `amplitudes` is `None`, and `try_response` wraps
//! `response` in `Ok`. A coating that can fail overrides the second; a coating
//! that knows its amplitudes overrides the first.
//!
//! # One answer per hit
//!
//! A hit needs the powers *and*, if a polarization trace is following it, the
//! amplitudes: the powers are the branch weights, the amplitudes the field.
//! Asking the two doors separately made the coating answer the same interface
//! twice. [`Coating::answer`] is the fused door — one evaluation that returns
//! the powers and writes the amplitudes into a slot the caller holds — and it is
//! what an interaction calls.
//!
//! Its default calls `response` and `amplitudes`, so a coating written against
//! the older doors keeps working unchanged: same numbers. A coating that can
//! produce both at once overrides it, and the hit then evaluates the interface
//! once ([`FresnelCoating`] does: its powers *are* the flux arithmetic on its
//! amplitudes).
//!
//! ## Who chooses the door
//!
//! Whether the amplitudes are wanted is a property of the *trace*, not of the
//! hit: a scalar trace reads only the branch weights, so asking a coating with
//! an expensive amplitude model — `taffeta-coatings`' `CoatingLut` blends a
//! second grid — would make it pay for a field nobody reads. So a scalar trace
//! keeps asking [`Coating::response`], the door that returns a [`Power`] and
//! nothing else, and only a trace that will read the field asks
//! [`Coating::answer`]. Through a trait object that distinction is worth real
//! time: the fused answer is 120 bytes against `Power`'s 32, and the extra
//! memory traffic costs more than the second Fresnel evaluation it saves.
//!
//! The trace chooses once, when it starts, and copies the choice into every
//! [`Context`](crate::interaction::Context) it builds as its
//! [`Answer`](crate::interaction::Answer). Wrappers —
//! [`Coated`](crate::interaction::Coated), a regional interaction, a grating —
//! build their inner context as `Context { coating, ..*ctx }`, so the choice
//! reaches the interaction with no forwarding code. A context built with
//! [`Context::new`](crate::interaction::Context::new) asks for the powers only,
//! which is what happened before this door existed: a cost, never a wrong
//! number. The polarization tracer's
//! [`branch_amplitudes`](crate::polarization::branch_amplitudes) reads the same
//! field to know that an answer carrying no amplitudes means the coating had
//! none, rather than that nobody asked.
//!
//! # Which side a stack is listed from
//!
//! One convention, and every door of [`Coating`] takes it as its `front` flag.
//! It is navette's, stated here once so no surface, builder or report has to
//! restate it:
//!
//! - **Navette lists layers from the incident medium toward the exit, along its
//!   own `+z`**: ambient first, then the films in deposition order, then the
//!   substrate. The two ports of the structure's S-matrix are therefore
//!   (ambient, exit), and a query answers from the port the ray came in on —
//!   **front incidence uses `S11`/`S21`** (reflectance from the ambient side and
//!   transmittance across) and **back incidence uses `S22`/`S12`** of the *same*
//!   matrix, with the incident and exit media swapped.
//! - A layer stack is **listed from the incident medium toward the exit**, the
//!   way a deposition run is read: first layer first, the ambient on the near
//!   side and the substrate on the far side. That is
//!   `taffeta_coatings::LayerStack`, and it is navette's own order along its `+z`.
//! - `front = true` is a ray that arrives on the listing's **first** side and
//!   travels along the surface's local `+z`. Since
//!   [`Hit::front_face`](crate::Hit::front_face) is
//!   `ray.direction · normal < 0` and a graph surface's geometric normal points
//!   toward local `−z` (`geometry::make_hit`), the front is the surface's local
//!   `−z` side. So **a stack on a surface is listed from the medium on the local
//!   `−z` side**, along the local `+z` axis — the same axis and the same
//!   direction as navette's `+z` — and `n1` is that medium.
//! - `front = false` is the same physical structure met from its far side: the
//!   films are seen in reversed order and the two media swap roles, with the
//!   ray's own medium as the new incident one. The caller supplies that swap by
//!   passing the medium the ray arrives from as `n1` — which is what a tracer
//!   does — and a coating answers the back port (`S22`/`S12`) from the flag
//!   alone.
//!
//! Two consequences worth stating, because they are what a builder has to get
//! right and what the tests in `taffeta-waveguide` check:
//!
//! - A facet's local `+z` is its normal, so a beam arriving from the side the
//!   normal points to meets the **back** of the stack.
//! - A slab's two large faces both have the plate's `+z` as their local `+z`, so
//!   the bottom face's front is the ambient side and the top face's front is the
//!   plate's inside: on the bottom face local `+z` is air → glass, on the top
//!   face it is glass → air, and one stack listed air → glass is right on the
//!   bottom face and is read reversed from the top's front.
//!
//! [`CoatingSide`] names the side a design was written from and [`Reversed`]
//! flips the flag for a surface whose frame disagrees, so geometry is never
//! turned over to move a stack from one side to the other.
//!
//! Amplitudes are ratios along the ray's own direction, so they need nothing
//! beyond the same flag: the pair a coating gives from the back *is* the pair a
//! ray from the back wants. Powers are the same statement in flux form, and the
//! flux factor is already inside [`Power`]: `T` is the `Re(n cos θ)` ratio, so
//! comparing `T` from the two sides compares physics, not impedance.

use std::sync::Arc;

use crate::fresnel::{self, Amplitudes, Index, Power};
use crate::types::Vec3;

/// A coating that could not answer a query, from [`Coating::try_response`].
///
/// [`Coating::response`] has no `Result` in its signature, so this is the type
/// of the door that does. It is deliberately coarse: it says whether the
/// coating was asked for something outside its domain or whether the model
/// behind it refused, and leaves the detail to the coating's own error type
/// (`taffeta_coatings::CoatingError`, for instance, still reports the refusal
/// in full).
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
#[non_exhaustive]
pub enum CoatingError {
    /// The coating has no answer for this angle, wavelength or pair of media.
    #[error("the coating does not cover this query: {what}")]
    OutOfRange {
        /// What was asked for and why it is not covered.
        what: String,
    },
    /// The model behind the coating refused or failed to solve.
    #[error("the coating could not be solved: {what}")]
    SolveFailed {
        /// The refusal, as the model reported it.
        what: String,
    },
}

impl CoatingError {
    /// A query outside the coating's domain, with `what` describing it.
    #[must_use]
    pub fn out_of_range(what: impl Into<String>) -> Self {
        Self::OutOfRange { what: what.into() }
    }

    /// A failed solve, with `what` describing the refusal.
    #[must_use]
    pub fn solve_failed(what: impl Into<String>) -> Self {
        Self::SolveFailed { what: what.into() }
    }
}

/// One coating's answer for one hit: the powers, and the amplitudes behind them.
/// Power reflectance and transmittance of a surface.
pub trait Coating: Send + Sync + core::fmt::Debug {
    /// Whether this coating gives exactly the built-in bare-interface Fresnel
    /// answer for every query, including the field amplitudes.
    fn is_bare_fresnel(&self) -> bool {
        false
    }

    /// Display name, defaulting to the short name of the implementation type.
    fn name(&self) -> &str {
        let name = std::any::type_name::<Self>();
        name.rsplit("::").next().unwrap_or(name)
    }

    /// Response for light arriving from `n1` onto `n2` with incidence cosine
    /// `cos_i`, at vacuum wavelength `wavelength_nm`.
    ///
    /// `front` is true when the ray arrives from the surface's front (local
    /// −z) side. A layer stack is listed from the front, so a ray from the
    /// back sees the layers in reverse order. In navette's terms the front query
    /// is the structure's `S11`/`S21` and the back one its `S22`/`S12`, with the
    /// incident and exit media swapped; the module docs state the convention
    /// once.
    fn response(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> Power;

    /// The four complex amplitudes of the same ray, `(r_s, r_p, t_s, t_p)`, in
    /// the convention of [`crate::polarization`]: `r_p = +r_s` at normal
    /// incidence, and `t_p` the **full-field** ratio.
    ///
    /// `None` (the default) for a coating that has no amplitudes to give —
    /// [`IdealCoating`] is a power split with no phase behind it, and a bare
    /// [`response`](Self::response)-only model has none either. `Some` is a
    /// promise that all four entries are finite and that `|r|²` and the flux
    /// factor give back [`Self::response`]'s powers.
    fn amplitudes(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> Option<Amplitudes> {
        let _ = (cos_i, wavelength_nm, n1, n2, front);
        None
    }

    /// [`Self::response`], but a coating that cannot answer says why instead
    /// of falling back.
    ///
    /// The default wraps `response` in `Ok`: a coating that cannot fail — or
    /// that has already chosen how to degrade — needs no override. A coating
    /// with a solver or a tabulated domain behind it overrides this so that
    /// the caller can tell an answer from a stand-in.
    fn try_response(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        n2: Index,
        front: bool,
    ) -> Result<Power, CoatingError> {
        Ok(self.response(cos_i, wavelength_nm, n1, n2, front))
    }

    /// The powers **and** the amplitudes of one hit, from one evaluation of the
    /// interface — the door a polarization trace's interaction calls.
    ///
    /// The amplitudes are written into `amplitudes`, which is left alone by a
    /// coating that has none to give; the powers come back as the return value.
    /// That split is not an aesthetic choice: a coating is reached through a
    /// trait object, and a returned `Amplitudes`-sized struct costs more than
    /// the second evaluation it saves, while 32 bytes come back in registers.
    /// Measured on the bare interface, the fused door is 13 ns against the 24 ns
    /// of [`Self::response`] followed by [`Self::amplitudes`].
    ///
    /// The default asks the two older doors, one after the other, so a coating
    /// that overrides neither still answers, with the numbers each door would
    /// have given. A coating whose amplitudes come out of the same evaluation as
    /// its powers overrides this and answers once: that is the whole point of
    /// the door, and the reason a coated hit costs one coating evaluation
    /// instead of two.
    ///
    /// The returned powers must agree with [`Self::response`]. Callers may use
    /// this door for the powers alone, as in a sequential packet trace.
    /// A single-ray scalar trace calls [`Self::response`], as selected by the
    /// context's [`Answer`](crate::interaction::Answer).
    fn answer(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        n2: Index,
        front: bool,
        amplitudes: &mut Option<Amplitudes>,
    ) -> Power {
        let power = self.response(cos_i, wavelength_nm, n1, n2, front);
        *amplitudes = self.amplitudes(cos_i, wavelength_nm, n1, n2, front);
        power
    }
}

/// Which side of a surface a [`Coating`]'s stack is listed from.
///
/// Every door of [`Coating`] takes a `front` flag, and an implementation
/// answers as the stack listed from the side that flag names: `front = true` is
/// the surface's **front**, its local −z side — the side a ray travelling along
/// local +z arrives from. The layers are listed first layer first, so a ray
/// meeting the stack from the back sees them in reversed order.
///
/// The flag belongs to the frame, not to the design: a facet's local +z is its
/// normal, so the side a normal points *to* is the back, and a build that hangs
/// a stack on a surface needs to say which side the stack was written from.
/// This type names that side, and [`CoatingSide::orient`] applies it without
/// moving any geometry:
///
/// - [`CoatingSide::Front`] — the surface's own front, which is the side a
///   `Coating` already assumes. Nothing is reversed.
/// - [`CoatingSide::Back`] — the surface's own back, its local +z side. The
///   stack is written from the far side, so [`Reversed`] flips the flag.
/// - [`CoatingSide::FacingDirection`] — the side a ray travelling along that
///   direction arrives from. A ray travelling along `v` arrives from the `−v`
///   side, so for a surface whose local +z is `n`, `FacingDirection(n)` is
///   [`CoatingSide::Front`] and `FacingDirection(−n)` is [`CoatingSide::Back`].
///
/// A direction that lies *in* the surface (`v · n = 0`) names neither side; it
/// resolves to [`CoatingSide::Front`], which reverses nothing.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub enum CoatingSide {
    /// The surface's front: local −z, the side a ray travelling along local +z
    /// arrives from. Already `front = true`, so nothing is reversed.
    #[default]
    Front,
    /// The surface's back: local +z. The stack is listed from the far side.
    Back,
    /// The side a ray travelling along this direction arrives from: the `−v`
    /// side.
    FacingDirection(Vec3),
}

impl CoatingSide {
    /// Whether a surface whose local +z is `normal` has to reverse its coating
    /// to be listed from this side.
    #[must_use]
    pub fn is_reversed(self, normal: Vec3) -> bool {
        match self {
            Self::Front => false,
            Self::Back => true,
            Self::FacingDirection(direction) => direction.dot(&normal) < 0.0,
        }
    }

    /// `coating` oriented for a surface whose local +z is `normal`: the coating
    /// itself where the two agree, and a [`Reversed`] wrapper where they do not.
    ///
    /// The geometry is untouched: which side a stack is listed from is a
    /// property of the coating, and turning a surface over to get it is a
    /// different part with a different normal.
    #[must_use]
    pub fn orient(self, coating: Arc<dyn Coating>, normal: Vec3) -> Arc<dyn Coating> {
        if self.is_reversed(normal) {
            Arc::new(Reversed::new(coating))
        } else {
            coating
        }
    }

    /// The same side seen from the other face of the surface: [`Self::Front`]
    /// and [`Self::Back`] trade places and a direction is negated.
    ///
    /// What a caller holding one stack for both faces of a plate needs: the
    /// same physical stack, listed from the same medium on either face.
    #[must_use]
    pub fn flipped(self) -> Self {
        match self {
            Self::Front => Self::Back,
            Self::Back => Self::Front,
            Self::FacingDirection(direction) => Self::FacingDirection(-direction),
        }
    }
}

/// A coating whose stack is listed from the other side of its surface.
///
/// Every door is the inner coating's with `front` flipped, which is exactly what
/// "listed from the back" means: the same physics with the layers seen in the
/// other order. That is enough for the amplitudes as well — `(r_s, r_p, t_s,
/// t_p)` are ratios along the ray's own direction, so a ray that meets the stack
/// from behind wants the amplitudes the stack gives it from behind.
///
/// A wrapper rather than a change to the geometry: a surface's frame sets the
/// side its coating calls front, and a design that wants the stack the other way
/// round says so here instead of turning the surface over.
///
/// [`CoatingSide::orient`] builds one when, and only when, the two disagree, so
/// a surface listed from its own front pays nothing for this type existing.
#[derive(Debug, Clone)]
pub struct Reversed {
    /// The stack, listed from the surface's front.
    pub coating: Arc<dyn Coating>,
}

impl Reversed {
    /// `coating`, listed from the other side of its surface.
    #[must_use]
    pub fn new(coating: Arc<dyn Coating>) -> Self {
        Self { coating }
    }
}

impl Coating for Reversed {
    /// The inner coating's answer: this wrapper changes which side the stack is
    /// listed from, never what the stack is.
    fn is_bare_fresnel(&self) -> bool {
        self.coating.is_bare_fresnel()
    }

    /// The inner coating's name, so a report still names the stack rather than
    /// the wrapper.
    fn name(&self) -> &str {
        self.coating.name()
    }

    fn response(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> Power {
        self.coating.response(cos_i, wavelength_nm, n1, n2, !front)
    }

    fn amplitudes(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> Option<Amplitudes> {
        self.coating.amplitudes(cos_i, wavelength_nm, n1, n2, !front)
    }

    fn try_response(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        n2: Index,
        front: bool,
    ) -> Result<Power, CoatingError> {
        self.coating.try_response(cos_i, wavelength_nm, n1, n2, !front)
    }

    fn answer(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        n2: Index,
        front: bool,
        amplitudes: &mut Option<Amplitudes>,
    ) -> Power {
        self.coating.answer(cos_i, wavelength_nm, n1, n2, !front, amplitudes)
    }
}

/// The uncoated interface: Fresnel equations with complex indices.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct FresnelCoating;

impl Coating for FresnelCoating {
    fn is_bare_fresnel(&self) -> bool {
        true
    }

    #[inline]
    fn response(&self, cos_i: f64, _wavelength_nm: f64, n1: Index, n2: Index, _front: bool) -> Power {
        fresnel::power(n1.re, n2, cos_i)
    }

    fn amplitudes(&self, cos_i: f64, _wavelength_nm: f64, n1: Index, n2: Index, _front: bool) -> Option<Amplitudes> {
        Some(fresnel::amplitudes(n1, n2, cos_i))
    }

    /// One [`fresnel::amplitudes_and_power`]: the bare interface's powers *are*
    /// the flux arithmetic on its amplitudes, so the fused door costs what
    /// [`Self::response`] costs and the amplitudes come with it.
    ///
    /// The powers are `response`'s bit for bit — the same function the same way
    /// round — for a real incident index, which is every medium the crate
    /// models (an absorbing body is a coating's business, not a medium's). See
    /// [`fresnel::amplitudes_and_power`].
    #[inline]
    fn answer(
        &self,
        cos_i: f64,
        _wavelength_nm: f64,
        n1: Index,
        n2: Index,
        _front: bool,
        out: &mut Option<Amplitudes>,
    ) -> Power {
        let (amplitudes, power) = fresnel::amplitudes_and_power(n1, n2, cos_i);
        *out = Some(amplitudes);
        power
    }
}

/// Fixed reflectance and transmittance, independent of angle, wavelength
/// and polarization (Optiland's `SimpleCoating`). `R + T < 1` models loss.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IdealCoating {
    /// Power reflectance.
    pub reflectance: f64,
    /// Power transmittance.
    pub transmittance: f64,
}

impl IdealCoating {
    /// A lossless split with reflectance `r`.
    #[must_use]
    pub fn splitter(r: f64) -> Self {
        Self {
            reflectance: r,
            transmittance: 1.0 - r,
        }
    }
}

impl Coating for IdealCoating {
    fn response(&self, _cos_i: f64, _wavelength_nm: f64, _n1: Index, _n2: Index, _front: bool) -> Power {
        let (r, t) = (self.reflectance, self.transmittance);
        Power {
            rs: r,
            rp: r,
            ts: t,
            tp: t,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn re(n: f64) -> Index {
        Index::new(n, 0.0)
    }

    /// A coating that answers differently from each of its two sides, and
    /// remembers the `front` flag each door was last asked with.
    ///
    /// The doors are `0` for `response`, `1` for `amplitudes`, `2` for
    /// `try_response` and `3` for `answer`.
    #[derive(Debug, Default)]
    struct TwoSided {
        seen: std::sync::Mutex<[Option<bool>; 4]>,
    }

    impl TwoSided {
        fn last(&self, door: usize) -> Option<bool> {
            self.seen.lock().unwrap_or_else(std::sync::PoisonError::into_inner)[door]
        }

        fn record(&self, door: usize, front: bool) {
            self.seen.lock().unwrap_or_else(std::sync::PoisonError::into_inner)[door] = Some(front);
        }
    }

    /// The powers of a stack that is nothing like its own reverse: an absorber
    /// on one side, a low-index film on the other.
    fn two_sided_power(front: bool) -> Power {
        if front {
            Power {
                rs: 0.64,
                rp: 0.36,
                ts: 0.20,
                tp: 0.30,
            }
        } else {
            Power {
                rs: 0.25,
                rp: 0.16,
                ts: 0.50,
                tp: 0.60,
            }
        }
    }

    fn two_sided_amplitudes(front: bool) -> Amplitudes {
        let magnitude = |value: f64, phase: f64| re(value) * Index::new(0.0, phase).exp();
        let root = core::f64::consts::FRAC_1_SQRT_2;
        let (rs, rp, ts, tp, phase) = if front {
            (0.8, 0.6, 0.2_f64.sqrt(), 0.3_f64.sqrt(), 0.7)
        } else {
            (0.5, 0.4, root, 0.6_f64.sqrt(), -0.4)
        };
        Amplitudes {
            rs: magnitude(rs, phase),
            rp: magnitude(rp, -phase),
            ts: magnitude(ts, 0.0),
            tp: magnitude(tp, 0.0),
            cos_t: re(1.0),
        }
    }

    impl Coating for TwoSided {
        fn name(&self) -> &str {
            "two-sided"
        }

        fn response(&self, _cos_i: f64, _wavelength_nm: f64, _n1: Index, _n2: Index, front: bool) -> Power {
            self.record(0, front);
            two_sided_power(front)
        }

        fn amplitudes(
            &self,
            _cos_i: f64,
            _wavelength_nm: f64,
            _n1: Index,
            _n2: Index,
            front: bool,
        ) -> Option<Amplitudes> {
            self.record(1, front);
            Some(two_sided_amplitudes(front))
        }

        fn try_response(
            &self,
            _cos_i: f64,
            _wavelength_nm: f64,
            _n1: Index,
            _n2: Index,
            front: bool,
        ) -> Result<Power, CoatingError> {
            self.record(2, front);
            Ok(two_sided_power(front))
        }

        fn answer(
            &self,
            _cos_i: f64,
            _wavelength_nm: f64,
            _n1: Index,
            _n2: Index,
            front: bool,
            out: &mut Option<Amplitudes>,
        ) -> Power {
            self.record(3, front);
            *out = Some(two_sided_amplitudes(front));
            two_sided_power(front)
        }
    }

    #[test]
    fn a_reversed_coating_flips_front_at_every_door() {
        let inner = Arc::new(TwoSided::default());
        let reversed = Reversed::new(Arc::clone(&inner) as Arc<dyn Coating>);
        let (n1, n2) = (re(1.0), re(1.5));
        for front in [true, false] {
            assert_eq!(reversed.response(1.0, 550.0, n1, n2, front), two_sided_power(!front));
            assert_eq!(inner.last(0), Some(!front), "response sees the flipped flag");
            assert_eq!(
                reversed.try_response(1.0, 550.0, n1, n2, front),
                Ok(two_sided_power(!front))
            );
            assert_eq!(inner.last(2), Some(!front), "try_response sees it too");
            // The amplitudes flip with the flag: they are ratios along the ray,
            // so the pair the stack gives from behind is the pair wanted.
            let asked = reversed
                .amplitudes(1.0, 550.0, n1, n2, front)
                .unwrap_or_else(|| panic!("the inner coating has amplitudes"));
            let want = two_sided_amplitudes(!front);
            assert!((asked.rs - want.rs).norm() < 1e-15);
            assert!((asked.rp - want.rp).norm() < 1e-15);
            assert_eq!(inner.last(1), Some(!front), "amplitudes see it");
            let mut out = None;
            let power = reversed.answer(1.0, 550.0, n1, n2, front, &mut out);
            assert_eq!(power, two_sided_power(!front));
            assert_eq!(inner.last(3), Some(!front), "the fused door sees it");
            let given = out.unwrap_or_else(|| panic!("the fused door writes the amplitudes"));
            assert!((given.rs - want.rs).norm() < 1e-15);
        }
        // And it keeps saying what the stack is.
        assert_eq!(reversed.name(), "two-sided");
        assert!(!reversed.is_bare_fresnel());
        assert!(Reversed::new(Arc::new(FresnelCoating)).is_bare_fresnel());
    }

    #[test]
    fn a_coating_side_resolves_against_the_surface_normal() {
        let normal = Vec3::new(0.6, 0.0, 0.8);
        assert!(!CoatingSide::Front.is_reversed(normal));
        assert!(CoatingSide::Back.is_reversed(normal));
        // A ray travelling along the normal arrives from the normal's far side,
        // which is the front; along −normal it arrives from the back.
        assert!(!CoatingSide::FacingDirection(normal).is_reversed(normal));
        assert!(CoatingSide::FacingDirection(-normal).is_reversed(normal));
        // A direction in the surface names neither side, and reverses nothing.
        assert!(!CoatingSide::FacingDirection(Vec3::x()).is_reversed(normal));
        // Flipping is its own inverse, and trades Front for Back.
        assert_eq!(CoatingSide::Front.flipped(), CoatingSide::Back);
        assert_eq!(CoatingSide::Back.flipped(), CoatingSide::Front);
        assert_eq!(
            CoatingSide::FacingDirection(normal).flipped(),
            CoatingSide::FacingDirection(-normal)
        );
        assert_eq!(CoatingSide::default(), CoatingSide::Front);
    }

    #[test]
    fn orient_wraps_only_where_the_sides_disagree() {
        let inner: Arc<dyn Coating> = Arc::new(IdealCoating::splitter(0.3));
        let normal = Vec3::z();
        // Front is the coating itself: no wrapper, so nothing to pay for.
        let same = CoatingSide::Front.orient(Arc::clone(&inner), normal);
        assert!(Arc::ptr_eq(&same, &inner));
        assert_eq!(
            same.response(0.9, 550.0, re(1.0), re(1.5), true),
            inner.response(0.9, 550.0, re(1.0), re(1.5), true)
        );
        // Back, and the equivalent direction, give the same reversed answer.
        let back = CoatingSide::Back.orient(Arc::clone(&inner), normal);
        let facing = CoatingSide::FacingDirection(-normal).orient(Arc::clone(&inner), normal);
        assert!(!Arc::ptr_eq(&back, &inner));
        assert_eq!(
            back.response(0.9, 550.0, re(1.0), re(1.5), true),
            inner.response(0.9, 550.0, re(1.0), re(1.5), false)
        );
        assert_eq!(
            facing.response(0.9, 550.0, re(1.0), re(1.5), true),
            back.response(0.9, 550.0, re(1.0), re(1.5), true)
        );
    }

    #[test]
    fn the_default_amplitude_door_is_none_and_the_fallible_one_wraps_response() {
        // An ideal split has no phase behind it: no amplitudes, and nothing to
        // fail about.
        let ideal = IdealCoating::splitter(0.3);
        assert!(ideal.amplitudes(0.9, 550.0, re(1.0), re(1.5), true).is_none());
        let power = ideal.response(0.9, 550.0, re(1.0), re(1.5), true);
        assert_eq!(ideal.try_response(0.9, 550.0, re(1.0), re(1.5), true), Ok(power));
    }

    #[test]
    fn fresnel_coating_answers_with_the_fresnel_amplitudes() {
        let (n1, n2) = (re(1.0), re(1.52));
        for deg in [0.0_f64, 30.0, 60.0, 80.0] {
            let cos_i = deg.to_radians().cos();
            let want = fresnel::amplitudes(n1, n2, cos_i);
            let got = FresnelCoating
                .amplitudes(cos_i, 550.0, n1, n2, true)
                .unwrap_or_else(|| panic!("the bare interface has amplitudes"));
            assert!((got.rs - want.rs).norm() < 1e-15, "r_s at {deg}");
            assert!((got.rp - want.rp).norm() < 1e-15, "r_p at {deg}");
            assert!((got.ts - want.ts).norm() < 1e-15, "t_s at {deg}");
            assert!((got.tp - want.tp).norm() < 1e-15, "t_p at {deg}");
            assert!((got.cos_t - want.cos_t).norm() < 1e-15, "cos θ₂ at {deg}");
            // The powers follow from the amplitudes through the flux factor,
            // which is what makes `Some` mean the same ray as `response`.
            let power = FresnelCoating.response(cos_i, 550.0, n1, n2, true);
            assert!((got.rs.norm_sqr() - power.rs).abs() < 1e-15);
            assert!((got.rp.norm_sqr() - power.rp).abs() < 1e-15);
            assert!((got.ts.norm_sqr() * ((n2 * got.cos_t).re / (n1.re * cos_i)) - power.ts).abs() < 1e-12);
            // `front` does not change the bare interface: it is the same
            // physics seen from either side of the same pair.
            let flipped = FresnelCoating
                .amplitudes(cos_i, 550.0, n1, n2, false)
                .unwrap_or_else(|| panic!("the bare interface has amplitudes"));
            assert!((flipped.rs - got.rs).norm() < 1e-15);
        }
    }

    #[test]
    fn coating_errors_carry_their_description() {
        let e = CoatingError::out_of_range("λ = 1500 nm is outside 400–700 nm");
        assert!(e.to_string().contains("1500"));
        assert!(
            CoatingError::solve_failed("absorbing incident medium")
                .to_string()
                .contains("absorbing")
        );
        assert_eq!(
            CoatingError::solve_failed("x"),
            CoatingError::SolveFailed { what: "x".to_string() }
        );
    }
}
