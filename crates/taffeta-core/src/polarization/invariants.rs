//! The invariants every polarized trace has to satisfy, checked from outside it.
//!
//! A polarization trace is a chain of complex operators applied to a field, and
//! the chain has three properties that no single number in the answer shows:
//!
//! 1. **Transversality.** After every branch the field is perpendicular to the
//!    direction the branch leaves in: `|E·k̂| ≤ 1e-12·|E|`. A branch whose
//!    operator is written in a pair that is not transverse to its own ray breaks
//!    this, and the *next* hit then projects the longitudinal part away and books
//!    it as `absorbed` — which is what the F review's diffraction-order defect
//!    did (`taffeta-waveguide`'s `milestone-2-report.md` §14).
//! 2. **`S₀` is the energy.** The Stokes `I` of a deposit's field — `|E|²` — is
//!    the energy the ledger booked for that deposit, to 1e-12 relative. The two
//!    are computed by different code (the field by the propagation, the energy by
//!    the branching bookkeeping), so this compares the two accounts instead of
//!    restating one.
//! 3. **A surface with no s/p power model cannot tell the states apart.** On a
//!    scene whose surfaces have no polarization-dependent *power* — gratings,
//!    faces met only by total internal reflection at a lossless boundary,
//!    absorbers — the two orthogonal input states must each book exactly the
//!    scalar ledger: same delivered, absorbed, edge, cutoff and escaped, per ray,
//!    to 1e-12 relative. If one state loses power the other keeps, a pair
//!    somewhere was not transverse, or an operator was not the one the branch
//!    weight describes.
//!
//! This module is the shared checker for those three. It lives in `taffeta-core`
//! because both tracers depend on the crate and neither depends on the other, it
//! is `#[doc(hidden)]` because it is a test-support surface and not part of the
//! stable API, and it holds no state beyond the checks a fixture asked for, so a
//! sweep over many fixtures reports every violation it found rather than the
//! first.
//!
//! # Using it
//!
//! ```ignore
//! let mut checker = Checker::new("the expansion plate");
//! for result in &traces {
//!     for record in &result.trace.paths {
//!         for step in &record.steps {
//!             if let Some(field) = &step.field {
//!                 checker.transverse("a path step", field, &step.direction);
//!             }
//!         }
//!     }
//! }
//! checker.assert_clean();
//! ```
//!
//! Each check is one call, appends nothing when it passes, and appends a
//! [`Violation`] with the residual when it fails. [`Checker::assert_clean`] is
//! the assertion a test ends on: it panics with every violation it collected and
//! the context the caller gave each of them.
//!
//! # What a residual is
//!
//! Every residual here is **relative**, and the reference is named in each
//! function's documentation. A residual of exactly `0.0` means the two sides
//! agreed bit for bit. The tolerance is [`TOLERANCE`], one part in 1e12, which is
//! about four thousand ulps of a double sum — loose enough for a long chain of
//! products, tight enough that the 1 % a real defect costs cannot hide.
//!
//! # What an invariant does not cover
//!
//! These are necessary conditions, not a physics model. They cannot see a phase
//! that is wrong in both channels at once, a state that is orthogonalised
//! consistently in both the trace and the readout, or a `√weight` fallback where
//! the branch really did have a coating. Each tracers' own tests pin the physics;
//! these three check that the *accounting* of a field along a branch is
//! self-consistent.

use core::fmt;

use crate::types::Vec3;

use super::ComplexField;

/// The relative tolerance every invariant in this module is checked to.
pub const TOLERANCE: f64 = 1e-12;

/// Which invariant a [`Violation`] broke.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Invariant {
    /// (a) The field is transverse to the ray it travels on.
    Transverse,
    /// (b) A deposit's `S₀` is the energy the ledger booked for it.
    Stokes,
    /// (c) A scene with no s/p power model books the scalar ledger in both
    /// orthogonal states.
    ScalarLedger,
}

impl Invariant {
    /// The invariant's letter and subject, for a failure message.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Self::Transverse => "(a) transverse",
            Self::Stokes => "(b) S0 = energy",
            Self::ScalarLedger => "(c) scalar ledger",
        }
    }
}

impl fmt::Display for Invariant {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// One broken invariant: which one, on what, by how much.
#[derive(Debug, Clone, PartialEq)]
pub struct Violation {
    /// The invariant that failed.
    pub invariant: Invariant,
    /// What the caller was checking, with the fixture's own name for it.
    pub what: String,
    /// The relative residual that exceeded the tolerance.
    pub residual: f64,
    /// The tolerance it exceeded.
    pub tolerance: f64,
}

impl fmt::Display for Violation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{} on {}: residual {:.3e} (tolerance {:.0e})",
            self.invariant, self.what, self.residual, self.tolerance
        )
    }
}

impl core::error::Error for Violation {}

/// The power a field carries, `|E|²`, which is the Stokes `I` of a transverse
/// field and the number (b) compares against a deposit's booked energy.
#[must_use]
pub fn field_power(field: &ComplexField) -> f64 {
    field.iter().map(|z| z.norm_sqr()).sum()
}

/// The relative residual of (a): `|E·k̂| / |E|`, `0` for a vanishing field.
///
/// `direction` need not be unit; it is normalized. A non-finite field, a
/// non-finite `direction`, or a `direction` of zero length has no residual to
/// report and comes back as [`f64::INFINITY`], which fails every tolerance.
#[must_use]
pub fn transverse_residual(field: &ComplexField, direction: &Vec3) -> f64 {
    let length = direction.norm();
    if !length.is_finite() || length <= f64::MIN_POSITIVE {
        return f64::INFINITY;
    }
    let power = field_power(field);
    if !power.is_finite() {
        return f64::INFINITY;
    }
    // `|E|` first: an all-zero field is transverse to everything, and its 0/0
    // would otherwise read as a failure.
    let modulus = power.sqrt();
    if modulus == 0.0 {
        return 0.0;
    }
    let along = field[0] * direction.x + field[1] * direction.y + field[2] * direction.z;
    let residual = along.norm() / (modulus * length);
    if residual.is_finite() { residual } else { f64::INFINITY }
}

/// The relative residual of (b): `|S₀ − energy| / max(|energy|, |S₀|)`.
///
/// Two zeros agree; a vanishing `S₀` against a vanishing energy is `0`, and
/// either one against a nonzero reference is `1`.
#[must_use]
pub fn s0_residual(s0: f64, energy: f64) -> f64 {
    if !s0.is_finite() || !energy.is_finite() {
        return f64::INFINITY;
    }
    let difference = (s0 - energy).abs();
    if difference == 0.0 {
        return 0.0;
    }
    let reference = s0.abs().max(energy.abs());
    if reference <= f64::MIN_POSITIVE {
        f64::INFINITY
    } else {
        difference / reference
    }
}

/// The relative residual of (c): `|state − scalar| / max(|scalar|, |scale|)`.
///
/// `scalar` is the bucket the scalar trace booked and `scale` the ledger those
/// buckets belong to — the ray's input energy. The denominator's second term is
/// what makes a bucket that is zero on both sides a pass and a bucket that is
/// zero on one side alone a failure of order 1.
#[must_use]
pub fn ledger_residual(state: f64, scalar: f64, scale: f64) -> f64 {
    if !state.is_finite() || !scalar.is_finite() || !scale.is_finite() {
        return f64::INFINITY;
    }
    let difference = (state - scalar).abs();
    if difference == 0.0 {
        return 0.0;
    }
    let reference = scalar.abs().max(scale.abs());
    if reference <= f64::MIN_POSITIVE {
        f64::INFINITY
    } else {
        difference / reference
    }
}

/// One named bucket of a ledger, the form (c) compares bucket by bucket.
pub type Bucket<'a> = (&'a str, f64);

/// A checker that collects violations instead of stopping at the first.
///
/// The context string the constructor takes names the fixture; every
/// [`Violation`] carries it in front of the check's own name, so a sweep over ten
/// fixtures says which one broke.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Checker {
    fixture: String,
    checks: usize,
    violations: Vec<Violation>,
}

impl Checker {
    /// A checker for one fixture.
    #[must_use]
    pub fn new(fixture: impl Into<String>) -> Self {
        Self {
            fixture: fixture.into(),
            checks: 0,
            violations: Vec::new(),
        }
    }

    /// The fixture this checker names in its failures.
    #[must_use]
    pub fn fixture(&self) -> &str {
        &self.fixture
    }

    /// How many individual checks have been made, passing or not.
    #[must_use]
    pub fn checks(&self) -> usize {
        self.checks
    }

    /// The violations found so far.
    #[must_use]
    pub fn violations(&self) -> &[Violation] {
        &self.violations
    }

    /// Whether every check so far passed.
    #[must_use]
    pub fn is_clean(&self) -> bool {
        self.violations.is_empty()
    }

    /// (a): `field` is transverse to `direction`.
    ///
    /// Returns whether the check passed, and records a
    /// [`Violation`] when it did not.
    pub fn transverse(&mut self, what: &str, field: &ComplexField, direction: &Vec3) -> bool {
        self.record(Invariant::Transverse, what, transverse_residual(field, direction))
    }

    /// (b): a deposit's `S₀` is the energy booked for it.
    ///
    /// `s0` is the Stokes `I` — [`field_power`] of the deposit's field, or the
    /// `s0` a [`Stokes`](super::Stokes) carries, which is the same number by
    /// definition and the reason to check it is that they are computed
    /// separately.
    pub fn s0(&mut self, what: &str, s0: f64, energy: f64) -> bool {
        self.record(Invariant::Stokes, what, s0_residual(s0, energy))
    }

    /// (b) for a deposit that carries its own field.
    pub fn deposit(&mut self, what: &str, field: &ComplexField, energy: f64) -> bool {
        self.s0(what, field_power(field), energy)
    }

    /// (c): two ledgers agree bucket by bucket, relative to `scale`.
    ///
    /// Both slices are compared by position, and every bucket must pass; a
    /// bucket that appears on one side only is a programming error in the test
    /// rather than a violation, so the caller passes matching lists.
    pub fn ledger(&mut self, what: &str, state: &[Bucket<'_>], scalar: &[Bucket<'_>], scale: f64) -> bool {
        debug_assert_eq!(state.len(), scalar.len(), "two ledgers of different length");
        let mut clean = true;
        for ((name, got), (_, want)) in state.iter().zip(scalar) {
            let failure = format!("{what}: {name}");
            clean &= self.record(Invariant::ScalarLedger, &failure, ledger_residual(*got, *want, scale));
        }
        clean
    }

    /// Records a residual against the module's [`TOLERANCE`].
    fn record(&mut self, invariant: Invariant, what: &str, residual: f64) -> bool {
        self.checks += 1;
        if residual <= TOLERANCE {
            return true;
        }
        self.violations.push(Violation {
            invariant,
            what: format!("{} · {what}", self.fixture),
            residual,
            tolerance: TOLERANCE,
        });
        false
    }

    /// Panics with every violation this checker collected.
    ///
    /// The panic message lists the count, then one line per violation, with the
    /// fixture, the check, the residual and the tolerance — which is what a
    /// failing fixture should say without a debugger.
    ///
    /// # Panics
    /// When at least one check failed; that is the point of the call.
    pub fn assert_clean(&self) {
        if self.violations.is_empty() {
            return;
        }
        let mut message = format!(
            "{}: {} of {} polarization invariants failed",
            self.fixture,
            self.violations.len(),
            self.checks
        );
        for violation in &self.violations {
            message.push_str("\n  ");
            message.push_str(&violation.to_string());
        }
        panic!("{message}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::polarization::as_complex;

    fn field(v: Vec3) -> ComplexField {
        as_complex(&v)
    }

    #[test]
    fn a_transverse_field_has_no_residual() {
        let e = field(Vec3::x());
        assert!(transverse_residual(&e, &Vec3::z()) < 1e-16);
        let e = field(Vec3::new(1.0, 1.0, 0.0));
        assert!(transverse_residual(&e, &Vec3::new(0.0, 0.0, 3.0)) < 1e-16);
        // A zero field is transverse to everything, and so is a unit direction
        // scaled by any positive factor.
        assert!(transverse_residual(&ComplexField::zeros(), &Vec3::z()) == 0.0);
        assert!(transverse_residual(&e, &Vec3::new(0.0, 0.0, 1e-30)) < 1e-16);
    }

    #[test]
    fn a_longitudinal_component_is_its_relative_size() {
        let e: ComplexField =
            field(Vec3::new(1.0, 0.0, 0.0)) + field(Vec3::z()) * crate::fresnel::Index::new(1e-3, 0.0);
        let residual = transverse_residual(&e, &Vec3::z());
        // |E| = √(1 + 1e-6), so the residual is 1e-3/√(1 + 1e-6) to round-off.
        assert!((residual - 1e-3).abs() < 1e-9, "{residual}");
        // And it fails the tolerance the checker uses.
        assert!(residual > TOLERANCE);
    }

    #[test]
    fn a_degenerate_direction_is_a_failure_rather_than_a_nan() {
        let e = field(Vec3::x());
        assert!(transverse_residual(&e, &Vec3::zeros()).is_infinite());
        assert!(transverse_residual(&e, &Vec3::new(f64::NAN, 0.0, 0.0)).is_infinite());
        let bad = field(Vec3::new(f64::INFINITY, 0.0, 0.0));
        assert!(transverse_residual(&bad, &Vec3::z()).is_infinite());
    }

    #[test]
    fn s0_and_the_ledger_residuals_are_relative_to_their_references() {
        assert!(s0_residual(0.5, 0.5) == 0.0);
        assert!(s0_residual(0.0, 0.0) == 0.0);
        assert!((s0_residual(0.5, 0.25) - 0.5).abs() < 1e-15);
        assert!((s0_residual(0.0, 0.25) - 1.0).abs() < 1e-15);
        assert!(s0_residual(f64::NAN, 1.0).is_infinite());

        assert!(ledger_residual(1.0, 1.0, 4.0) == 0.0);
        assert!(ledger_residual(0.0, 0.0, 1.0) == 0.0);
        // A bucket that is zero on one side only fails against the ledger's own
        // scale, not against a zero reference.
        assert!((ledger_residual(0.5, 0.0, 4.0) - 0.125).abs() < 1e-15);
        assert!((ledger_residual(1.0, 0.5, 0.0) - 1.0).abs() < 1e-15);
        assert!(ledger_residual(f64::NAN, 1.0, 1.0).is_infinite());
    }

    #[test]
    fn a_checker_collects_every_violation_and_says_which_fixture() {
        let mut checker = Checker::new("the plate");
        assert!(checker.transverse("launch", &field(Vec3::x()), &Vec3::z()));
        assert!(checker.deposit("detector 3", &field(Vec3::x()), 1.0));
        assert!(checker.is_clean());
        assert_eq!(checker.checks(), 2);

        // A field with a longitudinal component, and a deposit whose booked
        // energy is not its power.
        let bad = field(Vec3::new(1.0, 0.0, 1.0));
        assert!(!checker.transverse("after the turn", &bad, &Vec3::z()));
        assert!(!checker.deposit("detector 1", &field(Vec3::x()), 0.5));
        assert!(!checker.ledger(
            "state s",
            &[("delivered", 0.5), ("absorbed", 0.0)],
            &[("delivered", 0.5), ("absorbed", 0.1)],
            1.0
        ));
        // Five single checks and two ledger buckets, of which the `delivered`
        // one agrees and the `absorbed` one does not.
        assert_eq!(checker.checks(), 6);
        assert_eq!(checker.violations().len(), 3);
        let names: Vec<&str> = checker.violations().iter().map(|v| v.what.as_str()).collect();
        assert!(names[0].contains("the plate"), "{names:?}");
        assert!(names[0].contains("after the turn"), "{names:?}");
        assert!(names[2].contains("absorbed"), "{names:?}");
        assert_eq!(checker.violations()[0].invariant, Invariant::Transverse);
        assert_eq!(checker.violations()[1].invariant, Invariant::Stokes);
        assert_eq!(checker.violations()[2].invariant, Invariant::ScalarLedger);
    }

    #[test]
    fn the_panic_message_lists_every_violation() {
        let mut checker = Checker::new("the pipe");
        let bad = field(Vec3::new(0.0, 1.0, 1.0));
        checker.transverse("mid-bounce", &bad, &Vec3::z());
        let message = std::panic::catch_unwind(|| checker.assert_clean())
            .err()
            .and_then(|payload| payload.downcast_ref::<String>().cloned())
            .unwrap_or_else(|| panic!("assert_clean did not panic"));
        assert!(message.contains("the pipe: 1 of 1"), "{message}");
        assert!(message.contains("mid-bounce"), "{message}");
        assert!(message.contains("(a) transverse"), "{message}");

        // A clean checker panics on nothing.
        let clean = Checker::new("the twin");
        clean.assert_clean();
    }
}
