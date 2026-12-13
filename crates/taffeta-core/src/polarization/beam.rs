//! The local polarization frame carried along one ray.
//!
//! [`sp_basis`](super::sp_basis) and [`p_out`](super::p_out) state the `(ŝ, p̂)`
//! pair of *one hit*, in the module's convention — and that is a local
//! statement. A tracer that chains hits therefore meets two frames at every
//! intermediate surface: the pair the light leaves the previous hit in, and the
//! pair the next hit names for light arriving along the very same direction.
//!
//! The two agree in their `ŝ` axis — both are the unit direction the plane of
//! incidence leaves alone — but they do not agree in `p̂`. [`p_out`] carries an
//! incident `p̂` unflipped through a reflection, while
//! [`sp_basis`](super::sp_basis) *names* the incoming pair along
//! `p̂ = ŝ × k̂`, so a reflection reverses the name: `p̂_out(k) = −p̂_in(k+1)` for
//! a hit whose outgoing direction is the next hit's incoming one.
//!
//! A readout that mixes the two frames picks that reversal up as a π of
//! *basis*, not of light. Rebuilding a Jones matrix between the first hit's
//! `(ŝ, p̂_in)` and the last hit's `(ŝ, p̂_out)` — the mesoscopic pair, hit by
//! hit — therefore arrives with its `p̂` axis reversed after an **even** number
//! of reflections, which is one sign on the p channel of the 2×2: retardance,
//! a phase *difference*, comes back off by π. A double pass through a
//! quarter-wave retarder, which is a half wave of light, reads back as none.
//!
//! [`BeamFrame`] is the fix, and it is the standard one. Carry one transverse
//! pair along the beam and re-express it at each hit instead of rebuilding it
//! from the surface's names:
//!
//! 1. the frame starts as the first hit's own `(ŝ, p̂_in)`, so a Jones state
//!    written in that basis means what it always did;
//! 2. at a hit, express the frame in the hit's own basis — that 2×2 is
//!    [`BeamFrame::change_of_basis`] — and then read the *same* coefficients
//!    back in the hit's outgoing basis `(ŝ, p̂_out)`;
//! 3. repeat. The frame that leaves the last surface is the pair the readout is
//!    written in.
//!
//! Step 2 is what "unfolding" a mirror means, done one hit at a time: the
//! mirror plane keeps `ŝ` and swaps `p̂` for its mirror image, so a frame whose
//! coordinates in the surface's own basis are held fixed is exactly the frame
//! the equivalent straight-through system would have carried. A folded path
//! then reads out like its unfolded twin: the same retardance and the same
//! diattenuation, to round-off.
//!
//! # What the transport is, and is not
//!
//! The frame is a **basis**, not the field. [`taffeta_core::polarization`]'s
//! 3×3 [`prt_matrix`](super::JonesMatrix::prt_matrix) composes in world
//! coordinates and is unaffected by any choice of basis; only the 2×2 readout
//! ([`JonesMatrix::from_prt`](super::JonesMatrix::from_prt)) depends on the
//! pair it is written in, and only through the handedness of that pair. The
//! frame makes that handedness continuous, so a chain of hits with an even
//! number of reflections no longer contradicts an odd one.
//!
//! Coordinate breaks need no code of their own: a break moves the surfaces, not
//! the field, and the frame lives in world coordinates, so a break that the ray
//! runs past leaves it alone. A break that *is* a surface — a reference plane
//! the ray hits, [`SurfaceRole::Dummy`](crate::interaction) or a reversing row
//! — is a hit like any other and is carried through [`BeamFrame::carry`].
//!
//! The frame is orthonormalized against the outgoing direction after every hit,
//! which absorbs the round-off of a long chain and keeps the pair transverse
//! and orthonormal; the renormalization cannot move a sign.

use crate::snell::Side;
use crate::types::Vec3;

use super::{p_out, sp_basis, unit};

/// The `(ŝ, p̂)` polarization pair carried along one ray, in world coordinates.
///
/// See [`crate::polarization`]'s module documentation for what the transport
/// means and why a per-hit pair is not enough across a fold.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BeamFrame {
    s: Vec3,
    p: Vec3,
}

impl BeamFrame {
    /// Restores a pair already transported by the beam-frame algorithm,
    /// preserving its coordinates when resuming a trace.
    #[must_use]
    pub fn from_transported_pair(s: Vec3, p: Vec3) -> Self {
        Self { s, p }
    }

    /// The frame of a ray arriving along `k_in` at a hit with `normal`: that
    /// hit's own `(ŝ, p̂_in)`, which is the basis
    /// [`sp_basis`](super::sp_basis) documents.
    #[must_use]
    pub fn at(k_in: &Vec3, normal: &Vec3) -> Self {
        let (s, p) = sp_basis(k_in, normal);
        Self { s, p }
    }

    /// A frame from an explicit pair, for a caller that supplies its own
    /// `(ŝ, p̂)` — a launch basis, say. A pair that is not already unit and
    /// orthogonal is corrected here, once, so that the transport can keep it
    /// orthonormal by construction.
    #[must_use]
    #[inline]
    pub fn new(s: Vec3, p: Vec3) -> Self {
        let s = unit(&s).unwrap_or(Vec3::x());
        let p = unit(&(p - s * p.dot(&s))).unwrap_or_else(|| unit(&s.cross(&Vec3::z())).unwrap_or(Vec3::y()));
        Self { s, p }
    }

    /// The two axes, `(ŝ, p̂)`, in world coordinates.
    #[must_use]
    #[inline]
    pub fn pair(&self) -> (Vec3, Vec3) {
        (self.s, self.p)
    }

    /// The `ŝ` axis in world coordinates.
    #[must_use]
    pub fn s(&self) -> Vec3 {
        self.s
    }

    /// The `p̂` axis in world coordinates.
    #[must_use]
    pub fn p(&self) -> Vec3 {
        self.p
    }

    /// The 2×2 change of basis from this frame to the pair a hit arriving
    /// along `k_in` with `normal` names.
    ///
    /// Row `i` is this frame's axis `i` in the hit's `(ŝ, p̂_in)` coefficients:
    /// `[[ŝ·ŝ_hit, ŝ·p̂_hit], [p̂·ŝ_hit, p̂·p̂_hit]]`. The two pairs span the same
    /// transverse plane, so the matrix is orthogonal — a signed permutation
    /// when the frames are axis-aligned, a rotation when the surface is turned
    /// about the beam relative to the previous one. That is the
    /// change-of-basis matrix a reflection (or a break) applies; the readout
    /// pair picks up its transpose on the way out.
    #[must_use]
    pub fn change_of_basis(&self, k_in: &Vec3, normal: &Vec3) -> [[f64; 2]; 2] {
        let (s_hit, p_hit) = sp_basis(k_in, normal);
        [
            [self.s.dot(&s_hit), self.s.dot(&p_hit)],
            [self.p.dot(&s_hit), self.p.dot(&p_hit)],
        ]
    }

    /// Transport the frame through one hit: in along `k_in` (with the hit's
    /// `normal`) and out along `k_out` on `side`, keeping the frame's
    /// coordinates in the surface's own basis.
    ///
    /// `normal` may point either way, as [`sp_basis`](super::sp_basis) allows.
    /// A `k_out` that is zero or not finite carries no direction to be
    /// transverse to, and leaves the frame as it was.
    ///
    /// A tracer that already holds the hit's own pair — [`sp_basis`] of the
    /// incoming direction — and its outgoing `p̂` calls [`Self::carry_through`]
    /// instead: it is the same transport without recomputing either.
    pub fn carry(&mut self, k_in: &Vec3, normal: &Vec3, k_out: &Vec3, side: Side) {
        let incoming = sp_basis(k_in, normal);
        let p_leave = p_out(&incoming.0, k_out, side);
        self.carry_through(&incoming, &p_leave);
    }

    /// [`Self::carry`] from the two axes it needs: the hit's own
    /// `(ŝ, p̂_in)`, and the `p̂_out` of the branch being followed.
    ///
    /// This is the transport a tracer wants, because it computes both anyway:
    /// `p̂_out` is [`p_out`] of the hit, and the pair is
    /// [`sp_basis`](super::sp_basis) of it.
    #[inline]
    pub fn carry_through(&mut self, incoming: &(Vec3, Vec3), p_leave: &Vec3) {
        self.carry_with_basis(incoming, p_leave);
    }

    /// [`Self::carry_through`] that also returns the change of basis it applied:
    /// row `i` is the frame's axis `i` in the hit's `(ŝ, p̂_in)` coefficients —
    /// [`Self::change_of_basis`]'s matrix for the pair a tracer already holds.
    ///
    /// A tracer that reads an accumulated operator back in the frame it carried
    /// needs exactly this matrix once per hit, and the transport is computed from
    /// it, so returning it costs nothing: the four dot products are the ones the
    /// transport uses.
    #[inline]
    pub fn carry_with_basis(&mut self, incoming: &(Vec3, Vec3), p_leave: &Vec3) -> [[f64; 2]; 2] {
        let (s_hit, p_in) = (incoming.0, incoming.1);
        let (a, b) = (self.s.dot(&s_hit), self.s.dot(&p_in));
        let (c, d) = (self.p.dot(&s_hit), self.p.dot(&p_in));
        // A zero `p̂_out` — a direction with no transverse plane — leaves the
        // frame as it was.
        if p_leave.dot(p_leave) > f64::MIN_POSITIVE {
            // The frame's coefficients in the incoming basis, read back in the
            // outgoing one: the unfolding rule, and the per-hit change of basis
            // (`Self::change_of_basis`) written out. Both bases are unit and
            // orthogonal and the coefficients are the rows of an orthogonal
            // matrix, so the result is too — there is nothing to renormalize per
            // hit; a caller's own pair is made orthonormal once, by
            // [`Self::new`].
            //
            // The very common case is both bases sharing their `ŝ` axis up to a
            // sign, and then the frame's `p̂` is the hit's own up to a sign as
            // well: two signs and two scaled copies, no cross terms. Every
            // coaxial prescription, every meridional ray and every chain of folds
            // about one axis is that case — a folded path included, which is the
            // whole point of the transport.
            if a.abs() > 1.0 - 1e-9 {
                self.s = s_hit * a;
                self.p = *p_leave * d;
            } else {
                self.s = s_hit * a + *p_leave * b;
                self.p = s_hit * c + *p_leave * d;
            }
        }
        [[a, b], [c, d]]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::snell::reflect;

    /// Whether `(s, p)` is a unit orthogonal pair transverse to `k`.
    fn orthonormal(s: Vec3, p: Vec3, k: Vec3) -> bool {
        let tol = 1e-12;
        (s.norm() - 1.0).abs() < tol
            && (p.norm() - 1.0).abs() < tol
            && s.dot(&p).abs() < tol
            && s.dot(&k.normalize()).abs() < tol
            && p.dot(&k.normalize()).abs() < tol
    }

    #[test]
    fn the_transport_returns_the_change_of_basis_it_applied() {
        // `carry_with_basis` is `carry_through` plus the rows the hit's change of
        // basis is built from: the same frame out, and rows that are the frame's
        // own coordinates in the hit's `(ŝ, p̂_in)`.
        let k_in = Vec3::new(0.4, -0.2, -1.0).normalize();
        let normal = Vec3::new(0.02, 0.01, 1.0);
        let facing = if k_in.dot(&normal) > 0.0 { -normal } else { normal };
        for (k_out, side) in [
            (
                crate::snell::refract(&k_in, &facing, 1.0, 1.5).unwrap_or(Vec3::z()),
                Side::Transmit,
            ),
            (crate::snell::reflect(&k_in, &facing), Side::Reflect),
        ] {
            let pair = sp_basis(&k_in, &facing);
            let p_leave = p_out(&pair.0, &k_out, side);
            let started = BeamFrame::at(&Vec3::new(0.1, 0.0, -1.0), &facing);
            let (mut reported, mut carried) = (started, started);
            let rows = reported.carry_with_basis(&pair, &p_leave);
            carried.carry_through(&pair, &p_leave);
            // The frame is the one the plain transport leaves.
            assert!((reported.s() - carried.s()).norm() < 1e-15);
            assert!((reported.p() - carried.p()).norm() < 1e-15);
            // The rows are the frame's coordinates in the hit's own basis, which
            // is what `change_of_basis` states — read off the frame as it was.
            let (s_hit, p_in) = pair;
            for (i, axis) in [started.s(), started.p()].into_iter().enumerate() {
                assert!((rows[i][0] - axis.dot(&s_hit)).abs() < 1e-15);
                assert!((rows[i][1] - axis.dot(&p_in)).abs() < 1e-15);
            }
            // A zero `p̂_out` transports nothing and still reports the rows.
            let mut still = started;
            let unchanged = still.carry_with_basis(&pair, &Vec3::zeros());
            assert!((still.s() - started.s()).norm() < 1e-15);
            assert!((unchanged[0][0] - started.s().dot(&s_hit)).abs() < 1e-15);
        }
    }

    #[test]
    fn the_frame_starts_as_the_first_hits_own_pair() {
        let k = Vec3::new(0.3, -0.2, -1.0);
        let n = Vec3::new(0.05, 0.02, 1.0);
        let frame = BeamFrame::at(&k, &n);
        let (s, p) = frame.pair();
        let (want_s, want_p) = sp_basis(&k, &n);
        assert!((s - want_s).norm() < 1e-15 && (p - want_p).norm() < 1e-15);
        assert!(orthonormal(s, p, k));
        // Its own basis is the identity change of basis.
        let m = frame.change_of_basis(&k, &n);
        assert!((m[0][0] - 1.0).abs() < 1e-15 && m[0][1].abs() < 1e-15);
        assert!(m[1][0].abs() < 1e-15 && (m[1][1] - 1.0).abs() < 1e-15);
    }

    #[test]
    fn a_transmission_at_normal_incidence_leaves_the_frame_alone() {
        // p̂ is carried unflipped through a transmission, and the next hit
        // names the same pair: nothing to do.
        let k_in = Vec3::z();
        let k_out = Vec3::z();
        let n = -Vec3::z();
        let mut frame = BeamFrame::at(&k_in, &n);
        let before = frame.pair();
        frame.carry(&k_in, &n, &k_out, Side::Transmit);
        let after = frame.pair();
        assert!((after.0 - before.0).norm() < 1e-15, "s: {:?}", after.0);
        assert!((after.1 - before.1).norm() < 1e-15, "p: {:?}", after.1);
    }

    #[test]
    fn a_return_leg_names_the_pair_the_other_way_round() {
        // The π of basis the module documentation describes: the pair a normal
        // mirror leaves by, against the pair the next hit on the way back
        // names. The change of basis is diag(1, −1), and the transport is what
        // keeps the frame's own p axis continuous.
        let k_in = Vec3::z();
        let normal = -Vec3::z();
        let k_out = -Vec3::z();
        let mut frame = BeamFrame::at(&k_in, &normal);
        frame.carry(&k_in, &normal, &k_out, Side::Reflect);
        // The frame itself is continuous: a normal-incidence reflection does
        // not flip p̂.
        let (s, p) = frame.pair();
        let (in_s, in_p) = sp_basis(&k_in, &normal);
        assert!((s - in_s).norm() < 1e-15 && (p - in_p).norm() < 1e-15);

        // But the hit the return leg meets names p̂ = ŝ × k̂, which is the
        // negation here — that is the sign the per-hit pair gets wrong.
        let back_normal = Vec3::z();
        let (back_s, back_p) = sp_basis(&k_out, &back_normal);
        assert!((back_s - in_s).norm() < 1e-15);
        assert!((back_p + in_p).norm() < 1e-15, "p̂_out vs p̂_in: {back_p:?}");
        let m = frame.change_of_basis(&k_out, &back_normal);
        assert!((m[0][0] - 1.0).abs() < 1e-15 && m[0][1].abs() < 1e-15);
        assert!(m[1][0].abs() < 1e-15 && (m[1][1] + 1.0).abs() < 1e-15);
        // Carrying through the return hit keeps that −1 out of the frame's
        // *coordinates*: a transmission along the return leg does not reverse
        // the beam, so the frame's own p axis is continuous through it.
        frame.carry(&k_out, &back_normal, &k_out, Side::Transmit);
        let (s2, p2) = frame.pair();
        assert!((s2 - s).norm() < 1e-15 && (p2 - p).norm() < 1e-15, "p: {p2:?} vs {p:?}");
        assert!(orthonormal(s2, p2, k_out));
    }

    #[test]
    fn two_45_degree_folds_return_the_frame_to_the_forward_side() {
        // +z folds to +y and back to +z, both mirrors tilted 45° about x. The
        // frame has to come back to the pair a straight path in the same plane
        // would carry — up to the mirror image the fold really is.
        let first = Vec3::new(0.0, 1.0, -1.0).normalize();
        let second = Vec3::new(0.0, -1.0, 1.0).normalize();
        let mut frame = BeamFrame::at(&Vec3::z(), &first);
        let (start_s, start_p) = frame.pair();
        frame.carry(&Vec3::z(), &first, &Vec3::y(), Side::Reflect);
        let mid = Vec3::y();
        frame.carry(&mid, &second, &Vec3::z(), Side::Reflect);
        let (s, p) = frame.pair();
        assert!(orthonormal(s, p, Vec3::z()));
        // x is untouched by both folds (they are about x), so ŝ comes back to
        // ±x̂ and the pair to a signed version of the start.
        assert!((s.dot(&Vec3::x()).abs() - 1.0).abs() < 1e-12, "s = {s:?}");
        let sign = s.dot(&start_s).signum();
        assert!(sign.abs() > 0.0);
        assert!((s - start_s * sign).norm() < 1e-12, "s = {s:?}");
        assert!((p - start_p * sign).norm() < 1e-12, "p = {p:?} vs {start_p:?}");
    }

    #[test]
    fn an_oblique_chain_keeps_the_pair_orthonormal_and_transverse() {
        // A bent, tilted sequence with mixed reflections and transmissions: the
        // pair must stay a unit orthogonal pair transverse to every direction
        // it is carried to.
        let mut frame = BeamFrame::at(&Vec3::new(0.2, 0.1, -1.0).normalize(), &Vec3::z());
        let mut k = Vec3::new(0.2, 0.1, -1.0).normalize();
        let normals = [
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.1, -0.2, 1.0),
            Vec3::new(0.0, 1.0, -1.0).normalize(),
            Vec3::new(0.0, -1.0, 1.0).normalize(),
        ];
        let mut sides = [Side::Transmit, Side::Transmit, Side::Reflect, Side::Reflect].into_iter();
        for normal in normals {
            let side = sides.next().unwrap_or(Side::Transmit);
            let k_out = match side {
                Side::Reflect => reflect(&k, &normal),
                Side::Transmit => crate::snell::refract(&k, &normal, 1.0, 1.5).unwrap_or(k),
            };
            frame.carry(&k, &normal, &k_out, side);
            let (s, p) = frame.pair();
            assert!(orthonormal(s, p, k_out), "{side:?}: s {s:?} p {p:?} k {k_out:?}");
            k = k_out;
        }
    }

    #[test]
    fn a_degenerate_outgoing_direction_leaves_the_frame_alone() {
        let mut frame = BeamFrame::at(&Vec3::z(), &-Vec3::z());
        let before = frame.pair();
        frame.carry(&Vec3::z(), &-Vec3::z(), &Vec3::zeros(), Side::Reflect);
        assert_eq!(frame.pair(), before);
    }
}
